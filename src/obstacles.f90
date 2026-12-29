! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_obstacles
  !
  ! grid-aligned solid obstacles (cubes, boxes, or a map of building heights)
  !
  ! a cell is either solid or fluid (psi = 1 or 0); there are no cut cells.
  ! a velocity node is solid if it touches a solid cell, so the wall-normal
  ! velocity nodes lie exactly on the obstacle surface.
  !
  ! solid velocity nodes are set to zero before the pressure projection, which
  ! is still solved over the whole box with the FFT-based solver. the velocity
  ! is therefore divergence-free to machine precision, but a small residual
  ! velocity ("leak") remains at solid nodes. it scales with the pressure
  ! increment, hence with the time step, and can be further reduced by
  ! repeating the (enforce, project) pair `obst_niter` times.
  !
  ! the fluid node nearest to a surface that is parallel to it sits half a grid
  ! cell away from the surface, while its neighbor inside the solid is a whole
  ! cell away. holding the solid nodes at zero would put the no-slip plane half
  ! a cell too deep, and halve the wall shear stress. each of these links gets
  ! the missing part of the diffusive flux (see `obst_wall_flux`); links at an
  ! obstacle edge, where only one of the two cells behind the face is solid,
  ! get half of it.
  !
  use mpi
  use mod_common_mpi, only: myid,ierr
  use mod_types
  implicit none
  private
  public is_obstacles,obst_niter,obst_fluid_frac,psi, &
         read_obstacles_input,init_obstacles,init_obstacles_none, &
         obst_enforce,obst_wall_flux,obst_scal_flux,obst_leak,obst_forces,obst_force_total
  !
  integer, parameter :: nh_o = 2         ! halo width of the solid marker
  integer, parameter :: nboxes_max = 4096
  !
  logical           , protected :: is_obstacles = .false.
  integer           , protected :: obst_niter   = 1
  character(len=100), protected :: obst_type    = 'cubes' ! cubes | boxes | file
  real(rp)          , protected :: obst_h       = 1.      ! cubes: side length
  integer           , protected, dimension(2) :: obst_n = [2,2] ! cubes: number of rows along x, and of cubes per row
  character(len=100), protected :: obst_layout  = 'staggered'   ! cubes: staggered | aligned
  integer           , protected :: obst_nboxes  = 0
  real(rp)          , protected, allocatable, dimension(:,:) :: obst_boxes ! (x0,x1,y0,y1,z0,z1) per box
  character(len=256), protected :: obst_file    = 'obstacles.bin'
  !
  real(rp), protected, dimension(3) :: obst_fluid_frac = 1. ! volume fraction of fluid u, v and w nodes
  real(rp), allocatable, dimension(:,:,:) :: psi            ! solid marker: 1 in solid cells, 0 in fluid ones
  real(rp), dimension(3) :: mom_removed = 0.                ! momentum removed at the solid nodes of this task
  contains
  subroutine read_obstacles_input()
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
    character(len=255)  :: input_file
    character(len=1024) :: c_iomsg
    integer :: iunit,ierr_io
    namelist /obstacles/ &
                        is_obstacles, &
                        obst_niter, &
                        obst_type, &
                        obst_h,obst_n,obst_layout, &
                        obst_nboxes,obst_boxes, &
                        obst_file
    !
    allocate(obst_boxes(6,nboxes_max))
    obst_boxes(:,:) = 0.
    input_file = 'input.nml'
    if(command_argument_count() == 1) call get_command_argument(1,input_file)
    open(newunit=iunit,file=trim(input_file),status='old',action='read',iostat=ierr_io,iomsg=c_iomsg)
    if(ierr_io == 0) then
      read(iunit,nml=obstacles,iostat=ierr_io,iomsg=c_iomsg)
      close(iunit)
    end if
    if(ierr_io /= 0 .and. ierr_io /= iostat_end) then
      if(myid == 0) print*, 'ERROR: reading `obstacles` namelist: ', trim(c_iomsg)
      call abortit
    end if
    if(.not.is_obstacles) then
      deallocate(obst_boxes)
      obst_niter = 1
    end if
  end subroutine read_obstacles_input
  !
  subroutine init_obstacles(ng,lo,hi,l,dl,zc_g,zf_g,dzc_g,dzf_g,nh_g,is_periodic,is_incompatible)
    !
    ! builds the solid marker, including its halo cells, and transfers it to the device
    !
    implicit none
    integer , intent(in), dimension(3) :: ng,lo,hi
    real(rp), intent(in), dimension(3) :: l,dl
    integer , intent(in)               :: nh_g
    real(rp), intent(in), dimension(1-nh_g:) :: zc_g,zf_g,dzc_g,dzf_g
    logical , intent(in), dimension(3) :: is_periodic
    logical , intent(in)               :: is_incompatible ! e.g., implicit diffusion
    integer , dimension(3) :: n
    real(rp), allocatable, dimension(:,:) :: height
    real(dp), allocatable, dimension(:,:) :: height_dp
    real(rp) :: xc,yc,zc,x0,x1,y0,y1,z0,z1,px,py,shift,vol_nominal,vol_solid,h_max,fu,fv,fw
    real(rp), dimension(5) :: sums
    integer  :: i,j,k,ii,jj,kk,ib,iunit,ierr_io
    !
    if(is_incompatible) then
      if(myid == 0) print*, 'ERROR: obstacles require explicit diffusion (`is_impdiff = F`), and do not support'
      if(myid == 0) print*, '`is_bulk_forcing_wall_shear = T`.'
      call abortit
    end if
    if(obst_niter < 1) then
      if(myid == 0) print*, 'ERROR: `obst_niter` must be >= 1.'; call abortit
    end if
    n(:) = hi(:)-lo(:)+1
    allocate(psi(1-nh_o:n(1)+nh_o,1-nh_o:n(2)+nh_o,1-nh_o:n(3)+nh_o))
    psi(:,:,:) = 0.
    vol_nominal = -1.
    select case(trim(obst_type))
    case('cubes','boxes')
      if(trim(obst_type) == 'cubes') then
        if(all(trim(obst_layout) /= ['staggered','aligned  '])) then
          if(myid == 0) print*, 'ERROR: unknown `obst_layout` (staggered or aligned).'; call abortit
        end if
        if(any(obst_n(:) < 1) .or. product(obst_n(:)) > nboxes_max) then
          if(myid == 0) print*, 'ERROR: invalid number of cubes `obst_n`.'; call abortit
        end if
        if(trim(obst_layout) == 'staggered' .and. mod(obst_n(1),2) /= 0) then
          if(myid == 0) print*, 'ERROR: a staggered array of cubes needs an even `obst_n(1)` to be periodic.'; call abortit
        end if
        px = l(1)/obst_n(1)
        py = l(2)/obst_n(2)
        if(obst_h >= l(3) .or. obst_h > px .or. obst_h > py) then
          if(myid == 0) print*, 'ERROR: the cubes do not fit the array pitch or the domain height.'; call abortit
        end if
        obst_nboxes = 0
        do i=1,obst_n(1)
          shift = 0.
          if(trim(obst_layout) == 'staggered' .and. mod(i,2) == 0) shift = 0.5*py
          do j=1,obst_n(2)
            obst_nboxes = obst_nboxes + 1
            x0 = (i-1)*px + 0.5*(px-obst_h)
            y0 = (j-1)*py + 0.5*(py-obst_h) + shift
            obst_boxes(:,obst_nboxes) = [x0,x0+obst_h,y0,y0+obst_h,0._rp,obst_h]
          end do
        end do
      end if
      if(obst_nboxes < 1 .or. obst_nboxes > nboxes_max) then
        if(myid == 0) print*, 'ERROR: `obst_nboxes` must be between 1 and ',nboxes_max,'.'; call abortit
      end if
      vol_nominal = 0.
      do ib=1,obst_nboxes
        x0 = obst_boxes(1,ib); x1 = obst_boxes(2,ib)
        y0 = obst_boxes(3,ib); y1 = obst_boxes(4,ib)
        z0 = obst_boxes(5,ib); z1 = obst_boxes(6,ib)
        if(.not.(x1 > x0 .and. y1 > y0 .and. z1 > z0)) then
          if(myid == 0) print*, 'ERROR: degenerate obstacle box #',ib,'.'; call abortit
        end if
        vol_nominal = vol_nominal + (x1-x0)*(y1-y0)*(z1-z0)
        do k=1-nh_o,n(3)+nh_o
          kk = k + lo(3)-1
          if(.not.is_in_domain(kk,ng(3),is_periodic(3))) cycle
          zc = zc_g(modulo(kk-1,ng(3))+1)
          if(.not.is_in_range(zc,z0,z1,l(3),is_periodic(3))) cycle
          do j=1-nh_o,n(2)+nh_o
            jj = j + lo(2)-1
            if(.not.is_in_domain(jj,ng(2),is_periodic(2))) cycle
            yc = (modulo(jj-1,ng(2))+0.5_rp)*dl(2)
            if(.not.is_in_range(yc,y0,y1,l(2),is_periodic(2))) cycle
            do i=1-nh_o,n(1)+nh_o
              ii = i + lo(1)-1
              if(.not.is_in_domain(ii,ng(1),is_periodic(1))) cycle
              xc = (modulo(ii-1,ng(1))+0.5_rp)*dl(1)
              if(is_in_range(xc,x0,x1,l(1),is_periodic(1))) psi(i,j,k) = 1.
            end do
          end do
        end do
      end do
    case('file')
      !
      ! building heights at the cell centers, ng(1)*ng(2) double-precision
      ! values in a raw binary file, with x the fastest-varying index
      !
      allocate(height(ng(1),ng(2)),height_dp(ng(1),ng(2)))
      if(myid == 0) then
        open(newunit=iunit,file=trim(obst_file),access='stream',form='unformatted',status='old',action='read',iostat=ierr_io)
        if(ierr_io == 0) read(iunit,iostat=ierr_io) height_dp
        if(ierr_io == 0) close(iunit)
        if(ierr_io /= 0) then
          print*, 'ERROR: could not read ',ng(1),' x ',ng(2),' building heights from ',trim(obst_file),'.'
          call abortit
        end if
      end if
      call MPI_BCAST(height_dp,size(height_dp),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      height(:,:) = real(height_dp(:,:),rp)
      do k=1-nh_o,n(3)+nh_o
        kk = k + lo(3)-1
        if(kk < 1 .or. kk > ng(3)) cycle
        do j=1-nh_o,n(2)+nh_o
          jj = j + lo(2)-1
          if(.not.is_in_domain(jj,ng(2),is_periodic(2))) cycle
          do i=1-nh_o,n(1)+nh_o
            ii = i + lo(1)-1
            if(.not.is_in_domain(ii,ng(1),is_periodic(1))) cycle
            if(zc_g(kk) < height(modulo(ii-1,ng(1))+1,modulo(jj-1,ng(2))+1)) psi(i,j,k) = 1.
          end do
        end do
      end do
      deallocate(height,height_dp)
    case default
      if(myid == 0) print*, 'ERROR: unknown `obst_type` (cubes, boxes, or file).'; call abortit
    end select
    !
    ! solid volume, fluid fractions of the velocity nodes, and obstacle height
    !
    sums(:) = 0.
    h_max   = 0.
    do k=1,n(3)
      kk = k + lo(3)-1
      do j=1,n(2)
        do i=1,n(1)
          fu = (1.-psi(i,j,k))*(1.-psi(i+1,j,k))
          fv = (1.-psi(i,j,k))*(1.-psi(i,j+1,k))
          fw = (1.-psi(i,j,k))*(1.-psi(i,j,k+1))
          sums(1) = sums(1) + psi(i,j,k)*dl(1)*dl(2)*dzf_g(kk)
          sums(2) = sums(2) + fu*dl(1)*dl(2)*dzf_g(kk)
          sums(3) = sums(3) + fv*dl(1)*dl(2)*dzf_g(kk)
          sums(4) = sums(4) + fw*dl(1)*dl(2)*dzc_g(kk)
          sums(5) = sums(5) +    dl(1)*dl(2)*dzc_g(kk)
          if(psi(i,j,k) > 0.5) h_max = max(h_max,zf_g(kk))
        end do
      end do
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE,sums ,5,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,h_max,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
    vol_solid = sums(1)
    obst_fluid_frac(1:2) = sums(2:3)/product(l(:))
    obst_fluid_frac(3)   = sums(4)/sums(5)
    if(vol_solid <= 0.) then
      if(myid == 0) print*, 'ERROR: obstacles are enabled but no grid cell is solid.'; call abortit
    end if
    if(any(obst_fluid_frac(:) <= 0.)) then
      if(myid == 0) print*, 'ERROR: the obstacles leave no fluid velocity nodes.'; call abortit
    end if
    if(myid == 0) then
      print*, '*** Obstacles ***'
      print*, 'Maximum height = ',h_max,', solid volume fraction = ',vol_solid/product(l(:))
      print*, 'Fluid fraction of the u, v and w nodes = ',obst_fluid_frac(:)
      print*, 'Number of (enforce, project) sweeps = ',obst_niter
      if(vol_nominal > 0.) then
        if(abs(vol_solid/vol_nominal-1.) > 1.e-6) then
          print*, 'WARNING: the obstacle volume on the grid is ',vol_solid,' against a nominal ',vol_nominal,'.'
          print*, 'Either boxes overlap, or their faces do not coincide with grid faces and have been snapped.'
        end if
      end if
    end if
    !$acc enter data copyin(psi)
  contains
    pure logical function is_in_domain(ii,ng,is_periodic)
      integer, intent(in) :: ii,ng
      logical, intent(in) :: is_periodic
      is_in_domain = is_periodic .or. (ii >= 1 .and. ii <= ng)
    end function is_in_domain
    pure logical function is_in_range(xc,x0,x1,l,is_periodic)
      !
      ! a box may straddle a periodic boundary
      !
      real(rp), intent(in) :: xc,x0,x1,l
      logical , intent(in) :: is_periodic
      if(is_periodic) then
        is_in_range = modulo(xc-x0,l) < x1-x0
      else
        is_in_range = xc > x0 .and. xc < x1
      end if
    end function is_in_range
  end subroutine init_obstacles
  !
  subroutine init_obstacles_none(n)
    !
    ! solid marker of a domain without obstacles, for the routines
    ! that take it into account in any case (e.g., the SGS stresses)
    !
    implicit none
    integer, intent(in), dimension(3) :: n
    if(allocated(psi)) return
    allocate(psi(1-nh_o:n(1)+nh_o,1-nh_o:n(2)+nh_o,1-nh_o:n(3)+nh_o))
    psi(:,:,:) = 0.
    !$acc enter data copyin(psi)
  end subroutine init_obstacles_none
  !
  subroutine obst_enforce(n,nh,nh_g,dli,dzci,dzfi,u,v,w)
    !
    ! sets the velocity at solid nodes to zero, and accumulates the momentum that
    ! is removed there, which gives the total force on the obstacles (see `obst_force_total`)
    !
    implicit none
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   )               :: nh,nh_g
    real(rp), intent(in   ), dimension(3) :: dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi
    real(rp), intent(inout), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp) :: fx,fy,fz,dxdy,fluid
    integer  :: i,j,k
    dxdy = 1._rp/(dli(1)*dli(2))
    fx = 0.; fy = 0.; fz = 0.
    !$acc data copy(fx,fy,fz) async(1)
    !$acc parallel loop collapse(3) default(present) private(fluid) reduction(+:fx,fy,fz) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  PRIVATE(fluid) REDUCTION(+:fx,fy,fz)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i+1,j,k))
          fx = fx + (1._rp-fluid)*u(i,j,k)*dxdy/dzfi(k)
          u(i,j,k) = u(i,j,k)*fluid
          fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i,j+1,k))
          fy = fy + (1._rp-fluid)*v(i,j,k)*dxdy/dzfi(k)
          v(i,j,k) = v(i,j,k)*fluid
          fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i,j,k+1))
          fz = fz + (1._rp-fluid)*w(i,j,k)*dxdy/dzci(k)
          w(i,j,k) = w(i,j,k)*fluid
        end do
      end do
    end do
    !$acc end data
    !$acc wait(1)
    mom_removed(:) = mom_removed(:) + [fx,fy,fz]
  end subroutine obst_enforce
  !
  subroutine obst_force_total(dt,f_body,l,f_tot)
    !
    ! force on the obstacles from the momentum removed at the solid nodes since
    ! the last call (to be called once per time step), net of the uniform body
    ! force `f_body` that acted on them. this is all that the regular stencils
    ! pass to the solid nodes: pressure, the regular diffusive flux, and the
    ! momentum advected into them at the edges of the obstacles, which
    ! `obst_forces` does not account for. the wall shear stress terms that act
    ! on the fluid nodes alone (`obst_wall_flux`, or the wall model) are not
    ! included, and are to be added to obtain the total force
    !
    implicit none
    real(rp), intent(in )               :: dt
    real(rp), intent(in ), dimension(3) :: f_body,l
    real(rp), intent(out), dimension(3) :: f_tot
    f_tot(:) = mom_removed(:)
    mom_removed(:) = 0.
    call MPI_ALLREDUCE(MPI_IN_PLACE,f_tot,3,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    f_tot(:) = f_tot(:)/dt - f_body(:)*(1._rp-obst_fluid_frac(:))*product(l(:))
  end subroutine obst_force_total
  !
  subroutine obst_wall_flux(n,nh,nh_g,dli,dzci,dzfi,visc,u,v,w,dudt,dvdt,dwdt)
    !
    ! adds, to the fluid nodes next to an obstacle surface that is parallel to
    ! the velocity component, the part of the diffusive flux that the regular
    ! stencil misses: visc*u/(d/2) instead of visc*u/d, with d the grid spacing
    ! normal to the surface
    !
    implicit none
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   )               :: nh,nh_g
    real(rp), intent(in   ), dimension(3) :: dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi
    real(rp), intent(in   )               :: visc
    real(rp), intent(in   ), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp), intent(inout), dimension(1:,1:,1:) :: dudt,dvdt,dwdt
    real(rp) :: dxi2,dyi2,fluid,e
    integer  :: i,j,k
    !
    dxi2 = dli(1)**2
    dyi2 = dli(2)**2
    !$acc parallel loop collapse(3) default(present) private(fluid,e) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  PRIVATE(fluid,e)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          !
          ! u: surfaces normal to y and z
          !
          fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i+1,j,k))
          e = 0.5_rp*( (psi(i,j-1,k)+psi(i+1,j-1,k) + psi(i,j+1,k)+psi(i+1,j+1,k))*dyi2 + &
                       (psi(i,j,k-1)+psi(i+1,j,k-1))*(2._rp*dzfi(k)-dzci(k-1))*dzfi(k)  + &
                       (psi(i,j,k+1)+psi(i+1,j,k+1))*(2._rp*dzfi(k)-dzci(k  ))*dzfi(k) )
          dudt(i,j,k) = dudt(i,j,k) - visc*fluid*e*u(i,j,k)
          !
          ! v: surfaces normal to x and z
          !
          fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i,j+1,k))
          e = 0.5_rp*( (psi(i-1,j,k)+psi(i-1,j+1,k) + psi(i+1,j,k)+psi(i+1,j+1,k))*dxi2 + &
                       (psi(i,j,k-1)+psi(i,j+1,k-1))*(2._rp*dzfi(k)-dzci(k-1))*dzfi(k)  + &
                       (psi(i,j,k+1)+psi(i,j+1,k+1))*(2._rp*dzfi(k)-dzci(k  ))*dzfi(k) )
          dvdt(i,j,k) = dvdt(i,j,k) - visc*fluid*e*v(i,j,k)
          !
          ! w: surfaces normal to x and y
          !
          fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i,j,k+1))
          e = 0.5_rp*( (psi(i-1,j,k)+psi(i-1,j,k+1) + psi(i+1,j,k)+psi(i+1,j,k+1))*dxi2 + &
                       (psi(i,j-1,k)+psi(i,j-1,k+1) + psi(i,j+1,k)+psi(i,j+1,k+1))*dyi2 )
          dwdt(i,j,k) = dwdt(i,j,k) - visc*fluid*e*w(i,j,k)
        end do
      end do
    end do
  end subroutine obst_wall_flux
  !
  subroutine obst_scal_flux(n,nh_v,nh_s,nh_g,dli,dzci,dzfi,alpha,u,v,w,s,dsdt)
    !
    ! removes the advective and diffusive fluxes of a scalar through the faces
    ! of the solid cells, which are therefore impermeable and adiabatic; the
    ! scalar is conserved in the fluid whatever the residual velocity at the
    ! solid faces, and is left unchanged inside the obstacles
    !
    implicit none
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   )               :: nh_v,nh_s,nh_g
    real(rp), intent(in   ), dimension(3) :: dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi
    real(rp), intent(in   )               :: alpha
    real(rp), intent(in   ), dimension(1-nh_v:,1-nh_v:,1-nh_v:) :: u,v,w
    real(rp), intent(in   ), dimension(1-nh_s:,1-nh_s:,1-nh_s:) :: s
    real(rp), intent(inout), dimension(:,:,:) :: dsdt
    real(rp) :: dxi,dyi,gxp,gxm,gyp,gym,gzp,gzm
    integer  :: i,j,k
    !
    dxi = dli(1)
    dyi = dli(2)
    !$acc parallel loop collapse(3) default(present) private(gxp,gxm,gyp,gym,gzp,gzm) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  PRIVATE(gxp,gxm,gyp,gym,gzp,gzm)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          gxp = max(psi(i,j,k),psi(i+1,j,k))*(0.5_rp*(s(i+1,j,k)+s(i,j,k))*u(i  ,j,k) - alpha*(s(i+1,j,k)-s(i,j,k))*dxi)
          gxm = max(psi(i,j,k),psi(i-1,j,k))*(0.5_rp*(s(i-1,j,k)+s(i,j,k))*u(i-1,j,k) - alpha*(s(i,j,k)-s(i-1,j,k))*dxi)
          gyp = max(psi(i,j,k),psi(i,j+1,k))*(0.5_rp*(s(i,j+1,k)+s(i,j,k))*v(i,j  ,k) - alpha*(s(i,j+1,k)-s(i,j,k))*dyi)
          gym = max(psi(i,j,k),psi(i,j-1,k))*(0.5_rp*(s(i,j-1,k)+s(i,j,k))*v(i,j-1,k) - alpha*(s(i,j,k)-s(i,j-1,k))*dyi)
          gzp = max(psi(i,j,k),psi(i,j,k+1))*(0.5_rp*(s(i,j,k+1)+s(i,j,k))*w(i,j,k  ) - alpha*(s(i,j,k+1)-s(i,j,k))*dzci(k  ))
          gzm = max(psi(i,j,k),psi(i,j,k-1))*(0.5_rp*(s(i,j,k-1)+s(i,j,k))*w(i,j,k-1) - alpha*(s(i,j,k)-s(i,j,k-1))*dzci(k-1))
          dsdt(i,j,k) = dsdt(i,j,k) + dxi*(gxp-gxm) + dyi*(gyp-gym) + dzfi(k)*(gzp-gzm)
        end do
      end do
    end do
  end subroutine obst_scal_flux
  !
  subroutine obst_leak(n,nh,u,v,w,leak)
    !
    ! largest residual velocity component at the solid nodes
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh
    real(rp), intent(in ), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp), intent(out)               :: leak
    integer :: i,j,k
    leak = 0.
    !$acc data copy(leak) async(1)
    !$acc parallel loop collapse(3) default(present) reduction(max:leak) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  REDUCTION(max:leak)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          leak = max(leak,abs(u(i,j,k))*(1._rp-(1._rp-psi(i,j,k))*(1._rp-psi(i+1,j,k))), &
                          abs(v(i,j,k))*(1._rp-(1._rp-psi(i,j,k))*(1._rp-psi(i,j+1,k))), &
                          abs(w(i,j,k))*(1._rp-(1._rp-psi(i,j,k))*(1._rp-psi(i,j,k+1))))
        end do
      end do
    end do
    !$acc end data
    !$acc wait(1)
    call MPI_ALLREDUCE(MPI_IN_PLACE,leak,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
  end subroutine obst_leak
  !
  subroutine obst_forces(n,nh_v,nh_p,nh_g,dl,dli,dzc,dzf,dzci,dzfi,visc,is_wall_model,u,v,w,p,fp,fv,fvr)
    !
    ! pressure (fp) and viscous (fv) forces that the fluid exerts on the obstacles
    !
    ! the pressure force sums the pressure gradient over the solid velocity nodes,
    ! which telescopes to the pressure difference between the fluid cells on
    ! either side of each obstacle, so whatever the pressure does inside the
    ! solid cancels out. the viscous force is everything the discrete diffusion
    ! operator passes from a fluid node to a solid one, i.e., the regular flux
    ! over each fluid-solid link plus the correction in `obst_wall_flux`. with a
    ! wall model, the molecular flux over the links that are tangential to the
    ! surface is replaced by the modeled stress, which is not included here
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh_v,nh_p,nh_g
    real(rp), intent(in ), dimension(3) :: dl,dli
    real(rp), intent(in ), dimension(1-nh_g:) :: dzc,dzf,dzci,dzfi
    real(rp), intent(in )               :: visc
    logical , intent(in )               :: is_wall_model
    real(rp), intent(in ), dimension(1-nh_v:,1-nh_v:,1-nh_v:) :: u,v,w
    real(rp), intent(in ), dimension(1-nh_p:,1-nh_p:,1-nh_p:) :: p
    real(rp), intent(out), dimension(3) :: fp,fv
    real(rp), intent(out), dimension(3) :: fvr ! part of fv from the regular stencil, i.e., what the solid nodes receive
    real(rp) :: fpx,fpy,fpz,fvx,fvy,fvz,frx,fry,frz
    real(rp) :: dxi2,dyi2,dxdy,s0,sxm,sxp,sym,syp,szm,szp,e,wm,cx,cy
    integer  :: i,j,k
    !
    dxi2 = dli(1)**2
    dyi2 = dli(2)**2
    dxdy = dl(1)*dl(2)
    wm = 0.
    if(is_wall_model) wm = 1.
    cx = (1.-2.*wm)*dxi2
    cy = (1.-2.*wm)*dyi2
    fpx = 0.; fpy = 0.; fpz = 0.
    fvx = 0.; fvy = 0.; fvz = 0.
    frx = 0.; fry = 0.; frz = 0.
    !$acc data copy(fpx,fpy,fpz,fvx,fvy,fvz,frx,fry,frz) async(1)
    !$acc parallel loop collapse(3) default(present) private(s0,sxm,sxp,sym,syp,szm,szp,e) &
    !$acc reduction(+:fpx,fpy,fpz,fvx,fvy,fvz,frx,fry,frz) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  PRIVATE(s0,sxm,sxp,sym,syp,szm,szp,e) &
    !$OMP REDUCTION(+:fpx,fpy,fpz,fvx,fvy,fvz,frx,fry,frz)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          !
          ! x direction (s: 1 at solid u nodes, 0 at fluid ones)
          !
          s0  = 1._rp-(1._rp-psi(i  ,j,k))*(1._rp-psi(i+1,j,k))
          sxm = 1._rp-(1._rp-psi(i-1,j,k))*(1._rp-psi(i  ,j,k))
          sxp = 1._rp-(1._rp-psi(i+1,j,k))*(1._rp-psi(i+2,j,k))
          sym = 1._rp-(1._rp-psi(i,j-1,k))*(1._rp-psi(i+1,j-1,k))
          syp = 1._rp-(1._rp-psi(i,j+1,k))*(1._rp-psi(i+1,j+1,k))
          szm = 1._rp-(1._rp-psi(i,j,k-1))*(1._rp-psi(i+1,j,k-1))
          szp = 1._rp-(1._rp-psi(i,j,k+1))*(1._rp-psi(i+1,j,k+1))
          e = (sxm+sxp)*dxi2 + (sym+syp)*dyi2 + (szm*dzci(k-1)+szp*dzci(k))*dzfi(k) + &
              0.5_rp*( (psi(i,j-1,k)+psi(i+1,j-1,k) + psi(i,j+1,k)+psi(i+1,j+1,k))*cy + &
                       (psi(i,j,k-1)+psi(i+1,j,k-1))*(2._rp*(1._rp-wm)*dzfi(k)-dzci(k-1))*dzfi(k)  + &
                       (psi(i,j,k+1)+psi(i+1,j,k+1))*(2._rp*(1._rp-wm)*dzfi(k)-dzci(k  ))*dzfi(k) )
          fpx = fpx - s0*(p(i+1,j,k)-p(i,j,k))*dli(1)*dxdy*dzf(k)
          fvx = fvx + (1._rp-s0)*visc*e*u(i,j,k)*dxdy*dzf(k)
          frx = frx + (1._rp-s0)*visc*((sxm+sxp)*dxi2 + (sym+syp)*dyi2 + (szm*dzci(k-1)+szp*dzci(k))*dzfi(k))*u(i,j,k)*dxdy*dzf(k)
          !
          ! y direction
          !
          s0  = 1._rp-(1._rp-psi(i,j  ,k))*(1._rp-psi(i,j+1,k))
          sxm = 1._rp-(1._rp-psi(i-1,j,k))*(1._rp-psi(i-1,j+1,k))
          sxp = 1._rp-(1._rp-psi(i+1,j,k))*(1._rp-psi(i+1,j+1,k))
          sym = 1._rp-(1._rp-psi(i,j-1,k))*(1._rp-psi(i,j  ,k))
          syp = 1._rp-(1._rp-psi(i,j+1,k))*(1._rp-psi(i,j+2,k))
          szm = 1._rp-(1._rp-psi(i,j,k-1))*(1._rp-psi(i,j+1,k-1))
          szp = 1._rp-(1._rp-psi(i,j,k+1))*(1._rp-psi(i,j+1,k+1))
          e = (sxm+sxp)*dxi2 + (sym+syp)*dyi2 + (szm*dzci(k-1)+szp*dzci(k))*dzfi(k) + &
              0.5_rp*( (psi(i-1,j,k)+psi(i-1,j+1,k) + psi(i+1,j,k)+psi(i+1,j+1,k))*cx + &
                       (psi(i,j,k-1)+psi(i,j+1,k-1))*(2._rp*(1._rp-wm)*dzfi(k)-dzci(k-1))*dzfi(k)  + &
                       (psi(i,j,k+1)+psi(i,j+1,k+1))*(2._rp*(1._rp-wm)*dzfi(k)-dzci(k  ))*dzfi(k) )
          fpy = fpy - s0*(p(i,j+1,k)-p(i,j,k))*dli(2)*dxdy*dzf(k)
          fvy = fvy + (1._rp-s0)*visc*e*v(i,j,k)*dxdy*dzf(k)
          fry = fry + (1._rp-s0)*visc*((sxm+sxp)*dxi2 + (sym+syp)*dyi2 + (szm*dzci(k-1)+szp*dzci(k))*dzfi(k))*v(i,j,k)*dxdy*dzf(k)
          !
          ! z direction
          !
          s0  = 1._rp-(1._rp-psi(i,j,k  ))*(1._rp-psi(i,j,k+1))
          sxm = 1._rp-(1._rp-psi(i-1,j,k))*(1._rp-psi(i-1,j,k+1))
          sxp = 1._rp-(1._rp-psi(i+1,j,k))*(1._rp-psi(i+1,j,k+1))
          sym = 1._rp-(1._rp-psi(i,j-1,k))*(1._rp-psi(i,j-1,k+1))
          syp = 1._rp-(1._rp-psi(i,j+1,k))*(1._rp-psi(i,j+1,k+1))
          szm = 1._rp-(1._rp-psi(i,j,k-1))*(1._rp-psi(i,j,k  ))
          szp = 1._rp-(1._rp-psi(i,j,k+1))*(1._rp-psi(i,j,k+2))
          e = (sxm+sxp)*dxi2 + (sym+syp)*dyi2 + (szm*dzfi(k)+szp*dzfi(k+1))*dzci(k) + &
              0.5_rp*( (psi(i-1,j,k)+psi(i-1,j,k+1) + psi(i+1,j,k)+psi(i+1,j,k+1))*cx + &
                       (psi(i,j-1,k)+psi(i,j-1,k+1) + psi(i,j+1,k)+psi(i,j+1,k+1))*cy )
          fpz = fpz - s0*(p(i,j,k+1)-p(i,j,k))*dzci(k)*dxdy*dzc(k)
          fvz = fvz + (1._rp-s0)*visc*e*w(i,j,k)*dxdy*dzc(k)
          frz = frz + (1._rp-s0)*visc*((sxm+sxp)*dxi2 + (sym+syp)*dyi2 + (szm*dzfi(k)+szp*dzfi(k+1))*dzci(k))*w(i,j,k)*dxdy*dzc(k)
        end do
      end do
    end do
    !$acc end data
    !$acc wait(1)
    fp(:) = [fpx,fpy,fpz]
    fv(:) = [fvx,fvy,fvz]
    fvr(:) = [frx,fry,frz]
    call MPI_ALLREDUCE(MPI_IN_PLACE,fp,3,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,fv,3,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,fvr,3,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
  end subroutine obst_forces
  !
  subroutine abortit
    implicit none
    if(myid == 0) print*, 'Aborting...'
    call MPI_FINALIZE(ierr)
    error stop
  end subroutine abortit
end module mod_obstacles
