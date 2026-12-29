! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_wmodel
  !
  ! wall model for large-eddy simulations
  !
  ! the wall shear stress is computed from the tangential velocity at the first
  ! grid node off the wall, at a distance d (half a grid cell), assuming the
  ! logarithmic law of the wall, tau_w = u_tau**2 * u_t/|u_t|, with u_t the
  ! velocity vector tangential to the wall and
  !
  !   - `wm_type = 'rough'` : |u_t|/u_tau = log(d/z0)/kappa, for a fully rough
  !                           wall with roughness length z0;
  !   - `wm_type = 'smooth'`: |u_t|/u_tau = log(d*u_tau/visc)/kappa + B, for a
  !                           smooth wall, solved for u_tau with Newton-Raphson
  !                           iterations.
  !
  ! it is applied
  !
  !   - at the surface of the obstacles, in place of the molecular flux between
  !     a fluid node and its solid neighbors;
  !   - at the lower and/or upper domain walls along z selected with
  !     `is_wm_wall`, where a zero-gradient (free-slip) boundary condition must
  !     be prescribed for the tangential velocity, so that the regular stencil
  !     yields no shear stress there.
  !
  use mpi
  use mod_common_mpi, only: myid,ierr
  use mod_obstacles , only: psi
  use mod_types
  implicit none
  private
  public is_wall_model,read_wmodel_input,init_wmodel,wm_flux,wm_f_obst,wm_f_wall
  !
  logical , protected :: is_wall_model = .false.
  character(len=100), protected :: wm_type = 'rough' ! rough | smooth
  real(rp), protected :: wm_z0    = 1.e-4 ! roughness length (rough wall)
  real(rp), protected :: wm_kappa = 0.41  ! von Karman constant
  real(rp), protected :: wm_b     = 5.2   ! log-law intercept (smooth wall)
  logical , protected, dimension(0:1) :: is_wm_wall = [.false.,.false.] ! lower and upper domain walls along z
  !
  real(rp), protected, dimension(3) :: wm_f_obst = 0. ! modeled force on the obstacles (last evaluation)
  real(rp), protected, dimension(3) :: wm_f_wall = 0. ! modeled force on the domain walls (last evaluation)
  logical , dimension(0:1) :: is_wm_bound ! modeled domain walls that this task touches
  logical  :: is_smooth
  real(rp) :: cdx,cdy                         ! rough-wall drag coefficients of the faces normal to x and y
  real(rp), allocatable, dimension(:) :: cdz ! and to z
  logical , allocatable, dimension(:,:,:) :: is_near
  !$acc declare copyin(is_smooth,wm_z0,wm_kappa,wm_b)
  contains
  subroutine read_wmodel_input()
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
    character(len=255)  :: input_file
    character(len=1024) :: c_iomsg
    integer :: iunit,ierr_io
    namelist /wall_model/ is_wall_model,wm_type,wm_z0,wm_kappa,wm_b,is_wm_wall
    !
    input_file = 'input.nml'
    if(command_argument_count() == 1) call get_command_argument(1,input_file)
    open(newunit=iunit,file=trim(input_file),status='old',action='read',iostat=ierr_io,iomsg=c_iomsg)
    if(ierr_io == 0) then
      read(iunit,nml=wall_model,iostat=ierr_io,iomsg=c_iomsg)
      close(iunit)
    end if
    if(ierr_io /= 0 .and. ierr_io /= iostat_end) then
      if(myid == 0) print*, 'ERROR: reading `wall_model` namelist: ', trim(c_iomsg)
      call abortit
    end if
  end subroutine read_wmodel_input
  !
  subroutine init_wmodel(nh_g,dl,dzf_g,ng,cbcvel,is_bound,is_incompatible)
    implicit none
    integer         , intent(in), dimension(3)       :: ng
    integer         , intent(in)                     :: nh_g
    real(rp)        , intent(in), dimension(3)       :: dl
    real(rp)        , intent(in), dimension(1-nh_g:) :: dzf_g
    character(len=1), intent(in), dimension(0:1,3,3) :: cbcvel
    logical         , intent(in), dimension(0:1,3)   :: is_bound
    logical         , intent(in)                     :: is_incompatible ! e.g., implicit diffusion
    integer :: ib
    !
    if(is_incompatible) then
      if(myid == 0) print*, 'ERROR: the wall model requires explicit diffusion (`is_impdiff = F`).'; call abortit
    end if
    select case(trim(wm_type))
    case('rough')
      is_smooth = .false.
      if(wm_z0 <= 0. .or. 0.5*min(dl(1),dl(2),minval(dzf_g(1:ng(3)))) <= exp(1._rp)*wm_z0) then
        if(myid == 0) print*, 'ERROR: the first grid node off the wall must be well above the roughness length `wm_z0`.'
        call abortit
      end if
    case('smooth')
      is_smooth = .true.
    case default
      if(myid == 0) print*, 'ERROR: unknown `wm_type` (rough or smooth).'; call abortit
    end select
    do ib=0,1
      if(is_wm_wall(ib)) then
        if(any(cbcvel(ib,3,1:2) /= 'N') .or. cbcvel(ib,3,3) /= 'D') then
          if(myid == 0) print*, 'ERROR: a modeled wall along z needs zero-gradient boundary conditions (N) for u and v,'
          if(myid == 0) print*, 'and a Dirichlet one (D) for w.'
          call abortit
        end if
      end if
      is_wm_bound(ib) = is_wm_wall(ib).and.is_bound(ib,3)
    end do
    !$acc update device(is_smooth,wm_z0,wm_kappa,wm_b)
    if(myid == 0) print*, '*** Wall model: ',trim(wm_type),' wall, modeled domain walls along z = ',is_wm_wall,' ***'
  end subroutine init_wmodel
  !
  subroutine wm_flux(n,nh,nh_g,dli,dzci,dzfi,visc,u,v,w,dudt,dvdt,dwdt)
    !
    ! adds the modeled wall shear stress to the right-hand side of the momentum
    ! equations, and removes the molecular flux towards the solid nodes that it
    ! replaces; the links at an obstacle edge, where only one of the two cells
    ! behind the face is solid, get half of both
    !
    implicit none
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   )               :: nh,nh_g
    real(rp), intent(in   ), dimension(3) :: dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi
    real(rp), intent(in   )               :: visc
    real(rp), intent(in   ), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp), intent(inout), dimension(1:,1:,1:) :: dudt,dvdt,dwdt
    real(rp) :: dxi,dyi,dxi2,dyi2,dxdy,dhx,dhy,dhz,cz
    real(rp) :: fluid,ha,hb,hzm,hzp,ut,vt,wt,um,tau,wall
    real(rp) :: fox,foy,foz,fwx,fwy
    logical  :: is_wm_lo,is_wm_up
    integer  :: i,j,k,nz
    !
    dxi  = dli(1); dyi  = dli(2)
    dxi2 = dxi**2; dyi2 = dyi**2
    dxdy = 1._rp/(dxi*dyi)
    dhx  = 0.5_rp/dxi; dhy = 0.5_rp/dyi
    nz   = n(3)
    if(.not.allocated(cdz)) then
      allocate(cdz(nz))
      cdx = 0.; cdy = 0.; cdz(:) = 0.
      if(.not.is_smooth) then
        cdx = (wm_kappa/log(dhx/wm_z0))**2
        cdy = (wm_kappa/log(dhy/wm_z0))**2
        do k=1,nz
          cdz(k) = (wm_kappa/log(0.5_rp/dzfi(k)/wm_z0))**2
        end do
      end if
      !$acc enter data copyin(cdz)
      !
      ! cells with a modeled surface in their neighborhood: the only ones where there is something to compute
      !
      allocate(is_near(n(1),n(2),nz))
      do k=1,nz
        do j=1,n(2)
          do i=1,n(1)
            is_near(i,j,k) = any(psi(i-1:i+1,j-1:j+1,k-1:k+1) > 0._rp) .or. &
                             (is_wm_bound(0) .and. k == 1) .or. (is_wm_bound(1) .and. k == nz)
          end do
        end do
      end do
      !$acc enter data copyin(is_near)
    end if
    nz   = n(3)
    is_wm_lo = is_wm_bound(0)
    is_wm_up = is_wm_bound(1)
    fox = 0.; foy = 0.; foz = 0.
    fwx = 0.; fwy = 0.
    !$acc data copy(fox,foy,foz,fwx,fwy) async(1)
    !$acc parallel loop collapse(3) default(present) async(1) &
    !$acc private(fluid,ha,hb,hzm,hzp,ut,vt,wt,um,tau,wall,dhz,cz) reduction(+:fox,foy,foz,fwx,fwy)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared) &
    !$OMP PRIVATE(fluid,ha,hb,hzm,hzp,ut,vt,wt,um,tau,wall,dhz,cz) REDUCTION(+:fox,foy,foz,fwx,fwy)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          if(is_near(i,j,k)) then
            !
            ! modeled domain walls below and/or above this cell
            !
            wall = 0._rp
            if(is_wm_lo .and. k == 1 ) wall = wall + 1._rp
            if(is_wm_up .and. k == nz) wall = wall + 1._rp
            dhz = 0.5_rp/dzfi(k)
            !
            ! u: surfaces normal to y (tangential velocity (u,w)) and to z (tangential velocity (u,v))
            !
            fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i+1,j,k))
            ut  = u(i,j,k)
            vt  = 0.25_rp*(v(i,j,k)+v(i+1,j,k)+v(i,j-1,k)+v(i+1,j-1,k))
            wt  = 0.25_rp*(w(i,j,k)+w(i+1,j,k)+w(i,j,k-1)+w(i+1,j,k-1))
            ha  = 0.5_rp*(psi(i,j-1,k)+psi(i+1,j-1,k) + psi(i,j+1,k)+psi(i+1,j+1,k))
            hzm = 0.5_rp*(psi(i,j,k-1)+psi(i+1,j,k-1))
            hzp = 0.5_rp*(psi(i,j,k+1)+psi(i+1,j,k+1))
            tau = 0._rp
            cz  = 0._rp
            if(fluid*ha > 0._rp) then
              um  = sqrt(ut**2+wt**2)
              tau = fluid*ha*wm_coeff(um,dhy,visc,cdy)*ut*dyi
            end if
            if(fluid*(hzm+hzp+wall) > 0._rp) then
              um  = sqrt(ut**2+vt**2)
              cz  = fluid*wm_coeff(um,dhz,visc,cdz(k))*ut
              tau = tau + (hzm+hzp)*cz*dzfi(k)
            end if
            fox = fox + tau*dxdy/dzfi(k)
            fwx = fwx + wall*cz*dxdy
            dudt(i,j,k) = dudt(i,j,k) - tau - wall*cz*dzfi(k) + &
                          fluid*visc*ut*(ha*dyi2 + (hzm*dzci(k-1)+hzp*dzci(k))*dzfi(k))
            !
            ! v: surfaces normal to x (tangential velocity (v,w)) and to z (tangential velocity (u,v))
            !
            fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i,j+1,k))
            vt  = v(i,j,k)
            ut  = 0.25_rp*(u(i,j,k)+u(i-1,j,k)+u(i,j+1,k)+u(i-1,j+1,k))
            wt  = 0.25_rp*(w(i,j,k)+w(i,j+1,k)+w(i,j,k-1)+w(i,j+1,k-1))
            ha  = 0.5_rp*(psi(i-1,j,k)+psi(i-1,j+1,k) + psi(i+1,j,k)+psi(i+1,j+1,k))
            hzm = 0.5_rp*(psi(i,j,k-1)+psi(i,j+1,k-1))
            hzp = 0.5_rp*(psi(i,j,k+1)+psi(i,j+1,k+1))
            tau = 0._rp
            cz  = 0._rp
            if(fluid*ha > 0._rp) then
              um  = sqrt(vt**2+wt**2)
              tau = fluid*ha*wm_coeff(um,dhx,visc,cdx)*vt*dxi
            end if
            if(fluid*(hzm+hzp+wall) > 0._rp) then
              um  = sqrt(ut**2+vt**2)
              cz  = fluid*wm_coeff(um,dhz,visc,cdz(k))*vt
              tau = tau + (hzm+hzp)*cz*dzfi(k)
            end if
            foy = foy + tau*dxdy/dzfi(k)
            fwy = fwy + wall*cz*dxdy
            dvdt(i,j,k) = dvdt(i,j,k) - tau - wall*cz*dzfi(k) + &
                          fluid*visc*vt*(ha*dxi2 + (hzm*dzci(k-1)+hzp*dzci(k))*dzfi(k))
            !
            ! w: surfaces normal to x (tangential velocity (v,w)) and to y (tangential velocity (u,w))
            !
            fluid = (1._rp-psi(i,j,k))*(1._rp-psi(i,j,k+1))
            wt  = w(i,j,k)
            ut  = 0.25_rp*(u(i,j,k)+u(i-1,j,k)+u(i,j,k+1)+u(i-1,j,k+1))
            vt  = 0.25_rp*(v(i,j,k)+v(i,j-1,k)+v(i,j,k+1)+v(i,j-1,k+1))
            ha  = 0.5_rp*(psi(i-1,j,k)+psi(i-1,j,k+1) + psi(i+1,j,k)+psi(i+1,j,k+1))
            hb  = 0.5_rp*(psi(i,j-1,k)+psi(i,j-1,k+1) + psi(i,j+1,k)+psi(i,j+1,k+1))
            tau = 0._rp
            if(fluid*ha > 0._rp) tau = tau + fluid*ha*wm_coeff(sqrt(vt**2+wt**2),dhx,visc,cdx)*wt*dxi
            if(fluid*hb > 0._rp) tau = tau + fluid*hb*wm_coeff(sqrt(ut**2+wt**2),dhy,visc,cdy)*wt*dyi
            foz = foz + tau*dxdy/dzci(k)
            dwdt(i,j,k) = dwdt(i,j,k) - tau + fluid*visc*wt*(ha*dxi2 + hb*dyi2)
          end if
        end do
      end do
    end do
    !$acc end data
    !$acc wait(1)
    wm_f_obst(:) = [fox,foy,foz]
    wm_f_wall(:) = [fwx,fwy,0._rp]
    call MPI_ALLREDUCE(MPI_IN_PLACE,wm_f_obst,3,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,wm_f_wall,3,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
  end subroutine wm_flux
  !
  pure real(rp) function wm_coeff(um,d,visc,cd) result(c)
    !
    ! wall shear stress per unit tangential velocity, u_tau**2/|u_t|, from the
    ! magnitude of the tangential velocity `um` at a distance `d` from the wall
    !
    !$acc routine seq
    implicit none
    real(rp), intent(in) :: um,d,visc,cd ! cd: rough-wall drag coefficient, (kappa/log(d/z0))**2
    real(rp) :: re,y,ey,f
    integer  :: iter
    if(.not.is_smooth) then
      c = cd*um
    else
      !
      ! the log law, um/utau = log(d*utau/visc)/kappa + B, is solved for y = log(d*utau/visc)
      ! with Newton-Raphson iterations: re*exp(-y) = y/kappa + B, with re = um*d/visc.
      ! with this form and initial guess, five iterations converge to round-off whatever the
      ! velocity. the lower bound of utau is that of CaLES
      !
      re = um*d/visc
      if(re < 400._rp) then
        y = 0.5_rp*log(re + tiny(1._rp)) ! um/utau = d*utau/visc
      else
        y = log(re) - log(log(re)/wm_kappa)
      end if
      y  = max(y,-wm_kappa*wm_b)
      do iter=1,5
        ey = re*exp(-y)
        f  = ey - y/wm_kappa - wm_b
        y  = max(y + f/(ey + 1._rp/wm_kappa),-wm_kappa*wm_b)
      end do
      c = (visc/d*exp(y))**2/(um + tiny(1._rp))
    end if
  end function wm_coeff
  !
  subroutine abortit
    implicit none
    if(myid == 0) print*, 'Aborting...'
    call MPI_FINALIZE(ierr)
    error stop
  end subroutine abortit
end module mod_wmodel
