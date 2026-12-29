! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_sgs
  !
  ! large-eddy simulation with eddy-viscosity subgrid-scale (SGS) models
  !
  ! the momentum equation gains the divergence of the SGS stress,
  ! tau_ij = nu_t*(du_i/dx_j + du_j/dx_i). both halves of the strain rate are
  ! kept: as nu_t varies in space, the transposed part does not vanish by
  ! continuity as it does for the molecular term.
  !
  ! nu_t is defined at the cell centers. normal stresses are computed at the
  ! cell centers and shear stresses at the cell edges, where the two velocity
  ! differences that make up the strain rate are co-located, so the SGS term
  ! conserves momentum to machine precision.
  !
  ! nu_t is reflected across a no-slip wall, so its value at the wall is
  ! exactly zero and the wall shear stress remains purely molecular. the same
  ! holds at the surface of obstacles: nu_t is set to zero at the cell edges
  ! that touch a solid cell. there is no wall model here.
  !
  ! the SGS term is integrated explicitly in time, also when the molecular
  ! diffusion is integrated implicitly.
  !
  ! transported scalars gain the divergence of the SGS flux, (nu_t/Pr_t)*ds/dx_i,
  ! with a constant turbulent Prandtl (or Schmidt) number.
  !
  use mpi
  use mod_common_mpi, only: myid,ierr
  use mod_obstacles , only: psi
  use mod_types
  implicit none
  private
  public is_les,read_sgs_input,init_sgs,cmpt_nut,sgs_diff,sgs_scal,sgs_dtmax,nut
  !
  integer, parameter :: SGS_SMAGORINSKY = 1, SGS_WALE = 2, SGS_VREMAN = 3, SGS_CONSTANT = 4
  !
  logical           , protected :: is_les    = .false.
  character(len=100), protected :: sgs_model = 'wale' ! wale | vreman | smagorinsky | constant
  real(rp)          , protected :: sgs_coeff = -1.    ! model coefficient; negative -> default value of the model
  real(rp)          , protected :: sgs_prt   = 0.7    ! turbulent Prandtl/Schmidt number of the transported scalars
  !
  integer :: isgs_model
  character(len=1), dimension(0:1,3) :: cbcnut
  real(rp)        , dimension(0:1,3) ::  bcnut
  real(rp), allocatable, dimension(:,:,:) :: nut ! eddy viscosity at the cell centers, with one ghost cell
  real(rp), allocatable, dimension(:) :: del2    ! square of the filter width, (dx*dy*dz)**(2/3)
  contains
  subroutine read_sgs_input()
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
    character(len=255)  :: input_file
    character(len=1024) :: c_iomsg
    integer :: iunit,ierr_io
    namelist /les/ is_les,sgs_model,sgs_coeff,sgs_prt
    !
    input_file = 'input.nml'
    if(command_argument_count() == 1) call get_command_argument(1,input_file)
    open(newunit=iunit,file=trim(input_file),status='old',action='read',iostat=ierr_io,iomsg=c_iomsg)
    if(ierr_io == 0) then
      read(iunit,nml=les,iostat=ierr_io,iomsg=c_iomsg)
      close(iunit)
    end if
    if(ierr_io /= 0 .and. ierr_io /= iostat_end) then
      if(myid == 0) print*, 'ERROR: reading `les` namelist: ', trim(c_iomsg)
      call abortit
    end if
  end subroutine read_sgs_input
  !
  subroutine init_sgs(n,cbcvel)
    implicit none
    integer         , intent(in), dimension(3)       :: n
    character(len=1), intent(in), dimension(0:1,3,3) :: cbcvel
    integer :: ib,idir,itang
    !
    select case(trim(sgs_model))
    case('smagorinsky')
      isgs_model = SGS_SMAGORINSKY
      if(sgs_coeff < 0.) sgs_coeff = 0.1
    case('wale')
      isgs_model = SGS_WALE
      if(sgs_coeff < 0.) sgs_coeff = 0.325
    case('vreman')
      isgs_model = SGS_VREMAN
      if(sgs_coeff < 0.) sgs_coeff = 0.07
    case('constant') ! uniform eddy viscosity equal to `sgs_coeff`, for testing
      isgs_model = SGS_CONSTANT
      if(sgs_coeff < 0.) sgs_coeff = 0.
    case default
      if(myid == 0) print*, 'ERROR: unknown `sgs_model` (wale, vreman, smagorinsky, or constant).'; call abortit
    end select
    if(myid == 0) print*, '*** LES: SGS model = ',trim(sgs_model),', coefficient = ',sgs_coeff,' ***'
    !
    ! boundary conditions for nu_t: zero at no-slip walls, zero gradient otherwise
    !
    bcnut(:,:) = 0.
    do idir=1,3
      itang = mod(idir,3)+1 ! a velocity component tangential to the boundary
      do ib=0,1
        select case(cbcvel(ib,idir,itang))
        case('P')
          cbcnut(ib,idir) = 'P'
        case('D')
          cbcnut(ib,idir) = 'D'
        case default
          cbcnut(ib,idir) = 'N'
        end select
        if(isgs_model == SGS_CONSTANT .and. cbcnut(ib,idir) == 'D') cbcnut(ib,idir) = 'N'
      end do
    end do
    allocate(nut(0:n(1)+1,0:n(2)+1,0:n(3)+1))
    nut(:,:,:) = 0.
    !$acc enter data copyin(nut)
  end subroutine init_sgs
  !
  subroutine cmpt_nut(n,nh,nh_g,dl,dli,dzc,dzf,dzci,nb,is_bound,u,v,w)
    !
    ! computes the eddy viscosity, including its ghost cells
    !
    use mod_bound, only: boundp
    implicit none
    integer , intent(in), dimension(3) :: n
    integer , intent(in)               :: nh,nh_g
    real(rp), intent(in), dimension(3) :: dl,dli
    real(rp), intent(in), dimension(1-nh_g:) :: dzc,dzf,dzci
    integer , intent(in), dimension(0:1,3) :: nb
    logical , intent(in), dimension(0:1,3) :: is_bound
    real(rp), intent(in), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp) :: dx,dy,dz,dxi,dyi,coeff
    real(rp) :: g11,g12,g13,g21,g22,g23,g31,g32,g33
    real(rp) :: s2,sd2,tr,q11,q12,q13,q21,q22,q23,q31,q32,q33
    real(rp) :: b11,b12,b13,b22,b23,b33,bb,aa,nu
    integer  :: i,j,k,imodel
    !
    dx = dl(1); dxi = dli(1)
    dy = dl(2); dyi = dli(2)
    coeff  = sgs_coeff
    imodel = isgs_model
    if(.not.allocated(del2)) then
      allocate(del2(n(3)))
      do k=1,n(3)
        del2(k) = (dx*dy*dzf(k))**(2._rp/3._rp)
      end do
      !$acc enter data copyin(del2)
    end if
    !$acc parallel loop collapse(3) default(present) async(1) &
    !$acc private(dz,g11,g12,g13,g21,g22,g23,g31,g32,g33,s2,sd2,tr,q11,q12,q13,q21,q22,q23,q31,q32,q33) &
    !$acc private(b11,b12,b13,b22,b23,b33,bb,aa,nu)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared) &
    !$OMP PRIVATE(dz,g11,g12,g13,g21,g22,g23,g31,g32,g33,s2,sd2,tr,q11,q12,q13,q21,q22,q23,q31,q32,q33) &
    !$OMP PRIVATE(b11,b12,b13,b22,b23,b33,bb,aa,nu)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          !
          ! velocity gradient tensor at the cell center, g_ij = du_i/dx_j
          !
          dz  = dzf(k)
          g11 = (u(i,j,k)-u(i-1,j,k))*dxi
          g22 = (v(i,j,k)-v(i,j-1,k))*dyi
          g33 = (w(i,j,k)-w(i,j,k-1))/dz
          g12 = 0.25_rp*dyi*((u(i,j+1,k)+u(i-1,j+1,k))-(u(i,j-1,k)+u(i-1,j-1,k)))
          g13 = 0.25_rp*(((u(i,j,k+1)+u(i-1,j,k+1))-(u(i,j,k  )+u(i-1,j,k  )))*dzci(k  ) + &
                         ((u(i,j,k  )+u(i-1,j,k  ))-(u(i,j,k-1)+u(i-1,j,k-1)))*dzci(k-1))
          g21 = 0.25_rp*dxi*((v(i+1,j,k)+v(i+1,j-1,k))-(v(i-1,j,k)+v(i-1,j-1,k)))
          g23 = 0.25_rp*(((v(i,j,k+1)+v(i,j-1,k+1))-(v(i,j,k  )+v(i,j-1,k  )))*dzci(k  ) + &
                         ((v(i,j,k  )+v(i,j-1,k  ))-(v(i,j,k-1)+v(i,j-1,k-1)))*dzci(k-1))
          g31 = 0.25_rp*dxi*((w(i+1,j,k)+w(i+1,j,k-1))-(w(i-1,j,k)+w(i-1,j,k-1)))
          g32 = 0.25_rp*dyi*((w(i,j+1,k)+w(i,j+1,k-1))-(w(i,j-1,k)+w(i,j-1,k-1)))
          !
          nu = 0._rp
          if(imodel == SGS_SMAGORINSKY .or. imodel == SGS_WALE) then
            s2 = g11**2 + g22**2 + g33**2 + 0.5_rp*((g12+g21)**2 + (g13+g31)**2 + (g23+g32)**2) ! S_ij*S_ij
            if(imodel == SGS_SMAGORINSKY) then
              nu = coeff**2*del2(k)*sqrt(2._rp*s2)
            else
              !
              ! Nicoud & Ducros, Flow Turbul. Combust. 62, 183-200 (1999)
              !
              q11 = g11*g11 + g12*g21 + g13*g31
              q12 = g11*g12 + g12*g22 + g13*g32
              q13 = g11*g13 + g12*g23 + g13*g33
              q21 = g21*g11 + g22*g21 + g23*g31
              q22 = g21*g12 + g22*g22 + g23*g32
              q23 = g21*g13 + g22*g23 + g23*g33
              q31 = g31*g11 + g32*g21 + g33*g31
              q32 = g31*g12 + g32*g22 + g33*g32
              q33 = g31*g13 + g32*g23 + g33*g33
              tr  = (q11+q22+q33)/3._rp
              sd2 = (q11-tr)**2 + (q22-tr)**2 + (q33-tr)**2 + 0.5_rp*((q12+q21)**2 + (q13+q31)**2 + (q23+q32)**2)
              ! (powers written with square roots, which are much cheaper)
              !
              nu  = coeff**2*del2(k)*sd2*sqrt(sd2)/(s2*s2*sqrt(s2) + sd2*sqrt(sqrt(sd2)) + 1.e-30_rp)
            end if
          else if(imodel == SGS_VREMAN) then
            !
            ! Vreman, Phys. Fluids 16, 3670-3681 (2004)
            !
            b11 = dx**2*g11*g11 + dy**2*g12*g12 + dz**2*g13*g13
            b12 = dx**2*g11*g21 + dy**2*g12*g22 + dz**2*g13*g23
            b13 = dx**2*g11*g31 + dy**2*g12*g32 + dz**2*g13*g33
            b22 = dx**2*g21*g21 + dy**2*g22*g22 + dz**2*g23*g23
            b23 = dx**2*g21*g31 + dy**2*g22*g32 + dz**2*g23*g33
            b33 = dx**2*g31*g31 + dy**2*g32*g32 + dz**2*g33*g33
            bb  = b11*b22 - b12**2 + b11*b33 - b13**2 + b22*b33 - b23**2
            aa  = g11**2 + g12**2 + g13**2 + g21**2 + g22**2 + g23**2 + g31**2 + g32**2 + g33**2
            nu  = coeff*sqrt(max(bb,0._rp)/(aa + 1.e-30_rp))
          else
            nu = coeff
          end if
          nut(i,j,k) = nu*(1._rp-psi(i,j,k))
        end do
      end do
    end do
    call boundp(cbcnut,n,1,nh_g,bcnut,nb,is_bound,dl,dzc,nut)
  end subroutine cmpt_nut
  !
  subroutine sgs_diff(n,nh,nh_g,dli,dzci,dzfi,u,v,w,dudt,dvdt,dwdt)
    !
    ! adds the divergence of the SGS stress to the right-hand side of the momentum equations
    !
    implicit none
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   )               :: nh,nh_g
    real(rp), intent(in   ), dimension(3) :: dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi
    real(rp), intent(in   ), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp), intent(inout), dimension(1:,1:,1:) :: dudt,dvdt,dwdt
    real(rp) :: dxi,dyi
    real(rp) :: o000,op00,om00,o0p0,o0m0,o00p,o00m,opp0,opm0,omp0,op0p,op0m,om0p,o0pp,o0pm,o0mp
    real(rp) :: t11p,t11m,t22p,t22m,t33p,t33m
    real(rp) :: txy_pp,txy_pm,txy_mp,txz_pp,txz_pm,txz_mp,tyz_pp,tyz_pm,tyz_mp
    integer  :: i,j,k
    !
    dxi = dli(1)
    dyi = dli(2)
    !$acc parallel loop collapse(3) default(present) async(1) &
    !$acc private(o000,op00,om00,o0p0,o0m0,o00p,o00m,opp0,opm0,omp0,op0p,op0m,om0p,o0pp,o0pm,o0mp) &
    !$acc private(t11p,t11m,t22p,t22m,t33p,t33m,txy_pp,txy_pm,txy_mp,txz_pp,txz_pm,txz_mp,tyz_pp,tyz_pm,tyz_mp)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared) &
    !$OMP PRIVATE(o000,op00,om00,o0p0,o0m0,o00p,o00m,opp0,opm0,omp0,op0p,op0m,om0p,o0pp,o0pm,o0mp) &
    !$OMP PRIVATE(t11p,t11m,t22p,t22m,t33p,t33m,txy_pp,txy_pm,txy_mp,txz_pp,txz_pm,txz_mp,tyz_pp,tyz_pm,tyz_mp)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          !
          ! fluid markers of the neighboring cells (0 in solid cells), to set
          ! nu_t to zero at the cell edges that touch an obstacle
          !
          o000 = 1._rp-psi(i  ,j  ,k  )
          op00 = 1._rp-psi(i+1,j  ,k  ); om00 = 1._rp-psi(i-1,j  ,k  )
          o0p0 = 1._rp-psi(i  ,j+1,k  ); o0m0 = 1._rp-psi(i  ,j-1,k  )
          o00p = 1._rp-psi(i  ,j  ,k+1); o00m = 1._rp-psi(i  ,j  ,k-1)
          opp0 = 1._rp-psi(i+1,j+1,k  ); opm0 = 1._rp-psi(i+1,j-1,k  ); omp0 = 1._rp-psi(i-1,j+1,k  )
          op0p = 1._rp-psi(i+1,j  ,k+1); op0m = 1._rp-psi(i+1,j  ,k-1); om0p = 1._rp-psi(i-1,j  ,k+1)
          o0pp = 1._rp-psi(i  ,j+1,k+1); o0pm = 1._rp-psi(i  ,j+1,k-1); o0mp = 1._rp-psi(i  ,j-1,k+1)
          !
          ! normal stresses at the cell centers
          !
          t11p = 2._rp*nut(i+1,j,k)*(u(i+1,j,k)-u(i  ,j,k))*dxi
          t11m = 2._rp*nut(i  ,j,k)*(u(i  ,j,k)-u(i-1,j,k))*dxi
          t22p = 2._rp*nut(i,j+1,k)*(v(i,j+1,k)-v(i,j  ,k))*dyi
          t22m = 2._rp*nut(i,j  ,k)*(v(i,j  ,k)-v(i,j-1,k))*dyi
          t33p = 2._rp*nut(i,j,k+1)*(w(i,j,k+1)-w(i,j,k  ))*dzfi(k+1)
          t33m = 2._rp*nut(i,j,k  )*(w(i,j,k  )-w(i,j,k-1))*dzfi(k  )
          !
          ! shear stresses at the cell edges; e.g., txy_pm is at (i+1/2,j-1/2,k)
          !
          txy_pp = 0.25_rp*(nut(i,j  ,k)+nut(i+1,j  ,k)+nut(i,j+1,k)+nut(i+1,j+1,k))*o000*op00*o0p0*opp0* &
                   ((u(i  ,j+1,k)-u(i  ,j  ,k))*dyi + (v(i+1,j  ,k)-v(i  ,j  ,k))*dxi)
          txy_pm = 0.25_rp*(nut(i,j-1,k)+nut(i+1,j-1,k)+nut(i,j  ,k)+nut(i+1,j  ,k))*o0m0*opm0*o000*op00* &
                   ((u(i  ,j  ,k)-u(i  ,j-1,k))*dyi + (v(i+1,j-1,k)-v(i  ,j-1,k))*dxi)
          txy_mp = 0.25_rp*(nut(i-1,j,k)+nut(i  ,j  ,k)+nut(i-1,j+1,k)+nut(i,j+1,k))*om00*o000*omp0*o0p0* &
                   ((u(i-1,j+1,k)-u(i-1,j  ,k))*dyi + (v(i  ,j  ,k)-v(i-1,j  ,k))*dxi)
          txz_pp = 0.25_rp*(nut(i,j,k  )+nut(i+1,j,k  )+nut(i,j,k+1)+nut(i+1,j,k+1))*o000*op00*o00p*op0p* &
                   ((u(i  ,j,k+1)-u(i  ,j,k  ))*dzci(k  ) + (w(i+1,j,k  )-w(i  ,j,k  ))*dxi)
          txz_pm = 0.25_rp*(nut(i,j,k-1)+nut(i+1,j,k-1)+nut(i,j,k  )+nut(i+1,j,k  ))*o00m*op0m*o000*op00* &
                   ((u(i  ,j,k  )-u(i  ,j,k-1))*dzci(k-1) + (w(i+1,j,k-1)-w(i  ,j,k-1))*dxi)
          txz_mp = 0.25_rp*(nut(i-1,j,k)+nut(i  ,j,k  )+nut(i-1,j,k+1)+nut(i,j,k+1))*om00*o000*om0p*o00p* &
                   ((u(i-1,j,k+1)-u(i-1,j,k  ))*dzci(k  ) + (w(i  ,j,k  )-w(i-1,j,k  ))*dxi)
          tyz_pp = 0.25_rp*(nut(i,j,k  )+nut(i,j+1,k  )+nut(i,j,k+1)+nut(i,j+1,k+1))*o000*o0p0*o00p*o0pp* &
                   ((v(i,j  ,k+1)-v(i,j  ,k  ))*dzci(k  ) + (w(i,j+1,k  )-w(i,j  ,k  ))*dyi)
          tyz_pm = 0.25_rp*(nut(i,j,k-1)+nut(i,j+1,k-1)+nut(i,j,k  )+nut(i,j+1,k  ))*o00m*o0pm*o000*o0p0* &
                   ((v(i,j  ,k  )-v(i,j  ,k-1))*dzci(k-1) + (w(i,j+1,k-1)-w(i,j  ,k-1))*dyi)
          tyz_mp = 0.25_rp*(nut(i,j-1,k)+nut(i,j  ,k  )+nut(i,j-1,k+1)+nut(i,j,k+1))*o0m0*o000*o0mp*o00p* &
                   ((v(i,j-1,k+1)-v(i,j-1,k  ))*dzci(k  ) + (w(i,j  ,k  )-w(i,j-1,k  ))*dyi)
          !
          dudt(i,j,k) = dudt(i,j,k) + (t11p  -t11m  )*dxi + (txy_pp-txy_pm)*dyi + (txz_pp-txz_pm)*dzfi(k)
          dvdt(i,j,k) = dvdt(i,j,k) + (txy_pp-txy_mp)*dxi + (t22p  -t22m  )*dyi + (tyz_pp-tyz_pm)*dzfi(k)
          dwdt(i,j,k) = dwdt(i,j,k) + (txz_pp-txz_mp)*dxi + (tyz_pp-tyz_mp)*dyi + (t33p  -t33m  )*dzci(k)
        end do
      end do
    end do
  end subroutine sgs_diff
  !
  subroutine sgs_scal(n,nh_s,nh_g,dli,dzci,dzfi,s,dsdt)
    !
    ! adds the divergence of the SGS flux of a scalar; the eddy diffusivity
    ! vanishes at the faces of the solid cells
    !
    implicit none
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   )               :: nh_s,nh_g
    real(rp), intent(in   ), dimension(3) :: dli
    real(rp), intent(in   ), dimension(1-nh_g:) :: dzci,dzfi
    real(rp), intent(in   ), dimension(1-nh_s:,1-nh_s:,1-nh_s:) :: s
    real(rp), intent(inout), dimension(:,:,:) :: dsdt
    real(rp) :: dxi,dyi,prti,gxp,gxm,gyp,gym,gzp,gzm
    integer  :: i,j,k
    !
    dxi  = dli(1)
    dyi  = dli(2)
    prti = 0.5_rp/sgs_prt
    !$acc parallel loop collapse(3) default(present) private(gxp,gxm,gyp,gym,gzp,gzm) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  PRIVATE(gxp,gxm,gyp,gym,gzp,gzm)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          gxp = (1._rp-max(psi(i,j,k),psi(i+1,j,k)))*(nut(i,j,k)+nut(i+1,j,k))*(s(i+1,j,k)-s(i,j,k))*dxi
          gxm = (1._rp-max(psi(i,j,k),psi(i-1,j,k)))*(nut(i,j,k)+nut(i-1,j,k))*(s(i,j,k)-s(i-1,j,k))*dxi
          gyp = (1._rp-max(psi(i,j,k),psi(i,j+1,k)))*(nut(i,j,k)+nut(i,j+1,k))*(s(i,j+1,k)-s(i,j,k))*dyi
          gym = (1._rp-max(psi(i,j,k),psi(i,j-1,k)))*(nut(i,j,k)+nut(i,j-1,k))*(s(i,j,k)-s(i,j-1,k))*dyi
          gzp = (1._rp-max(psi(i,j,k),psi(i,j,k+1)))*(nut(i,j,k)+nut(i,j,k+1))*(s(i,j,k+1)-s(i,j,k))*dzci(k  )
          gzm = (1._rp-max(psi(i,j,k),psi(i,j,k-1)))*(nut(i,j,k)+nut(i,j,k-1))*(s(i,j,k)-s(i,j,k-1))*dzci(k-1)
          dsdt(i,j,k) = dsdt(i,j,k) + prti*(dxi*(gxp-gxm) + dyi*(gyp-gym) + dzfi(k)*(gzp-gzm))
        end do
      end do
    end do
  end subroutine sgs_scal
  !
  subroutine sgs_dtmax(n,nh_g,dli,dzfi,visc,alpha,is_impdiff,is_impdiff_1d,dtmax,nut_max)
    !
    ! maximum time step allowed by the explicit integration of the SGS diffusion,
    ! and of the part of the molecular diffusion that is not integrated implicitly;
    ! `alpha` is the largest diffusivity of the transported scalars (zero if none)
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh_g
    real(rp), intent(in ), dimension(3) :: dli
    real(rp), intent(in ), dimension(1-nh_g:) :: dzfi
    real(rp), intent(in )               :: visc,alpha
    logical , intent(in )               :: is_impdiff,is_impdiff_1d
    real(rp), intent(out)               :: dtmax,nut_max
    real(rp) :: dti,dxi2,dyi2,visc_xy,visc_z,fac
    integer  :: i,j,k
    !
    dxi2 = dli(1)**2
    dyi2 = dli(2)**2
    visc_xy = max(visc,alpha)
    visc_z  = max(visc,alpha)
    fac     = 1.
    if(alpha > 0.) fac = max(1._rp,1._rp/sgs_prt)
    if(is_impdiff) visc_z = 0.
    if(is_impdiff .and. .not.is_impdiff_1d) visc_xy = 0.
    dti     = 0.
    nut_max = 0.
    !$acc data copy(dti,nut_max) async(1)
    !$acc parallel loop collapse(3) default(present) reduction(max:dti,nut_max) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  REDUCTION(max:dti,nut_max)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          dti     = max(dti,(visc_xy+fac*nut(i,j,k))*(dxi2+dyi2)+(visc_z+fac*nut(i,j,k))*dzfi(k)**2)
          nut_max = max(nut_max,nut(i,j,k))
        end do
      end do
    end do
    !$acc end data
    !$acc wait(1)
    call MPI_ALLREDUCE(MPI_IN_PLACE,dti    ,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,nut_max,1,MPI_REAL_RP,MPI_MAX,MPI_COMM_WORLD,ierr)
    dtmax = 1.65_rp/(4._rp*dti)
  end subroutine sgs_dtmax
  !
  subroutine abortit
    implicit none
    if(myid == 0) print*, 'Aborting...'
    call MPI_FINALIZE(ierr)
    error stop
  end subroutine abortit
end module mod_sgs
