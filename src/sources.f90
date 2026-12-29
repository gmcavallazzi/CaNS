! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_sources
  !
  ! localized sources of the transported scalars
  !
  ! a source acts on the fluid grid cells whose centers fall inside a box, in
  ! one of three ways, selected by `src_type`:
  !
  !  'rate' : the scalar is released at a constant rate, uniformly distributed
  !           over those cells; `src_rate` is the total rate of release (amount
  !           of scalar per unit time), so the source strength does not depend
  !           on how the box is resolved by the grid
  !  'relax': the scalar is relaxed towards `src_value` with the time scale
  !           `src_tau` (held at that value if `src_tau = 0`); a box spanning
  !           a cross-section of a periodic domain, with `src_value = 0`,
  !           removes a plume before it re-enters the domain
  !  'wall' : the scalar is held at `src_value` on the part of the lower wall
  !           (z = 0) under the box, overriding the boundary condition there
  !
  use mpi
  use mod_common_mpi, only: myid,ierr
  use mod_obstacles , only: psi
  use mod_types
  implicit none
  private
  public nsources,read_sources_input,init_sources,add_sources,wall_sources
  !
  integer, parameter :: nsources_max = 64
  integer , protected :: nsources = 0
  integer , protected, dimension(  nsources_max) :: src_iscal = 1  ! scalar that each source releases
  real(rp), protected, dimension(6,nsources_max) :: src_boxes = 0. ! x0,x1,y0,y1,z0,z1 of each source
  real(rp), protected, dimension(  nsources_max) :: src_rate  = 0. ! total rate of release of each source
  character(len=5), protected, dimension(nsources_max) :: src_type = 'rate' ! 'rate', 'relax' or 'wall'
  real(rp), protected, dimension(  nsources_max) :: src_value = 0. ! value the scalar is relaxed to, or held at
  real(rp), protected, dimension(  nsources_max) :: src_tau   = 0. ! relaxation time scale
  !
  integer , dimension(2,3,nsources_max) :: idx  ! local index range of each source
  real(rp), dimension(    nsources_max) :: qsrc ! rate of release per unit volume
  contains
  subroutine read_sources_input()
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
    character(len=255)  :: input_file
    character(len=1024) :: c_iomsg
    integer :: iunit,ierr_io
    namelist /scalar_sources/ nsources,src_iscal,src_boxes,src_rate,src_type,src_value,src_tau
    !
    input_file = 'input.nml'
    if(command_argument_count() == 1) call get_command_argument(1,input_file)
    open(newunit=iunit,file=trim(input_file),status='old',action='read',iostat=ierr_io,iomsg=c_iomsg)
    if(ierr_io == 0) then
      read(iunit,nml=scalar_sources,iostat=ierr_io,iomsg=c_iomsg)
      close(iunit)
    end if
    if((ierr_io /= 0 .and. ierr_io /= iostat_end) .or. nsources < 0 .or. nsources > nsources_max) then
      if(myid == 0) print*, 'ERROR: reading `scalar_sources` namelist: ', trim(c_iomsg)
      call abortit
    end if
  end subroutine read_sources_input
  !
  subroutine init_sources(nscal,lo,hi,dl,zc_g,dzf_g,nh_g,is_wall_allowed)
    !
    ! finds the grid cells of each source, and its rate of release per unit volume
    !
    implicit none
    integer , intent(in)               :: nscal,nh_g
    logical , intent(in)               :: is_wall_allowed
    integer , intent(in), dimension(3) :: lo,hi
    real(rp), intent(in), dimension(3) :: dl
    real(rp), intent(in), dimension(1-nh_g:) :: zc_g,dzf_g
    real(rp) :: vol,xc
    integer  :: is,idir,i,j,k,ii
    !
    do is=1,nsources
      if(src_iscal(is) < 1 .or. src_iscal(is) > nscal) then
        if(myid == 0) print*, 'ERROR: `src_iscal` must be between 1 and `nscal`.'; call abortit
      end if
      select case(src_type(is))
      case('rate')
      case('relax')
        if(src_tau(is) < 0.) then
          if(myid == 0) print*, 'ERROR: `src_tau` cannot be negative.'; call abortit
        end if
      case('wall')
        if(.not.is_wall_allowed) then
          if(myid == 0) print*, 'ERROR: a scalar source of type `wall` requires a lower wall along z and explicit diffusion.'
          call abortit
        end if
      case default
        if(myid == 0) print*, 'ERROR: `src_type` must be `rate`, `relax` or `wall`.'; call abortit
      end select
      !
      ! range of cells with centers inside the box, clipped to this task
      !
      do idir=1,2
        idx(1,idir,is) = hi(idir)-lo(idir)+2
        idx(2,idir,is) = 0
        do ii=lo(idir),hi(idir)
          xc = (ii-0.5_rp)*dl(idir)
          if(xc > src_boxes(2*idir-1,is) .and. xc < src_boxes(2*idir,is)) then
            idx(1,idir,is) = min(idx(1,idir,is),ii-lo(idir)+1)
            idx(2,idir,is) = max(idx(2,idir,is),ii-lo(idir)+1)
          end if
        end do
      end do
      idx(1,3,is) = hi(3)-lo(3)+2
      idx(2,3,is) = 0
      do ii=lo(3),hi(3)
        if(zc_g(ii) > src_boxes(5,is) .and. zc_g(ii) < src_boxes(6,is)) then
          idx(1,3,is) = min(idx(1,3,is),ii-lo(3)+1)
          idx(2,3,is) = max(idx(2,3,is),ii-lo(3)+1)
        end if
      end do
      if(src_type(is) == 'wall') then
        !
        ! only the first cell layer, in the tasks that touch the lower wall
        !
        idx(:,3,is) = merge([1,1],[1,0],lo(3) == 1)
      end if
      vol = 0.
      do k=idx(1,3,is),idx(2,3,is)
        do j=idx(1,2,is),idx(2,2,is)
          do i=idx(1,1,is),idx(2,1,is)
            vol = vol + (1._rp-psi(i,j,k))*dl(1)*dl(2)*dzf_g(k+lo(3)-1)
          end do
        end do
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,vol,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
      if(vol <= 0.) then
        if(myid == 0) print*, 'ERROR: scalar source #',is,' contains no fluid grid cell center.'; call abortit
      end if
      qsrc(is) = src_rate(is)/vol
      if(myid == 0) print*, '*** Scalar source #',is,' (',trim(src_type(is)),'): scalar ',src_iscal(is), &
                            ', fluid volume = ',vol,' ***'
    end do
  end subroutine init_sources
  !
  subroutine add_sources(iscal,fac,nh_s,s)
    !
    ! adds the sources of scalar `iscal`, integrated over a time interval `fac`,
    ! and relaxes the scalar to the prescribed value where requested
    !
    implicit none
    integer , intent(in   ) :: iscal,nh_s
    real(rp), intent(in   ) :: fac
    real(rp), intent(inout), dimension(1-nh_s:,1-nh_s:,1-nh_s:) :: s
    real(rp) :: q,val
    integer  :: is,i,j,k,i0,i1,j0,j1,k0,k1
    !
    do is=1,nsources
      if(src_iscal(is) /= iscal .or. src_type(is) == 'wall') cycle
      i0 = idx(1,1,is); i1 = idx(2,1,is)
      j0 = idx(1,2,is); j1 = idx(2,2,is)
      k0 = idx(1,3,is); k1 = idx(2,3,is)
      if(i1 < i0 .or. j1 < j0 .or. k1 < k0) cycle
      if(src_type(is) == 'rate') then
        q = fac*qsrc(is)
        !$acc parallel loop collapse(3) default(present) async(1)
        !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)
        do k=k0,k1
          do j=j0,j1
            do i=i0,i1
              s(i,j,k) = s(i,j,k) + q*(1._rp-psi(i,j,k))
            end do
          end do
        end do
      else
        !
        ! exact decay towards the prescribed value over the time interval
        !
        q = 1.
        if(src_tau(is) > 0.) q = 1._rp-exp(-fac/src_tau(is))
        val = src_value(is)
        !$acc parallel loop collapse(3) default(present) async(1)
        !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)
        do k=k0,k1
          do j=j0,j1
            do i=i0,i1
              s(i,j,k) = s(i,j,k) + q*(val-s(i,j,k))*(1._rp-psi(i,j,k))
            end do
          end do
        end do
      end if
    end do
  end subroutine add_sources
  !
  subroutine wall_sources(iscal,nh_s,s)
    !
    ! holds scalar `iscal` at the prescribed value on the parts of the lower
    ! wall covered by a source, by setting the ghost cells below them;
    ! to be called after the boundary conditions have been imposed
    !
    implicit none
    integer , intent(in   ) :: iscal,nh_s
    real(rp), intent(inout), dimension(1-nh_s:,1-nh_s:,1-nh_s:) :: s
    real(rp) :: val
    integer  :: is,i,j,i0,i1,j0,j1
    !
    do is=1,nsources
      if(src_iscal(is) /= iscal .or. src_type(is) /= 'wall') cycle
      i0 = idx(1,1,is); i1 = idx(2,1,is)
      j0 = idx(1,2,is); j1 = idx(2,2,is)
      if(i1 < i0 .or. j1 < j0 .or. idx(2,3,is) < idx(1,3,is)) cycle
      val = src_value(is)
      !$acc parallel loop collapse(2) default(present) async(1)
      !$OMP PARALLEL DO   COLLAPSE(2) DEFAULT(shared)
      do j=j0,j1
        do i=i0,i1
          s(i,j,0) = 2.*val-s(i,j,1)
        end do
      end do
    end do
  end subroutine wall_sources
  !
  subroutine abortit
    if(myid == 0) print*, 'Aborting...'
    call MPI_FINALIZE(ierr)
    error stop
  end subroutine abortit
end module mod_sources
