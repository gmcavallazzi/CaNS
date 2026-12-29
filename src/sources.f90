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
  ! each source releases a scalar at a constant rate, uniformly distributed
  ! over the fluid grid cells whose centers fall inside a box; `src_rate` is
  ! the total rate of release (amount of scalar per unit time), so the
  ! source strength does not depend on how the box is resolved by the grid
  !
  use mpi
  use mod_common_mpi, only: myid,ierr
  use mod_obstacles , only: psi
  use mod_types
  implicit none
  private
  public nsources,read_sources_input,init_sources,add_sources
  !
  integer, parameter :: nsources_max = 64
  integer , protected :: nsources = 0
  integer , protected, dimension(  nsources_max) :: src_iscal = 1  ! scalar that each source releases
  real(rp), protected, dimension(6,nsources_max) :: src_boxes = 0. ! x0,x1,y0,y1,z0,z1 of each source
  real(rp), protected, dimension(  nsources_max) :: src_rate  = 0. ! total rate of release of each source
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
    namelist /scalar_sources/ nsources,src_iscal,src_boxes,src_rate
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
  subroutine init_sources(nscal,lo,hi,dl,zc_g,dzf_g,nh_g)
    !
    ! finds the grid cells of each source, and its rate of release per unit volume
    !
    implicit none
    integer , intent(in)               :: nscal,nh_g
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
      if(myid == 0) print*, '*** Scalar source #',is,': scalar ',src_iscal(is),', fluid volume = ',vol,' ***'
    end do
  end subroutine init_sources
  !
  subroutine add_sources(iscal,fac,nh_s,s)
    !
    ! adds the sources of scalar `iscal`, integrated over a time interval `fac`
    !
    implicit none
    integer , intent(in   ) :: iscal,nh_s
    real(rp), intent(in   ) :: fac
    real(rp), intent(inout), dimension(1-nh_s:,1-nh_s:,1-nh_s:) :: s
    real(rp) :: q
    integer  :: is,i,j,k,i0,i1,j0,j1,k0,k1
    !
    do is=1,nsources
      if(src_iscal(is) /= iscal) cycle
      i0 = idx(1,1,is); i1 = idx(2,1,is)
      j0 = idx(1,2,is); j1 = idx(2,2,is)
      k0 = idx(1,3,is); k1 = idx(2,3,is)
      if(i1 < i0 .or. j1 < j0 .or. k1 < k0) cycle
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
    end do
  end subroutine add_sources
  !
  subroutine abortit
    if(myid == 0) print*, 'Aborting...'
    call MPI_FINALIZE(ierr)
    error stop
  end subroutine abortit
end module mod_sources
