! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_stats
  !
  ! run-time averages of the velocity, pressure, and velocity products, kept as
  ! three-dimensional fields at the cell centers; for each transported scalar,
  ! the averages of the scalar, its square, and its products with the velocity
  ! (`s_NNN`, `ss_NNN`, `us_NNN`, `vs_NNN`, `ws_NNN`) are kept too
  !
  ! in flows that are not homogeneous along the directions of a plane (e.g., the
  ! flow between obstacles), a plane average is not a Reynolds average. keeping
  ! the time average in three dimensions allows for splitting the momentum flux
  ! into its Reynolds and dispersive parts when post-processing,
  ! e.g., with <.> a plane average and an overbar a time average:
  !
  !   Reynolds   stress: <mean(u*w)> - <mean(u)*mean(w)>
  !   dispersive stress: <mean(u)*mean(w)> - <mean(u)>*<mean(w)>
  !
  ! the averages are written together with the checkpoint files, as
  ! `stats_<name>.<ext>`, and are loaded when restarting, if these files exist;
  ! the number of samples is stored in place of the time step number
  !
  use mpi
  use mod_common_mpi, only: myid,ierr
  use mod_types
  implicit none
  private
  public is_stats,read_stats_input,init_stats,stats_sample,stats_sample_scal,stats_save,is_stats_due
  !
  integer, parameter :: nstats_vel = 10, nstats_scal = 5
  integer :: nstats
  character(len=6), allocatable, dimension(:) :: c_stats
  !
  logical , protected :: is_stats = .false.
  integer , protected :: istats   = 10 ! sampling interval, in time steps
  real(rp), protected :: tstats   = 0. ! time at which the sampling starts
  !
  integer :: nsamples = 0
  real(rp), allocatable, target, dimension(:,:,:,:) :: stats ! (i,j,k,istat)
  contains
  subroutine read_stats_input()
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
    character(len=255)  :: input_file
    character(len=1024) :: c_iomsg
    integer :: iunit,ierr_io
    namelist /statistics/ is_stats,istats,tstats
    !
    input_file = 'input.nml'
    if(command_argument_count() == 1) call get_command_argument(1,input_file)
    open(newunit=iunit,file=trim(input_file),status='old',action='read',iostat=ierr_io,iomsg=c_iomsg)
    if(ierr_io == 0) then
      read(iunit,nml=statistics,iostat=ierr_io,iomsg=c_iomsg)
      close(iunit)
    end if
    if((ierr_io /= 0 .and. ierr_io /= iostat_end) .or. (is_stats .and. istats < 1)) then
      if(myid == 0) print*, 'ERROR: reading `statistics` namelist: ', trim(c_iomsg)
      if(myid == 0) print*, 'Aborting...'
      call MPI_FINALIZE(ierr)
      error stop
    end if
  end subroutine read_stats_input
  !
  pure logical function is_stats_due(istep,time)
    integer , intent(in) :: istep
    real(rp), intent(in) :: time
    is_stats_due = is_stats .and. time >= tstats .and. mod(istep,istats) == 0
  end function is_stats_due
  !
  subroutine init_stats(restart,datadir,io_ext,ng,nh_g,lo,hi,nscal)
    !
    ! allocates the averages, and loads them when restarting, if they were saved
    !
    use mod_load, only: load_one
    implicit none
    logical         , intent(in) :: restart
    character(len=*), intent(in) :: datadir,io_ext
    integer         , intent(in), dimension(3) :: ng,lo,hi
    integer         , intent(in) :: nh_g,nscal
    integer , dimension(3) :: n
    real(rp), pointer, contiguous, dimension(:,:,:) :: s
    real(rp) :: time_s
    logical  :: is_file
    integer  :: is,iscal
    character(len=3) :: scalnum
    !
    nstats = nstats_vel + nstats_scal*nscal
    allocate(c_stats(nstats))
    c_stats(1:nstats_vel) = [character(len=6) :: 'u','v','w','p','uu','vv','ww','uv','uw','vw']
    do iscal=1,nscal
      write(scalnum,'(i3.3)') iscal
      is = nstats_vel + nstats_scal*(iscal-1)
      c_stats(is+1:is+nstats_scal) = [character(len=6) :: 's_'//scalnum,'ss_'//scalnum,'us_'//scalnum, &
                                                          'vs_'//scalnum,'ws_'//scalnum]
    end do
    n(:) = hi(:)-lo(:)+1
    allocate(stats(n(1),n(2),n(3),nstats))
    stats(:,:,:,:) = 0.
    nsamples = 0
    if(restart) then
      is_file = .true.
      if(myid == 0) then
        do is=1,nstats
          inquire(file=trim(datadir)//'stats_'//trim(c_stats(is))//trim(io_ext),exist=is_file)
          if(.not.is_file) exit
        end do
      end if
      call MPI_BCAST(is_file,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      if(is_file) then
        do is=1,nstats
          s => stats(:,:,:,is)
          call load_one('r',trim(datadir)//'stats_'//trim(c_stats(is))//trim(io_ext),MPI_COMM_WORLD, &
                        ng,[0,0,0],nh_g,lo,hi,s,'stats_'//trim(c_stats(is)),time_s,nsamples)
        end do
        if(myid == 0) print*, '*** Statistics loaded, number of samples = ', nsamples, ' ***'
      else
        if(myid == 0) print*, '*** No statistics files found: the averages start from scratch ***'
      end if
    end if
    !$acc enter data copyin(stats)
  end subroutine init_stats
  !
  subroutine stats_sample(n,nh_v,nh_p,u,v,w,p)
    !
    ! adds a sample to the running averages
    !
    implicit none
    integer , intent(in), dimension(3) :: n
    integer , intent(in)               :: nh_v,nh_p
    real(rp), intent(in), dimension(1-nh_v:,1-nh_v:,1-nh_v:) :: u,v,w
    real(rp), intent(in), dimension(1-nh_p:,1-nh_p:,1-nh_p:) :: p
    real(rp) :: uc,vc,wc,fac
    integer  :: i,j,k
    !
    nsamples = nsamples + 1
    fac = 1._rp/nsamples
    !$acc parallel loop collapse(3) default(present) private(uc,vc,wc) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  PRIVATE(uc,vc,wc)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          uc = 0.5_rp*(u(i,j,k)+u(i-1,j,k))
          vc = 0.5_rp*(v(i,j,k)+v(i,j-1,k))
          wc = 0.5_rp*(w(i,j,k)+w(i,j,k-1))
          stats(i,j,k,1 ) = stats(i,j,k,1 ) + fac*(uc       -stats(i,j,k,1 ))
          stats(i,j,k,2 ) = stats(i,j,k,2 ) + fac*(vc       -stats(i,j,k,2 ))
          stats(i,j,k,3 ) = stats(i,j,k,3 ) + fac*(wc       -stats(i,j,k,3 ))
          stats(i,j,k,4 ) = stats(i,j,k,4 ) + fac*(p(i,j,k) -stats(i,j,k,4 ))
          stats(i,j,k,5 ) = stats(i,j,k,5 ) + fac*(uc*uc    -stats(i,j,k,5 ))
          stats(i,j,k,6 ) = stats(i,j,k,6 ) + fac*(vc*vc    -stats(i,j,k,6 ))
          stats(i,j,k,7 ) = stats(i,j,k,7 ) + fac*(wc*wc    -stats(i,j,k,7 ))
          stats(i,j,k,8 ) = stats(i,j,k,8 ) + fac*(uc*vc    -stats(i,j,k,8 ))
          stats(i,j,k,9 ) = stats(i,j,k,9 ) + fac*(uc*wc    -stats(i,j,k,9 ))
          stats(i,j,k,10) = stats(i,j,k,10) + fac*(vc*wc    -stats(i,j,k,10))
        end do
      end do
    end do
  end subroutine stats_sample
  !
  subroutine stats_sample_scal(iscal,n,nh_v,nh_s,u,v,w,s)
    !
    ! adds a sample to the running averages of scalar `iscal`;
    ! to be called after `stats_sample`, which counts the samples
    !
    implicit none
    integer , intent(in)               :: iscal
    integer , intent(in), dimension(3) :: n
    integer , intent(in)               :: nh_v,nh_s
    real(rp), intent(in), dimension(1-nh_v:,1-nh_v:,1-nh_v:) :: u,v,w
    real(rp), intent(in), dimension(1-nh_s:,1-nh_s:,1-nh_s:) :: s
    real(rp) :: uc,vc,wc,sc,fac
    integer  :: i,j,k,is
    !
    fac = 1._rp/nsamples
    is  = nstats_vel + nstats_scal*(iscal-1)
    !$acc parallel loop collapse(3) default(present) private(uc,vc,wc,sc) async(1)
    !$OMP PARALLEL DO   COLLAPSE(3) DEFAULT(shared)  PRIVATE(uc,vc,wc,sc)
    do k=1,n(3)
      do j=1,n(2)
        do i=1,n(1)
          uc = 0.5_rp*(u(i,j,k)+u(i-1,j,k))
          vc = 0.5_rp*(v(i,j,k)+v(i,j-1,k))
          wc = 0.5_rp*(w(i,j,k)+w(i,j,k-1))
          sc = s(i,j,k)
          stats(i,j,k,is+1) = stats(i,j,k,is+1) + fac*(sc    -stats(i,j,k,is+1))
          stats(i,j,k,is+2) = stats(i,j,k,is+2) + fac*(sc*sc -stats(i,j,k,is+2))
          stats(i,j,k,is+3) = stats(i,j,k,is+3) + fac*(uc*sc -stats(i,j,k,is+3))
          stats(i,j,k,is+4) = stats(i,j,k,is+4) + fac*(vc*sc -stats(i,j,k,is+4))
          stats(i,j,k,is+5) = stats(i,j,k,is+5) + fac*(wc*sc -stats(i,j,k,is+5))
        end do
      end do
    end do
  end subroutine stats_sample_scal
  !
  subroutine stats_save(datadir,io_ext,ng,nh_g,lo,hi,time,x_g,y_g,z_g)
    !
    ! writes the averages
    !
    use mod_load, only: load_one
    implicit none
    character(len=*), intent(in) :: datadir,io_ext
    integer         , intent(in), dimension(3) :: ng,lo,hi
    integer         , intent(in) :: nh_g
    real(rp)        , intent(in) :: time
    real(rp)        , intent(inout), dimension(1-nh_g:) :: x_g,y_g,z_g
    real(rp), pointer, contiguous, dimension(:,:,:) :: s
    real(rp) :: time_s
    integer  :: is,nsamples_s
    !
    if(nsamples == 0) return
    !$acc wait
    !$acc update self(stats)
    do is=1,nstats
      s => stats(:,:,:,is)
      time_s     = time
      nsamples_s = nsamples
      call load_one('w',trim(datadir)//'stats_'//trim(c_stats(is))//trim(io_ext),MPI_COMM_WORLD, &
                    ng,[0,0,0],nh_g,lo,hi,s,'stats_'//trim(c_stats(is)),time_s,nsamples_s,x_g,y_g,z_g)
    end do
    if(myid == 0) print*, '*** Statistics saved, number of samples = ', nsamples, ' ***'
  end subroutine stats_save
end module mod_stats
