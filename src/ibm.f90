! -
!
! SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
! SPDX-License-Identifier: MIT
!
! -
module mod_ibm
  !
  ! immersed-boundary method for rigid bodies of arbitrary shape, described by
  ! a set of Lagrangian markers on their surface
  !
  ! direct forcing with a reproducing-kernel (RKPM) transfer between the grid
  ! and the markers, following Pinelli et al., J. Comput. Phys. 229, 9073-9091
  ! (2010): the kernel of Roma et al. (1999), with a support of four nodes per
  ! direction, is corrected so that the interpolation is exact for linear
  ! fields on the non-uniform staggered grid, also where the support is cut by
  ! a wall. spreading is the transpose of the interpolation divided by the
  ! volume of the node, so a marker coefficient y adds exactly y of momentum.
  !
  ! the forcing is converged: for each velocity component, the marker
  ! coefficients y are such that the velocity interpolated at the markers
  ! vanishes after the forcing,
  !
  !   interp(u + spread(y)) = 0,  i.e.,  S y = -interp(u),  S = interp o spread
  !
  ! S is symmetric positive definite and sparse, and is assembled once. the
  ! system is solved with Jacobi-preconditioned conjugate gradients, starting
  ! from the solution of the previous call, to a relative tolerance `ibm_rtol`.
  !
  ! the forcing is applied to the prediction velocity, before the projection.
  ! as for the grid-aligned obstacles, the projection leaves a small residual
  ! velocity at the markers, which `ibm_niter` (force, project) sweeps reduce.
  !
  ! parallelization: a marker belongs to the task that holds the grid cell it
  ! is in. each task stores the transfer weights at its own grid nodes for all
  ! the markers that reach them, so no halo cells are involved. marker vectors
  ! are global and are synchronized among tasks with a reduction.
  !
  use mpi
  use mod_common_mpi, only: myid,ierr
  use mod_types
  implicit none
  private
  public is_ibm,ibm_niter,read_ibm_input,init_ibm,ibm_force,ibm_slip,ibm_force_total,ibm_iters
  !
  integer, parameter :: nc = 4, ns = nc**3 ! nodes of the support per direction, and in total
  !
  logical           , protected :: is_ibm    = .false.
  character(len=256), protected :: ibm_file  = 'markers.dat' ! marker coordinates: one `x y z` per line
  real(rp)          , protected :: ibm_rtol  = 1.e-3         ! tolerance of the forcing, relative to the slip before it
  integer           , protected :: ibm_maxit = 200           ! maximum number of iterations of the forcing
  integer           , protected :: ibm_niter = 1             ! number of (force, project) sweeps
  integer           , protected :: ibm_order = 1             ! degree of the polynomials that the transfer reproduces (1 or 2)
  real(rp)          , protected :: ibm_dilation = -1.        ! width of the kernel in grid spacings (default: 1; 1.1 if order 2)
  !
  type ibm_comp
    !
    ! interpolation: for each marker that reaches the nodes of this task, the local nodes and weights
    !
    integer :: ne
    integer , allocatable, dimension(:) :: me,iptr,ii,ij,ik
    real(rp), allocatable, dimension(:) :: wi
    !
    ! spreading: for each node of this task that is reached, the markers and weights
    !
    integer :: nn
    integer , allocatable, dimension(:) :: ni,nj,nk,sptr,sm
    real(rp), allocatable, dimension(:) :: ws
    !
    ! marker coupling S for the markers of this task, and the inverse of its diagonal
    !
    integer , allocatable, dimension(:) :: aptr,acol
    real(rp), allocatable, dimension(:) :: aval,dinv
    !
    real(rp), allocatable, dimension(:) :: y ! marker coefficients (all markers)
    real(rp), allocatable, dimension(:) :: f ! marker coefficients per unit time of the last substep
  end type ibm_comp
  type(ibm_comp), target, dimension(3) :: c
  !
  integer :: nm ! number of markers
  integer :: no ! number of markers of this task
  integer , allocatable, dimension(:) :: own      ! markers of this task
  real(rp), allocatable, dimension(:) :: b,r,z,p,s_p,buf
  real(rp), dimension(3) :: impulse = 0.          ! momentum added by the forcing since the last call to `ibm_force_total`
  integer , dimension(3) :: ibm_iters = 0         ! iterations of the last forcing
  integer :: nranks
  contains
  subroutine read_ibm_input()
    use, intrinsic :: iso_fortran_env, only: iostat_end
    implicit none
    character(len=255)  :: input_file
    character(len=1024) :: c_iomsg
    integer :: iunit,ierr_io
    namelist /ibm/ is_ibm,ibm_file,ibm_rtol,ibm_maxit,ibm_niter,ibm_order,ibm_dilation
    !
    input_file = 'input.nml'
    if(command_argument_count() == 1) call get_command_argument(1,input_file)
    open(newunit=iunit,file=trim(input_file),status='old',action='read',iostat=ierr_io,iomsg=c_iomsg)
    if(ierr_io == 0) then
      read(iunit,nml=ibm,iostat=ierr_io,iomsg=c_iomsg)
      close(iunit)
    end if
    if((ierr_io /= 0 .and. ierr_io /= iostat_end) .or. ibm_niter < 1 .or. ibm_maxit < 1 .or. ibm_rtol <= 0.) then
      if(myid == 0) print*, 'ERROR: reading `ibm` namelist: ', trim(c_iomsg)
      call abortit
    end if
    if(.not.is_ibm) ibm_niter = 1
    if(ibm_dilation < 0.) ibm_dilation = merge(1.1_rp,1._rp,ibm_order == 2)
    if(all(ibm_order /= [1,2]) .or. ibm_dilation < 1. .or. ibm_dilation > 4._rp/3._rp) then
      if(myid == 0) print*, 'ERROR: `ibm_order` must be 1 or 2, and `ibm_dilation` between 1 and 4/3.'
      call abortit
    end if
  end subroutine read_ibm_input
  !
  subroutine init_ibm(ng,lo,hi,l,dl,zc_g,zf_g,dzc_g,dzf_g,nh_g,is_periodic,is_incompatible)
    !
    ! reads the markers and assembles the transfer operators
    !
    implicit none
    integer , intent(in), dimension(3) :: ng,lo,hi
    real(rp), intent(in), dimension(3) :: l,dl
    integer , intent(in)               :: nh_g
    real(rp), intent(in), dimension(1-nh_g:) :: zc_g,zf_g,dzc_g,dzf_g
    logical , intent(in), dimension(3) :: is_periodic
    logical , intent(in)               :: is_incompatible ! e.g., implicit diffusion
    real(rp), allocatable, dimension(:,:) :: xm
    integer , allocatable, dimension(:,:) :: cell
    integer , allocatable, dimension(:)   :: ia,aidx
    integer  :: m,na,ic,idir,iunit,ierr_io
    real(rp) :: x,y,zz,tw
    logical  :: is_near
    !
    call MPI_COMM_SIZE(MPI_COMM_WORLD,nranks,ierr)
    if(is_incompatible) then
      if(myid == 0) print*, 'ERROR: the immersed-boundary method requires explicit diffusion (`is_impdiff = F`).'
      call abortit
    end if
    if(is_periodic(3)) then
      if(myid == 0) print*, 'ERROR: the immersed-boundary method does not support a periodic `z` direction.'
      call abortit
    end if
    tw = MPI_WTIME()
    !
    ! read the markers
    !
    nm = 0
    if(myid == 0) then
      open(newunit=iunit,file=trim(ibm_file),status='old',action='read',iostat=ierr_io)
      if(ierr_io /= 0) then
        print*, 'ERROR: cannot open the marker file `'//trim(ibm_file)//'`.'; call abortit
      end if
      do
        read(iunit,*,iostat=ierr_io) x,y,zz
        if(ierr_io /= 0) exit
        nm = nm + 1
      end do
      rewind(iunit)
    end if
    call MPI_BCAST(nm,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    if(nm == 0) then
      if(myid == 0) print*, 'ERROR: no markers found in `'//trim(ibm_file)//'`.'; call abortit
    end if
    allocate(xm(3,nm),cell(3,nm))
    if(myid == 0) then
      do m=1,nm
        read(iunit,*) xm(:,m)
      end do
      close(iunit)
    end if
    call MPI_BCAST(xm,3*nm,MPI_REAL_RP,0,MPI_COMM_WORLD,ierr)
    !
    ! grid cell of each marker, the markers of this task, and the ones close enough
    ! to reach its nodes or to share nodes with its markers
    !
    allocate(ia(nm),aidx(nm),own(nm))
    na = 0
    no = 0
    aidx(:) = 0
    do m=1,nm
      do idir=1,2
        if(is_periodic(idir)) xm(idir,m) = modulo(xm(idir,m),l(idir))
        cell(idir,m) = floor(xm(idir,m)/dl(idir)) + 1
      end do
      cell(3,m) = 1
      do while(cell(3,m) < ng(3) .and. zf_g(cell(3,m)) <= xm(3,m))
        cell(3,m) = cell(3,m) + 1
      end do
      if(any(cell(:,m) < 1) .or. any(cell(:,m) > ng(:)) .or. xm(3,m) <= 0. .or. xm(3,m) >= l(3)) then
        if(myid == 0) print*, 'ERROR: marker #',m,' is outside of the domain.'; call abortit
      end if
      if(all(cell(:,m) >= lo(:)) .and. all(cell(:,m) <= hi(:))) then
        no = no + 1
        own(no) = m
      end if
      is_near = .true.
      do idir=1,3
        is_near = is_near .and. is_in_range(cell(idir,m),lo(idir)-2*nc,hi(idir)+2*nc,ng(idir),is_periodic(idir))
      end do
      if(is_near) then
        na = na + 1
        ia(na)  = m
        aidx(m) = na
      end if
    end do
    m = no
    call MPI_ALLREDUCE(MPI_IN_PLACE,m,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(m /= nm) then
      if(myid == 0) print*, 'ERROR: inconsistent distribution of the markers among tasks.'; call abortit
    end if
    !
    do ic=1,3
      call assemble(ic,ng,lo,hi,dl,zc_g,zf_g,dzc_g,dzf_g,nh_g,is_periodic,na,ia(1:na),aidx,xm,c(ic))
      allocate(c(ic)%y(nm),c(ic)%f(nm))
      c(ic)%y(:) = 0.
      c(ic)%f(:) = 0.
    end do
    allocate(b(nm),r(nm),z(nm),p(nm),s_p(nm),buf(nm))
    b(:) = 0.; r(:) = 0.; z(:) = 0.; p(:) = 0.; s_p(:) = 0.; buf(:) = 0.
    !$acc enter data copyin(own,b,r,z,p,s_p)
    !$acc enter data copyin(c)
    do ic=1,3
      !$acc enter data copyin(c(ic)%me,c(ic)%iptr,c(ic)%ii,c(ic)%ij,c(ic)%ik,c(ic)%wi)
      !$acc enter data copyin(c(ic)%ni,c(ic)%nj,c(ic)%nk,c(ic)%sptr,c(ic)%sm,c(ic)%ws)
      !$acc enter data copyin(c(ic)%aptr,c(ic)%acol,c(ic)%aval,c(ic)%dinv,c(ic)%y,c(ic)%f)
    end do
    if(myid == 0) then
      print*, '*** Immersed boundary ***'
      print*, 'Number of markers = ',nm,', assembled in ',MPI_WTIME()-tw,' s'
      print*, 'Number of (force, project) sweeps = ',ibm_niter
    end if
  contains
    pure logical function is_in_range(ii,i0,i1,n,is_per)
      integer, intent(in) :: ii,i0,i1,n
      logical, intent(in) :: is_per
      is_in_range = ii >= i0 .and. ii <= i1
      if(is_per) is_in_range = is_in_range .or. (ii+n >= i0 .and. ii+n <= i1) .or. (ii-n >= i0 .and. ii-n <= i1) &
                                           .or. i1-i0+1 >= n
    end function is_in_range
  end subroutine init_ibm
  !
  subroutine assemble(ic,ng,lo,hi,dl,zc_g,zf_g,dzc_g,dzf_g,nh_g,is_periodic,na,ia,aidx,xm,cc)
    !
    ! transfer operators of velocity component `ic`
    !
    implicit none
    integer , intent(in), dimension(3) :: ng,lo,hi
    integer , intent(in)               :: ic,nh_g,na
    real(rp), intent(in), dimension(3) :: dl
    real(rp), intent(in), dimension(1-nh_g:) :: zc_g,zf_g,dzc_g,dzf_g
    logical , intent(in), dimension(3) :: is_periodic
    integer , intent(in), dimension(:) :: ia,aidx
    real(rp), intent(in), dimension(:,:) :: xm
    type(ibm_comp), intent(inout) :: cc
    integer(i8), allocatable, dimension(:) :: id
    real(rp)   , allocatable, dimension(:) :: w,vol,acc,aval
    integer    , allocatable, dimension(:) :: perm,first,touched,acol
    integer(i8) :: idn
    integer  :: a,e,f,g,q,i,j,k,m,ntouched,nnz,nnz_max,nloc,i0,i1,kk
    integer , dimension(nc,3) :: idx
    real(rp), dimension(ns)   :: w_s,v_s
    logical  :: is_ok,is_local
    real(rp) :: err,err_max
    !
    ! weights of all the markers near this task, over their whole support (global nodes)
    !
    allocate(id(ns*na),w(ns*na),vol(ns*na),perm(ns*na))
    err_max = 0.
    do a=1,na
      call cmpt_weights(ic,ng,dl,zc_g,zf_g,dzc_g,dzf_g,nh_g,is_periodic,xm(:,ia(a)),idx,w_s,v_s,is_ok,err)
      if(.not.is_ok) then
        print*, 'ERROR: the support of marker #',ia(a),' has too few grid nodes (marker too close to a boundary?).'
        call abortit
      end if
      err_max = max(err_max,err)
      do k=1,nc
        do j=1,nc
          do i=1,nc
            q = i + nc*((j-1) + nc*(k-1))
            e = (a-1)*ns + q
            w(e)   = w_s(q)
            vol(e) = v_s(q)
            id(e)  = huge(1_i8) ! nodes that do not take part
            if(w_s(q) /= 0.) id(e) = int(idx(i,1)-1,i8) + int(ng(1),i8)*(int(idx(j,2)-1,i8) + int(ng(2),i8)*int(idx(k,3)-1,i8))
            perm(e) = e
          end do
        end do
      end do
    end do
    !
    ! the weights of each marker must sum to one and have no first moment
    !
    if(err_max > 1.e-8_rp) then
      print*, 'ERROR: the transfer weights of the immersed-boundary method do not reproduce linear fields: ',err_max
      call abortit
    end if
    if(na > 0) call sort_perm(id,perm,1,ns*na)
    !
    ! first entry of each node in the sorted list (`first(e)`: start of the run that the sorted entry e belongs to)
    !
    allocate(first(ns*na))
    do e=1,ns*na
      first(e) = e
      if(e > 1) then
        if(id(perm(e)) == id(perm(e-1))) first(e) = first(e-1)
      end if
    end do
    !
    ! marker coupling, S_IK = sum_n W_I(n)*W_K(n)/V_n, for the markers of this task
    !
    allocate(acc(na),touched(na),cc%aptr(no+1),cc%dinv(no))
    acc(:)  = 0.
    nnz_max = 64*max(no,1)
    allocate(acol(nnz_max),aval(nnz_max))
    nnz = 0
    cc%aptr(1) = 1
    do m=1,no
      a = aidx(own(m))
      ntouched = 0
      do q=1,ns
        e = (a-1)*ns + q
        if(id(e) == huge(1_i8)) cycle
        f = find_first(id,perm,ns*na,id(e))
        do while(f <= ns*na)
          g = perm(f)
          if(id(g) /= id(e)) exit
          kk = (g-1)/ns + 1 ! marker of this entry
          if(acc(kk) == 0.) then
            ntouched = ntouched + 1
            touched(ntouched) = kk
          end if
          acc(kk) = acc(kk) + w(e)*w(g)/vol(g)
          f = f + 1
        end do
      end do
      if(nnz + ntouched > nnz_max) then
        nnz_max = 2*nnz_max + ntouched
        call grow_i(acol,nnz,nnz_max)
        call grow_r(aval,nnz,nnz_max)
      end if
      cc%dinv(m) = 0.
      do q=1,ntouched
        kk  = touched(q)
        nnz = nnz + 1
        acol(nnz) = ia(kk)
        aval(nnz) = acc(kk)
        if(kk == a) cc%dinv(m) = 1./acc(kk)
        acc(kk) = 0.
      end do
      cc%aptr(m+1) = nnz + 1
    end do
    allocate(cc%acol(max(nnz,1)),cc%aval(max(nnz,1)))
    cc%acol(1:nnz) = acol(1:nnz)
    cc%aval(1:nnz) = aval(1:nnz)
    deallocate(acol,aval,acc,touched)
    !
    ! interpolation at the nodes of this task, by marker
    !
    allocate(cc%me(max(na,1)),cc%iptr(na+1))
    nloc  = 0
    cc%ne = 0
    do a=1,na
      i0 = nloc
      do q=1,ns
        e = (a-1)*ns + q
        if(id(e) == huge(1_i8)) cycle
        call decode(id(e),ng,i,j,k)
        if(i >= lo(1) .and. i <= hi(1) .and. j >= lo(2) .and. j <= hi(2) .and. k >= lo(3) .and. k <= hi(3)) nloc = nloc + 1
      end do
      if(nloc > i0) cc%ne = cc%ne + 1
    end do
    allocate(cc%ii(max(nloc,1)),cc%ij(max(nloc,1)),cc%ik(max(nloc,1)),cc%wi(max(nloc,1)))
    nloc  = 0
    cc%ne = 0
    cc%iptr(1) = 1
    do a=1,na
      i0 = nloc
      do q=1,ns
        e = (a-1)*ns + q
        if(id(e) == huge(1_i8)) cycle
        call decode(id(e),ng,i,j,k)
        if(i >= lo(1) .and. i <= hi(1) .and. j >= lo(2) .and. j <= hi(2) .and. k >= lo(3) .and. k <= hi(3)) then
          nloc = nloc + 1
          cc%ii(nloc) = i-lo(1)+1
          cc%ij(nloc) = j-lo(2)+1
          cc%ik(nloc) = k-lo(3)+1
          cc%wi(nloc) = w(e)
        end if
      end do
      if(nloc > i0) then
        cc%ne = cc%ne + 1
        cc%me(cc%ne) = ia(a)
        cc%iptr(cc%ne+1) = nloc + 1
      end if
    end do
    !
    ! spreading onto the nodes of this task, by node
    !
    allocate(cc%sm(max(nloc,1)),cc%ws(max(nloc,1)))
    cc%nn = 0
    do e=1,ns*na
      if(first(e) /= e) cycle
      idn = id(perm(e))
      if(idn == huge(1_i8)) exit
      call decode(idn,ng,i,j,k)
      if(i >= lo(1) .and. i <= hi(1) .and. j >= lo(2) .and. j <= hi(2) .and. k >= lo(3) .and. k <= hi(3)) cc%nn = cc%nn + 1
    end do
    allocate(cc%ni(max(cc%nn,1)),cc%nj(max(cc%nn,1)),cc%nk(max(cc%nn,1)),cc%sptr(cc%nn+1))
    cc%nn = 0
    nloc  = 0
    cc%sptr(1) = 1
    is_local = .false.
    do e=1,ns*na
      g   = perm(e)
      idn = id(g)
      if(idn == huge(1_i8)) exit
      if(first(e) == e) then
        call decode(idn,ng,i,j,k)
        is_local = i >= lo(1) .and. i <= hi(1) .and. j >= lo(2) .and. j <= hi(2) .and. k >= lo(3) .and. k <= hi(3)
        if(is_local) then
          cc%nn = cc%nn + 1
          cc%ni(cc%nn) = i-lo(1)+1
          cc%nj(cc%nn) = j-lo(2)+1
          cc%nk(cc%nn) = k-lo(3)+1
        end if
      end if
      if(is_local) then
        nloc = nloc + 1
        cc%sm(nloc) = ia((g-1)/ns + 1)
        cc%ws(nloc) = w(g)/vol(g)
        cc%sptr(cc%nn+1) = nloc + 1
      end if
    end do
    i1 = count(cc%dinv(1:no) <= 0.)
    if(i1 > 0) then
      print*, 'ERROR: singular marker coupling in the immersed-boundary method.'; call abortit
    end if
  contains
    subroutine decode(idn,ng,i,j,k)
      integer(i8), intent(in ) :: idn
      integer    , intent(in ), dimension(3) :: ng
      integer    , intent(out) :: i,j,k
      i = int(mod(idn,int(ng(1),i8))) + 1
      j = int(mod(idn/ng(1),int(ng(2),i8))) + 1
      k = int(idn/(int(ng(1),i8)*ng(2))) + 1
    end subroutine decode
    integer function find_first(id,perm,n,key) result(lo_)
      !
      ! first position of `key` in the sorted list (binary search)
      !
      integer(i8), intent(in), dimension(:) :: id
      integer    , intent(in), dimension(:) :: perm
      integer    , intent(in) :: n
      integer(i8), intent(in) :: key
      integer :: hi_,mid
      lo_ = 1
      hi_ = n
      do while(lo_ < hi_)
        mid = (lo_+hi_)/2
        if(id(perm(mid)) < key) then
          lo_ = mid + 1
        else
          hi_ = mid
        end if
      end do
    end function find_first
    subroutine grow_i(arr,n,nnew)
      integer, allocatable, intent(inout), dimension(:) :: arr
      integer, intent(in) :: n,nnew
      integer, allocatable, dimension(:) :: tmp
      allocate(tmp(nnew))
      tmp(1:n) = arr(1:n)
      call move_alloc(tmp,arr)
    end subroutine grow_i
    subroutine grow_r(arr,n,nnew)
      real(rp), allocatable, intent(inout), dimension(:) :: arr
      integer , intent(in) :: n,nnew
      real(rp), allocatable, dimension(:) :: tmp
      allocate(tmp(nnew))
      tmp(1:n) = arr(1:n)
      call move_alloc(tmp,arr)
    end subroutine grow_r
  end subroutine assemble
  !
  subroutine cmpt_weights(ic,ng,dl,zc_g,zf_g,dzc_g,dzf_g,nh_g,is_periodic,x,idx,w,vol,is_ok,err)
    !
    ! interpolation weights of a marker at `x` for velocity component `ic`: indices of the
    ! nodes of the support along each direction, weights and volumes of its nc**3 nodes
    !
    implicit none
    integer , intent(in ), dimension(3) :: ng
    integer , intent(in )               :: ic,nh_g
    real(rp), intent(in ), dimension(3) :: dl
    real(rp), intent(in ), dimension(1-nh_g:) :: zc_g,zf_g,dzc_g,dzf_g
    logical , intent(in ), dimension(3) :: is_periodic
    real(rp), intent(in ), dimension(3) :: x
    integer , intent(out), dimension(nc,3) :: idx
    real(rp), intent(out), dimension(ns)   :: w,vol
    logical , intent(out) :: is_ok
    real(rp), intent(out) :: err ! largest violation of the reproducing conditions
    real(rp), dimension(nc,3) :: phi,xi
    integer , parameter :: nb = 10 ! 1, x, y, z, xy, yz, zx, xx, yy, zz
    integer , parameter, dimension(2,nb) :: bdir = reshape([0,0, 1,0, 2,0, 3,0, 1,2, 2,3, 3,1, 1,1, 2,2, 3,3],[2,nb])
    real(rp), dimension(nb)    :: mom
    real(rp), dimension(nc)    :: zn,zvol
    real(rp), dimension(nb,nb) :: mm,mm0
    real(rp), dimension(nb)    :: pb,aa
    logical , dimension(nb)    :: is_act
    integer , dimension(3)     :: nnod
    integer  :: iord,ib
    real(rp) :: hz,mw
    integer  :: idir,q,raw,base,i,j,k,k0,kmax,n1,n2
    logical  :: is_face
    !
    ! uniform directions
    !
    do idir=1,2
      is_face = idir == ic
      if(is_face) then
        base = floor(x(idir)/dl(idir))
      else
        base = floor(x(idir)/dl(idir) + 0.5_rp)
      end if
      do q=1,nc
        raw = base + q - 2
        if(is_face) then
          xi(q,idir) = raw - x(idir)/dl(idir)
        else
          xi(q,idir) = raw - 0.5_rp - x(idir)/dl(idir)
        end if
        phi(q,idir) = roma(xi(q,idir)/ibm_dilation)
        if(is_periodic(idir)) then
          idx(q,idir) = modulo(raw-1,ng(idir)) + 1
        else
          kmax = ng(idir)
          if(is_face) kmax = ng(idir) - 1 ! the boundary faces do not take part
          if(raw < 1 .or. raw > kmax) phi(q,idir) = 0.
          idx(q,idir) = min(max(raw,1),kmax)
        end if
      end do
    end do
    !
    ! non-uniform direction: the kernel is scaled with the largest node spacing of the support
    !
    is_face = ic == 3
    kmax = ng(3)
    if(is_face) kmax = ng(3) - 1 ! the walls do not take part
    k0 = 0
    do k=1,ng(3)
      if(is_face) then
        if(zf_g(k) <= x(3)) k0 = k
      else
        if(zc_g(k) <= x(3)) k0 = k
      end if
    end do
    do q=1,nc
      raw = k0 + q - 2
      idx(q,3) = min(max(raw,1),kmax)
      if(is_face) then
        zn(q)   = zf_g(idx(q,3))
        zvol(q) = dzc_g(idx(q,3))
      else
        zn(q)   = zc_g(idx(q,3))
        zvol(q) = dzf_g(idx(q,3))
      end if
      phi(q,3) = 1.
      if(raw < 1 .or. raw > kmax) phi(q,3) = 0.
    end do
    hz = maxval(abs(zn(2:nc)-zn(1:nc-1)))
    do q=1,nc
      xi(q,3)  = (zn(q)-x(3))/hz
      phi(q,3) = phi(q,3)*roma(xi(q,3)/ibm_dilation)
    end do
    !
    ! correction of the kernel that reproduces polynomials up to degree `ibm_order`: W = (p.a)*phi*V,
    ! with M a = e_1 and M the moment matrix of the basis p (Liu et al., 1995; Pinelli et al., 2010)
    !
    mm0(:,:) = 0.
    do k=1,nc
      do j=1,nc
        do i=1,nc
          q = i + nc*((j-1) + nc*(k-1))
          vol(q) = dl(1)*dl(2)*zvol(k)
          mw = phi(i,1)*phi(j,2)*phi(k,3)*vol(q)
          if(mw == 0.) cycle
          pb(:) = basis(xi(i,1),xi(j,2),xi(k,3))
          do n2=1,nb
            do n1=1,nb
              mm0(n1,n2) = mm0(n1,n2) + mw*pb(n1)*pb(n2)
            end do
          end do
        end do
      end do
    end do
    !
    ! a direction with too few nodes left in the support (e.g., a marker close to a wall)
    ! cannot carry all the terms: one node carries no gradient, two nodes no curvature;
    ! if the system is still singular, the degree is lowered
    !
    do idir=1,3
      nnod(idir) = count(abs(phi(:,idir)) > 1.e-10_rp)
    end do
    err = huge(1._rp)
    do iord=ibm_order,1,-1
      is_act(:) = .true.
      do ib=2,nb
        if(ib > 4 .and. iord < 2) is_act(ib) = .false.
        do n1=1,2
          idir = bdir(n1,ib)
          if(idir == 0) cycle
          if(nnod(idir) < 2) is_act(ib) = .false.
        end do
        if(ib > 7) then
          if(nnod(bdir(1,ib)) < 3) is_act(ib) = .false.
        end if
      end do
      mm(:,:) = mm0(:,:)
      do ib=1,nb
        if(.not.is_act(ib)) then
          mm(ib,:) = 0.
          mm(:,ib) = 0.
          mm(ib,ib) = mm0(1,1)
        end if
      end do
      call solven(mm,aa,is_ok)
      if(is_ok) exit
    end do
    if(.not.is_ok) return
    mom(:) = 0.
    do k=1,nc
      do j=1,nc
        do i=1,nc
          q = i + nc*((j-1) + nc*(k-1))
          pb(:) = basis(xi(i,1),xi(j,2),xi(k,3))
          w(q)  = sum(aa(:)*pb(:))*phi(i,1)*phi(j,2)*phi(k,3)*vol(q)
          mom(:) = mom(:) + w(q)*pb(:)
        end do
      end do
    end do
    err = abs(mom(1)-1._rp)
    do ib=2,nb
      if(is_act(ib)) err = max(err,abs(mom(ib)))
    end do
  contains
    pure function basis(x,y,z) result(pb)
      real(rp), intent(in) :: x,y,z
      real(rp), dimension(nb) :: pb
      pb(:) = [1._rp,x,y,z,x*y,y*z,z*x,x*x,y*y,z*z]
    end function basis
    pure real(rp) function roma(q)
      !
      ! Roma, Peskin & Berger, J. Comput. Phys. 153, 509-534 (1999)
      !
      real(rp), intent(in) :: q
      real(rp) :: a
      a = abs(q)
      if(a <= 0.5_rp) then
        roma = (1._rp + sqrt(max(1._rp-3._rp*a**2,0._rp)))/3._rp
      else if(a <= 1.5_rp) then
        roma = (5._rp - 3._rp*a - sqrt(max(1._rp-3._rp*(1._rp-a)**2,0._rp)))/6._rp
      else
        roma = 0._rp
      end if
    end function roma
    subroutine solven(m,a,is_ok)
      !
      ! solves m a = (1,0,...,0) by Gaussian elimination with partial pivoting
      !
      real(rp), intent(inout), dimension(nb,nb) :: m
      real(rp), intent(out  ), dimension(nb)    :: a
      logical , intent(out  ) :: is_ok
      real(rp), dimension(nb) :: rhs,tmp
      real(rp) :: fac,t
      integer  :: i,j,ip
      rhs(:) = 0.
      rhs(1) = 1.
      is_ok  = maxval(abs(m)) > 0.
      if(.not.is_ok) return
      !
      ! (rows and columns are scaled with the diagonal, to tell a singular matrix from small entries)
      !
      do i=1,nb
        tmp(i) = sqrt(abs(m(i,i)))
        if(tmp(i) == 0.) then
          is_ok = .false.
          return
        end if
      end do
      do j=1,nb
        do i=1,nb
          m(i,j) = m(i,j)/(tmp(i)*tmp(j))
        end do
      end do
      rhs(1) = rhs(1)/tmp(1)
      a(:) = tmp(:) ! (kept to scale the solution back)
      do i=1,nb
        ip = i - 1 + maxloc(abs(m(i:nb,i)),1)
        if(abs(m(ip,i)) < 1.e-9_rp) then
          is_ok = .false.
          return
        end if
        if(ip /= i) then
          tmp(:) = m(i,:); m(i,:) = m(ip,:); m(ip,:) = tmp(:)
          t = rhs(i); rhs(i) = rhs(ip); rhs(ip) = t
        end if
        do j=i+1,nb
          fac = m(j,i)/m(i,i)
          m(j,:) = m(j,:) - fac*m(i,:)
          rhs(j) = rhs(j) - fac*rhs(i)
        end do
      end do
      tmp(:) = a(:)
      do i=nb,1,-1
        a(i) = (rhs(i) - sum(m(i,i+1:nb)*a(i+1:nb)))/m(i,i)
      end do
      a(:) = a(:)/tmp(:)
    end subroutine solven
  end subroutine cmpt_weights
  !
  recursive subroutine sort_perm(key,perm,ilo,ihi)
    !
    ! sorts `perm(ilo:ihi)` so that `key(perm(:))` is in ascending order (quicksort)
    !
    implicit none
    integer(i8), intent(in   ), dimension(:) :: key
    integer    , intent(inout), dimension(:) :: perm
    integer    , intent(in   ) :: ilo,ihi
    integer(i8) :: pivot
    integer :: i,j,t
    if(ilo >= ihi) return
    pivot = key(perm((ilo+ihi)/2))
    i = ilo
    j = ihi
    do
      do while(key(perm(i)) < pivot)
        i = i + 1
      end do
      do while(key(perm(j)) > pivot)
        j = j - 1
      end do
      if(i <= j) then
        t = perm(i); perm(i) = perm(j); perm(j) = t
        i = i + 1
        j = j - 1
      end if
      if(i > j) exit
    end do
    call sort_perm(key,perm,ilo,j)
    call sort_perm(key,perm,i,ihi)
  end subroutine sort_perm
  !
  subroutine interp(n,nh,ne,me,iptr,ii,ij,ik,wi,fld,val)
    !
    ! interpolates a field at the markers, and collects the result from all the tasks
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh,ne
    integer , intent(in ), dimension(:) :: me,iptr,ii,ij,ik
    real(rp), intent(in ), dimension(:) :: wi
    real(rp), intent(in ), dimension(1-nh:,1-nh:,1-nh:) :: fld
    real(rp), intent(out), dimension(:) :: val
    real(rp) :: s
    integer  :: m,e
    !
    !$acc parallel loop default(present) async(1)
    !$OMP PARALLEL DO   DEFAULT(shared)
    do m=1,nm
      val(m) = 0._rp
    end do
    !$acc parallel loop default(present) private(s) async(1)
    !$OMP PARALLEL DO   DEFAULT(shared)  PRIVATE(s)
    do m=1,ne
      s = 0._rp
      !$acc loop seq
      do e=iptr(m),iptr(m+1)-1
        s = s + wi(e)*fld(ii(e),ij(e),ik(e))
      end do
      val(me(m)) = s
    end do
    if(nranks > 1) then
      !$acc wait(1)
      !$acc update self(val)
      call MPI_ALLREDUCE(MPI_IN_PLACE,val,nm,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
      !$acc update device(val)
    end if
    if(.false.) print*, n ! (unused)
  end subroutine interp
  !
  subroutine sync(val)
    !
    ! gives all the tasks the values of a marker vector that each task holds for its own markers
    !
    implicit none
    real(rp), intent(inout), dimension(:) :: val
    integer :: m
    if(nranks == 1) return
    !$acc wait(1)
    !$acc update self(val)
    buf(:) = 0.
    do m=1,no
      buf(own(m)) = val(own(m))
    end do
    call MPI_ALLREDUCE(buf,val,nm,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    !$acc update device(val)
  end subroutine sync
  !
  subroutine solve(aptr,acol,aval,dinv,y,iters)
    !
    ! solves S y = b for the marker coefficients with preconditioned conjugate gradients
    !
    implicit none
    integer , intent(in   ), dimension(:) :: aptr,acol
    real(rp), intent(in   ), dimension(:) :: aval,dinv
    real(rp), intent(inout), dimension(:) :: y
    integer , intent(out  ) :: iters
    real(rp) :: s,bnorm,res,rz,rz_new,psp,alpha,beta
    integer  :: m,g,e
    !
    !$acc wait(1)
    bnorm = 0._rp
    res   = 0._rp
    rz    = 0._rp
    !$acc parallel loop default(present) private(g,s) reduction(+:bnorm,res,rz)
    !$OMP PARALLEL DO   DEFAULT(shared)  PRIVATE(g,s) REDUCTION(+:bnorm,res,rz)
    do m=1,no
      g = own(m)
      s = 0._rp
      !$acc loop seq
      do e=aptr(m),aptr(m+1)-1
        s = s + aval(e)*y(acol(e))
      end do
      r(g)  = b(g) - s
      z(g)  = dinv(m)*r(g)
      p(g)  = z(g)
      bnorm = bnorm + b(g)**2
      res   = res   + r(g)**2
      rz    = rz    + r(g)*z(g)
    end do
    call MPI_ALLREDUCE(MPI_IN_PLACE,bnorm,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,res  ,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE,rz   ,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
    call sync(p)
    iters = 0
    !
    ! (nothing to do if the slip is at round-off level, e.g., for a velocity component that vanishes)
    !
    do while(res > ibm_rtol**2*bnorm .and. bnorm > nm*1.e-30_rp .and. iters < ibm_maxit .and. rz > 0._rp)
      iters = iters + 1
      psp = 0._rp
      !$acc parallel loop default(present) private(g,s) reduction(+:psp)
      !$OMP PARALLEL DO   DEFAULT(shared)  PRIVATE(g,s) REDUCTION(+:psp)
      do m=1,no
        g = own(m)
        s = 0._rp
        !$acc loop seq
        do e=aptr(m),aptr(m+1)-1
          s = s + aval(e)*p(acol(e))
        end do
        s_p(g) = s
        psp   = psp + p(g)*s
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,psp,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
      alpha  = rz/psp
      res    = 0._rp
      rz_new = 0._rp
      !$acc parallel loop default(present) private(g) reduction(+:res,rz_new)
      !$OMP PARALLEL DO   DEFAULT(shared)  PRIVATE(g) REDUCTION(+:res,rz_new)
      do m=1,no
        g = own(m)
        y(g) = y(g) + alpha*p(g)
        r(g) = r(g) - alpha*s_p(g)
        z(g) = dinv(m)*r(g)
        res    = res    + r(g)**2
        rz_new = rz_new + r(g)*z(g)
      end do
      call MPI_ALLREDUCE(MPI_IN_PLACE,res   ,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
      call MPI_ALLREDUCE(MPI_IN_PLACE,rz_new,1,MPI_REAL_RP,MPI_SUM,MPI_COMM_WORLD,ierr)
      beta = rz_new/rz
      rz   = rz_new
      !$acc parallel loop default(present) private(g)
      !$OMP PARALLEL DO   DEFAULT(shared)  PRIVATE(g)
      do m=1,no
        g = own(m)
        p(g) = z(g) + beta*p(g)
      end do
      call sync(p)
    end do
    call sync(y)
  end subroutine solve
  !
  subroutine spread(nh,nn,ni,nj,nk,sptr,sm,ws,y,fld)
    !
    ! adds the spread of the marker coefficients to a field
    !
    implicit none
    integer , intent(in   )               :: nh,nn
    integer , intent(in   ), dimension(:) :: ni,nj,nk,sptr,sm
    real(rp), intent(in   ), dimension(:) :: ws,y
    real(rp), intent(inout), dimension(1-nh:,1-nh:,1-nh:) :: fld
    real(rp) :: s
    integer  :: m,e
    !$acc parallel loop default(present) private(s) async(1)
    !$OMP PARALLEL DO   DEFAULT(shared)  PRIVATE(s)
    do m=1,nn
      s = 0._rp
      !$acc loop seq
      do e=sptr(m),sptr(m+1)-1
        s = s + ws(e)*y(sm(e))
      end do
      fld(ni(m),nj(m),nk(m)) = fld(ni(m),nj(m),nk(m)) + s
    end do
  end subroutine spread
  !
  subroutine force_comp(ic,n,nh,dtrk,isweep,fld)
    implicit none
    integer , intent(in   ) :: ic,nh,isweep
    real(rp), intent(in   ) :: dtrk
    integer , intent(in   ), dimension(3) :: n
    real(rp), intent(inout), dimension(1-nh:,1-nh:,1-nh:) :: fld
    real(rp) :: s,fac
    integer  :: m,iters
    call interp(n,nh,c(ic)%ne,c(ic)%me,c(ic)%iptr,c(ic)%ii,c(ic)%ij,c(ic)%ik,c(ic)%wi,fld,b)
    !$acc parallel loop default(present) async(1)
    !$OMP PARALLEL DO   DEFAULT(shared)
    do m=1,nm
      b(m) = -b(m)
    end do
    !
    ! initial guess: the forcing of the previous substep, scaled with the length of this one;
    ! further sweeps of the same substep are small corrections, and start from zero
    !
    fac = merge(dtrk,0._rp,isweep == 1)
    !$acc parallel loop default(present) async(1)
    !$OMP PARALLEL DO   DEFAULT(shared)
    do m=1,nm
      c(ic)%y(m) = fac*c(ic)%f(m)
    end do
    call solve(c(ic)%aptr,c(ic)%acol,c(ic)%aval,c(ic)%dinv,c(ic)%y,iters)
    if(isweep == 1) then
      ibm_iters(ic) = iters
      fac = 1._rp/dtrk
      !$acc parallel loop default(present) async(1)
      !$OMP PARALLEL DO   DEFAULT(shared)
      do m=1,nm
        c(ic)%f(m) = fac*c(ic)%y(m)
      end do
    end if
    call spread(nh,c(ic)%nn,c(ic)%ni,c(ic)%nj,c(ic)%nk,c(ic)%sptr,c(ic)%sm,c(ic)%ws,c(ic)%y,fld)
    s = 0._rp
    !$acc data copy(s) async(1)
    !$acc parallel loop default(present) reduction(+:s) async(1)
    !$OMP PARALLEL DO   DEFAULT(shared)  REDUCTION(+:s)
    do m=1,nm
      s = s + c(ic)%y(m)
    end do
    !$acc end data
    !$acc wait(1)
    impulse(ic) = impulse(ic) + s ! the weights of a marker sum to one: y is the momentum that it adds
  end subroutine force_comp
  !
  subroutine ibm_force(n,nh,dtrk,isweep,u,v,w)
    !
    ! forces the velocity to vanish at the markers
    !
    implicit none
    integer , intent(in   ), dimension(3) :: n
    integer , intent(in   )               :: nh,isweep
    real(rp), intent(in   )               :: dtrk
    real(rp), intent(inout), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    call force_comp(1,n,nh,dtrk,isweep,u)
    call force_comp(2,n,nh,dtrk,isweep,v)
    call force_comp(3,n,nh,dtrk,isweep,w)
  end subroutine ibm_force
  !
  subroutine ibm_slip(n,nh,u,v,w,slip_max,slip_rms)
    !
    ! residual velocity at the markers
    !
    implicit none
    integer , intent(in ), dimension(3) :: n
    integer , intent(in )               :: nh
    real(rp), intent(in ), dimension(1-nh:,1-nh:,1-nh:) :: u,v,w
    real(rp), intent(out) :: slip_max,slip_rms
    real(rp) :: smax,ssum
    integer  :: ic,m
    slip_max = 0.
    slip_rms = 0.
    do ic=1,3
      select case(ic)
      case(1)
        call interp(n,nh,c(ic)%ne,c(ic)%me,c(ic)%iptr,c(ic)%ii,c(ic)%ij,c(ic)%ik,c(ic)%wi,u,b)
      case(2)
        call interp(n,nh,c(ic)%ne,c(ic)%me,c(ic)%iptr,c(ic)%ii,c(ic)%ij,c(ic)%ik,c(ic)%wi,v,b)
      case(3)
        call interp(n,nh,c(ic)%ne,c(ic)%me,c(ic)%iptr,c(ic)%ii,c(ic)%ij,c(ic)%ik,c(ic)%wi,w,b)
      end select
      smax = 0._rp
      ssum = 0._rp
      !$acc data copy(smax,ssum) async(1)
      !$acc parallel loop default(present) reduction(max:smax) reduction(+:ssum) async(1)
      !$OMP PARALLEL DO   DEFAULT(shared)  REDUCTION(max:smax) REDUCTION(+:ssum)
      do m=1,nm
        smax = max(smax,abs(b(m)))
        ssum = ssum + b(m)**2
      end do
      !$acc end data
      !$acc wait(1)
      slip_max = max(slip_max,smax)
      slip_rms = slip_rms + ssum
    end do
    slip_rms = sqrt(slip_rms/nm)
  end subroutine ibm_slip
  !
  subroutine ibm_force_total(dt,f_tot)
    !
    ! force that the fluid exerts on the immersed bodies, averaged over the time
    ! step: minus the momentum added by the forcing, per unit time
    !
    implicit none
    real(rp), intent(in ) :: dt
    real(rp), intent(out), dimension(3) :: f_tot
    f_tot(:)   = -impulse(:)/dt
    impulse(:) = 0.
  end subroutine ibm_force_total
  !
  subroutine abortit
    if(myid == 0) print*, 'Aborting...'
    call MPI_FINALIZE(ierr)
    error stop
  end subroutine abortit
end module mod_ibm
