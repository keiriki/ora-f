program test_ora
  use iso_fortran_env, only: int64, real64, error_unit
  use mpi
  use ora
  implicit none
  integer, parameter :: ndof=18, max_nz=2*ndof**2, max_global=4*ndof
  integer :: ierr, rank, nproc, rev, sub, method

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
  call require(nproc == 4,MPI_COMM_WORLD,'needs four ranks')
  if (rank == 0) call check_owner_mask_info(MPI_COMM_WORLD)

  do method = ora_dedup_hash, ora_dedup_sort
    if (rank == 0) print '(a)', 'dedup = '//trim(merge('hash','sort',method == ora_dedup_hash))
    call check_grid(MPI_COMM_WORLD,'world',.false.,.false.,method)
    call check_grid(MPI_COMM_WORLD,'empty halo segments',.true.,.false.,method)
    call check_grid(MPI_COMM_WORLD,'node-interleaved owned order',.false.,.true.,method)
    call check_grid(MPI_COMM_WORLD,'split shared nodes',.false.,.false.,method,split=.true.)
    call check_grid(MPI_COMM_WORLD,'split empty halo segments',.true.,.false.,method,split=.true.)
    call check_empty(MPI_COMM_WORLD,method)
    call check_sum_order(MPI_COMM_WORLD,method)

    call MPI_Comm_split(MPI_COMM_WORLD,0,-rank,rev,ierr)
    call check_grid(rev,'reversed ranks',.false.,.false.,method)
    call MPI_Comm_free(rev,ierr)

    call MPI_Comm_split(MPI_COMM_WORLD,mod(rank,2),rank,sub,ierr)
    call check_grid(sub,'paired subcommunicator',.false.,.false.,method)
    call check_grid(sub,'split odd shared nodes',.false.,.false.,method,split=.true.)
    call MPI_Comm_free(sub,ierr)
  end do
  if (rank == 0) print '(a)', 'PASS ora: exact assembled CRS, values, and local-to-global map'
  call MPI_Finalize(ierr)
contains
  subroutine check_grid(comm, label, isolated, node_order, dedup, split)
    integer, intent(in) :: comm, dedup
    logical, optional, intent(in) :: split
    character(*), intent(in) :: label
    logical, intent(in) :: isolated, node_order
    type(ora_plan) :: plan, explicit_plan
    integer :: me, np, peer, i, j, k, nz, nh, nb, step
    integer :: ids(ndof), remote(ndof), peers(3), hp(4), hl(3*ndof), rp(ndof+1), ci(max_nz)
    integer :: xy(2,ndof), remote_xy(2,ndof)
    real(real64) :: vals(max_nz)
    logical :: owned(ndof), split_owners
    integer, allocatable :: ordered(:)

    call MPI_Comm_rank(comm,me,ierr)
    call MPI_Comm_size(comm,np,ierr)
    call grid_ids(me,isolated,ids,xy)
    split_owners = .false.
    if (present(split)) split_owners = split
    nh = 0
    nb = 0
    hp(1) = 1
    do peer = np-1, 0, -1
      if (peer == me) cycle
      nb = nb + 1
      peers(nb) = peer
      call grid_ids(peer,isolated,remote,remote_xy)
      do i = 1, ndof
        if (.not. any(remote == ids(i))) cycle
        nh = nh + 1
        hl(nh) = i
      end do
      hp(nb+1) = nh+1
    end do

    do step = 1, 3
      nz = 0
      rp(1) = 1
      do i = 1, ndof
        do j = ndof, 1, -1
          if (any(abs(xy(:,i)-xy(:,j)) > 1)) cycle
          if (step == 3 .and. i /= j .and. mod(i+j,2) == 0) cycle
          nz = nz + 1
          ci(nz) = j
          vals(nz) = real(step*(me+1)+i-j,real64)
          if (i /= j) cycle
          ! Duplicate local entries and retain structural zeros in the reference.
          nz = nz + 1
          ci(nz) = j
          vals(nz) = -vals(nz-1)
        end do
        rp(i+1) = nz+1
      end do
      if (step < 3) then
        call ora_symbolic(plan,rp,ci(:nz),peers(:nb),hp(:nb+1),hl(:nh),comm,dedup=dedup)
      else if (split_owners) then
        call ora_owner_mask(peers(:nb),hp(:nb+1),hl(:nh),me,owned,rule=ora_owner_split,ncomponent=2)
        call ora_symbolic(plan,rp,ci(:nz),peers(:nb),hp(:nb+1),hl(:nh),comm, &
          owned=owned,force_rebuild=.true.,dedup=dedup)
      else
        owned = .true.
        do k = 1, nb
          if (peers(k) > me) owned(hl(hp(k):hp(k+1)-1)) = .false.
        end do
        if (node_order) then
          ordered = pack([(j,j=1,ndof)],owned)
          k = 0
          do i = 1, ndof/2
            do j = i, ndof, ndof/2
              if (.not. owned(j)) cycle
              k = k+1
              ordered(k) = j
            end do
          end do
        end if
        call ora_symbolic(plan,rp,ci(:nz),peers(:nb),hp(:nb+1),hl(:nh),comm,owned, &
          force_rebuild=.true.,owned_order=ordered,dedup=dedup)
      end if
      call ora_numeric(plan,vals(:nz))
      if (step == 1) then
        call ora_owner_mask(peers(:nb),hp(:nb+1),hl(:nh),me,owned,rule=ora_owner_min_rank)
        call ora_symbolic(explicit_plan,rp,ci(:nz),peers(:nb),hp(:nb+1),hl(:nh),comm,owned=owned,dedup=dedup)
        call ora_numeric(explicit_plan,vals(:nz))
        call require(plan%offset == explicit_plan%offset .and. plan%row_start == explicit_plan%row_start .and. &
          plan%row_end == explicit_plan%row_end,comm,'explicit min-rank row range')
        call require(all(plan%local_to_global == explicit_plan%local_to_global),comm,'explicit min-rank local-to-global map')
        call require(all(plan%row_ptr == explicit_plan%row_ptr),comm,'explicit min-rank row_ptr')
        call require(size(plan%col_ind) == size(explicit_plan%col_ind),comm,'explicit min-rank nonzero count')
        call require(all(plan%col_ind == explicit_plan%col_ind),comm,'explicit min-rank global columns')
        call require(all(transfer(plan%val,0_int64,size(plan%val)) == &
          transfer(explicit_plan%val,0_int64,size(explicit_plan%val))),comm,'explicit min-rank value bits')
      end if
      call check_reference(comm,plan,ids,rp,ci(:nz),vals(:nz),step == 3 .and. .not. split_owners, &
        node_order .and. step == 3,step == 3 .and. split_owners .and. .not. isolated)
    end do
    if (me == 0) print '(a)', 'PASS '//label//' (initial, numeric refresh, forced rebuild with changed pattern and owners)'
  end subroutine check_grid

  subroutine check_owner_mask_info(comm)
    integer, intent(in) :: comm
    integer :: info
    logical :: owned(4)

    call ora_owner_mask([0],[1,3],[1,2],1,owned,ncomponent=0,info=info)
    call require(info == 0 .and. all(owned .eqv. [.false.,.false.,.true.,.true.]),comm,'default owner mask')
    call ora_owner_mask([0],[1,3],[1,2],1,owned,rule=ora_owner_split,info=info)
    call require(info == 0 .and. all(owned .eqv. [.false.,.true.,.true.,.true.]),comm,'scalar split owner mask')
    call ora_owner_mask([0],[1,3],[1,2],1,owned,rule=-1,info=info)
    call require(info == 1,comm,'unknown owner rule')
    call ora_owner_mask([0],[1,3],[1,2],1,owned,rule=ora_owner_split,ncomponent=0,info=info)
    call require(info == 2,comm,'invalid ncomponent')
    call ora_owner_mask([0],[1,3],[1,2],1,owned(:3),rule=ora_owner_split,ncomponent=2,info=info)
    call require(info == 3,comm,'indivisible local rows')
    call ora_owner_mask([0],[1,2],[1],1,owned,rule=ora_owner_split,ncomponent=2,info=info)
    call require(info == 4,comm,'indivisible halo segment')
    call ora_owner_mask([0],[1,5],[1,3,2,4],1,owned,rule=ora_owner_split,ncomponent=2,info=info)
    call require(info == 5,comm,'halo is not component-major')
    call ora_owner_mask([0],[1,5],[1,2,4,3],1,owned,rule=ora_owner_split,ncomponent=2,info=info)
    call require(info == 6,comm,'mismatched node order across halo components')
    call ora_owner_mask([0],[1,3],[1,5],1,owned,info=info)
    call require(info == 7,comm,'halo lid out of range')
    call ora_owner_mask([0],[1],[1,2],1,owned,info=info)
    call require(info == 8,comm,'invalid halo_ptr size')
    call ora_owner_mask([0],[1,2],[1,2],1,owned,info=info)
    call require(info == 8,comm,'invalid halo_ptr endpoint')
    print '(a)', 'PASS owner mask status codes and scalar defaults'
  end subroutine check_owner_mask_info

  subroutine grid_ids(me, isolated, ids, xy)
    integer, intent(in) :: me
    logical, intent(in) :: isolated
    integer, intent(out) :: ids(ndof), xy(2,ndof)
    integer :: i, x, y, component

    do i = 1, ndof
      x = mod(i-1,3)
      y = mod(i-1,9)/3
      component = (i-1)/9
      xy(1,i) = x + 2*mod(me,2)
      xy(2,i) = y + 2*(me/2)
      if (isolated) then
        ids(i) = me*ndof+i
      else
        ids(i) = xy(1,i)+1 + 5*xy(2,i) + 25*component
      end if
    end do
  end subroutine grid_ids

  subroutine check_reference(comm, plan, ids, rp, ci, vals, max_owner, node_order, split)
    integer, intent(in) :: comm, ids(ndof), rp(ndof+1), ci(:)
    type(ora_plan), intent(in) :: plan
    real(real64), intent(in) :: vals(:)
    logical, intent(in) :: max_owner, node_order, split
    integer :: me, np, i, j, p, t, r, c, k, offset, n, g, first, last, lid
    integer :: all_ids(ndof,4), owner(max_global), number(max_global), offsets(0:4)
    integer :: triplet(2,max_nz), all_triplets(2,max_nz,4)
    real(real64) :: contribution(max_nz), all_values(max_nz,4), ref(max_global,max_global)
    logical :: pattern(max_global,max_global)

    call MPI_Comm_rank(comm,me,ierr)
    call MPI_Comm_size(comm,np,ierr)
    triplet = 0
    contribution = 0.0_real64
    contribution(:size(vals)) = vals
    do i = 1, ndof
      do j = rp(i), rp(i+1)-1
        triplet(1,j) = ids(i)
        triplet(2,j) = ids(ci(j))
      end do
    end do
    call MPI_Gather(ids,ndof,MPI_INTEGER,all_ids,ndof,MPI_INTEGER,0,comm,ierr)
    call MPI_Gather(triplet,2*max_nz,MPI_INTEGER,all_triplets,2*max_nz,MPI_INTEGER,0,comm,ierr)
    call MPI_Gather(contribution,max_nz,MPI_DOUBLE_PRECISION,all_values,max_nz,MPI_DOUBLE_PRECISION,0,comm,ierr)
    if (me == 0) then
      owner = 0
      number = 0
      do p = 1, np
        do i = 1, ndof
          g = all_ids(i,p)
          if (max_owner .or. owner(g) == 0) owner(g) = p
        end do
      end do
      if (split .and. np == 2) then
        owner([8,13,33,38]) = 2
      else if (split) then
        ! Physical node IDs of the second node on each of the four two-rank interfaces.
        owner([8,12,15,23]) = [2,3,4,4]
        owner([8,12,15,23]+25) = [2,3,4,4]
      end if
      offsets(0) = 0
      n = 0
      do p = 1, np
        do i = 1, ndof
          lid = i
          if (node_order) lid = (i-1)/2 + 1 + mod(i-1,2)*(ndof/2)
          g = all_ids(lid,p)
          if (owner(g) /= p) cycle
          n = n+1
          number(g) = n
        end do
        offsets(p) = n
      end do
      ref = 0.0_real64
      pattern = .false.
      do p = 1, np
        do t = 1, max_nz
          g = all_triplets(1,t,p)
          if (g == 0) exit
          r = number(g)
          c = number(all_triplets(2,t,p))
          ref(r,c) = ref(r,c) + all_values(t,p)
          pattern(r,c) = .true.
        end do
      end do
    end if
    call MPI_Bcast(number,max_global,MPI_INTEGER,0,comm,ierr)
    call MPI_Bcast(offsets,np+1,MPI_INTEGER,0,comm,ierr)
    call MPI_Bcast(ref,max_global**2,MPI_DOUBLE_PRECISION,0,comm,ierr)
    call MPI_Bcast(pattern,max_global**2,MPI_LOGICAL,0,comm,ierr)

    offset = offsets(me)
    first = offset+1
    last = offsets(me+1)
    call require(all(plan%local_to_global == int(number(ids),int64)),comm,'local-to-global map')
    call require(plan%offset == offset .and. plan%row_start == first .and. plan%row_end == last,comm,'row range')
    call require(size(plan%row_ptr) == last-offset+1,comm,'row_ptr size')
    k = 1
    do r = first, last
      call require(plan%row_ptr(r-offset) == k,comm,'row_ptr')
      do c = 1, offsets(np)
        if (.not. pattern(r,c)) cycle
        call require(k <= size(plan%col_ind),comm,'missing column')
        call require(plan%col_ind(k) == c,comm,'global column')
        call require(plan%val(k) == ref(r,c),comm,'assembled value')
        k = k+1
      end do
    end do
    call require(plan%row_ptr(last-offset+1) == k .and. size(plan%col_ind) == k-1,comm,'row_ptr end and nnz')
  end subroutine check_reference

  subroutine check_empty(comm, dedup)
    integer, intent(in) :: comm, dedup
    type(ora_plan) :: plan
    integer :: me, n, i
    integer :: empty(0)

    call MPI_Comm_rank(comm,me,ierr)
    n = merge(0,1,me == 0)
    call ora_symbolic(plan,[(1,i=0,n)],empty,empty,[1],empty,comm,dedup=dedup)
    call ora_numeric(plan,[real(real64) ::])
    call require(plan%row_start == max(1,me) .and. plan%row_end == me,comm,'empty case row range')
    call require(all(plan%row_ptr == 1) .and. size(plan%row_ptr) == n+1 .and. size(plan%val) == 0,comm,'empty CRS')
    if (me == 0) print '(a)', 'PASS empty neighbor lists, empty rows, and rank with no local DOFs'
  end subroutine check_empty

  subroutine check_sum_order(comm, dedup)
    integer, intent(in) :: comm, dedup
    type(ora_plan) :: plan
    real(real64), parameter :: contributions(0:3) = [1.0e16_real64,2.0_real64,1.0_real64,-1.0e16_real64]
    integer :: me, i

    call MPI_Comm_rank(comm,me,ierr)
    call ora_symbolic(plan,[1,2],[1],pack([(i,i=3,0,-1)],[(i /= me,i=3,0,-1)]),[1,2,3,4],[1,1,1],comm,dedup=dedup)
    call ora_numeric(plan,[contributions(me)])
    if (me == 0) then
      call require(size(plan%val) == 1,comm,'sum-order nonzero count')
      call require(plan%val(1) == 3.0_real64,comm,'own contribution followed by descending neighbors')
      print '(a)', 'PASS floating-point sum order with a four-way shared DOF'
    else
      call require(size(plan%row_ptr) == 1 .and. size(plan%val) == 0,comm,'rank with only ghost DOFs')
    end if
  end subroutine check_sum_order

  subroutine require(condition, comm, message)
    logical, intent(in) :: condition
    integer, intent(in) :: comm
    character(*), intent(in) :: message
    integer :: err

    if (condition) return
    write(error_unit,'(a)') 'FAIL '//message
    call MPI_Abort(comm,1,err)
    error stop
  end subroutine require
end program test_ora
