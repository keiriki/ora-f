module ora
  use iso_fortran_env, only: int64, real64, error_unit
  use mpi
  use ora_hash, only: hash_slot
  use ora_sort, only: sort_columns, find_column
  implicit none
  private
  public :: ora_plan, ora_symbolic, ora_numeric, ora_dedup_hash, ora_dedup_sort
  public :: ora_owner_mask, ora_owner_min_rank, ora_owner_split
  ! Row column merge in ora_symbolic: hash table, or sort plus binary search.
  integer, parameter :: ora_dedup_hash=1, ora_dedup_sort=2
  integer, parameter :: ora_owner_min_rank=1, ora_owner_split=2
  ! Rows of at most max_runs ascending runs skip the hash or sort merge.
  integer, parameter :: max_runs = 16

  type :: ora_plan
    private
    integer(int64), public :: offset=0_int64, row_start=1_int64, row_end=0_int64
    integer(int64), allocatable, public :: local_to_global(:), col_ind(:)
    integer, allocatable, public :: row_ptr(:)
    real(real64), allocatable, public :: val(:)
    logical, public :: blocked=.false. ! built on the node graph (ncomponent)
    integer :: comm=MPI_COMM_NULL
    integer, allocatable :: peers(:), send_ptr(:), recv_ptr(:), requests(:)
    integer :: nin=0 ! input entries
    ! Private copy of row_ptr: callers may move the public CRS arrays out of the plan.
    integer, allocatable :: row_bounds(:)
    integer, allocatable :: send_nz(:), own_ranges(:,:), recv_slot(:)
    ! Slots of the local entries of owned rows not written as runs, row by row: entry j of row r goes to
    ! val(local_slot(slot_ptr(r)+j-own_ranges(1,r))).
    integer, allocatable :: slot_ptr(:), local_slot(:)
    ! Received entries of each owned row, in receive order: recv_order(recv_row_ptr(r):recv_row_ptr(r+1)-1).
    integer, allocatable :: recv_row_ptr(:), recv_order(:)
    ! Rows without received entries whose local entries fill every slot once, as runs (src, dst, length, stride):
    ! val(dst+k*stride) = values(src+k). Row r uses runs(:,run_ptr(r):run_ptr(r+1)-1); none means scattered.
    integer, allocatable :: run_ptr(:), runs(:,:)
    real(real64), allocatable :: send_values(:), recv_values(:)
  end type ora_plan
contains
  pure subroutine ora_owner_mask(peers, halo_ptr, halo_lid, rank, owned, rule, ncomponent, info)
    integer, intent(in) :: peers(:), halo_ptr(:), halo_lid(:), rank
    logical, intent(out) :: owned(:)
    integer, optional, intent(in) :: rule, ncomponent
    integer, optional, intent(out) :: info
    integer, allocatable :: sharers(:)
    integer :: method, nc, n, nnode, i, j, lo, last, length, component, first_lid, node, half

    method = ora_owner_min_rank
    if (present(rule)) method = rule
    if (method /= ora_owner_min_rank .and. method /= ora_owner_split) then
      call owner_mask_error(info,1,'unknown ownership rule')
      return
    end if
    if (size(halo_ptr) /= size(peers)+1 .or. .not. valid_ptr(halo_ptr,size(halo_lid))) then
      call owner_mask_error(info,8,'invalid halo_ptr')
      return
    end if
    n = size(owned)
    if (any(halo_lid < 1 .or. halo_lid > n)) then
      call owner_mask_error(info,7,'halo DOF out of range')
      return
    end if

    owned = .true.
    do i = 1, size(peers)
      if (peers(i) >= rank) cycle
      do j = halo_ptr(i), halo_ptr(i+1)-1
        owned(halo_lid(j)) = .false.
      end do
    end do
    if (present(info)) info = 0
    if (method == ora_owner_min_rank) return

    nc = 1
    if (present(ncomponent)) nc = ncomponent
    if (nc < 1) then
      call owner_mask_error(info,2,'ncomponent must be positive')
      return
    end if
    if (mod(n,nc) /= 0) then
      call owner_mask_error(info,3,'local row count is not divisible by ncomponent')
      return
    end if
    nnode = n/nc
    allocate(sharers(nnode),source=0)
    do i = 1, size(peers)
      lo = halo_ptr(i)
      length = halo_ptr(i+1)-lo
      if (mod(length,nc) /= 0) then
        call owner_mask_error(info,4,'halo size is not divisible by ncomponent')
        return
      end if
      length = length/nc
      if (length == 0) cycle
      last = lo+length-1
      do component = 0, nc-1
        first_lid = component*nnode
        if (any(halo_lid(lo+component*length:last+component*length) <= first_lid .or. &
          halo_lid(lo+component*length:last+component*length) > first_lid+nnode)) then
          call owner_mask_error(info,5,'split ownership requires component-major halo ordering')
          return
        end if
        if (any(halo_lid(lo+component*length:last+component*length) /= halo_lid(lo:last)+first_lid)) then
          call owner_mask_error(info,6,'split ownership requires matching node order in each halo component')
          return
        end if
      end do
      do j = lo, last
        node = halo_lid(j)
        sharers(node) = sharers(node)+1
      end do
    end do
    do i = 1, size(peers)
      lo = halo_ptr(i)
      last = lo+(halo_ptr(i+1)-lo)/nc-1
      half = count(sharers(halo_lid(lo:last)) == 1)/2
      do j = lo, last
        node = halo_lid(j)
        if (sharers(node) /= 1) cycle
        if (half > 0) then
          half = half-1
        else
          owned(node:n:nnode) = rank > peers(i)
        end if
      end do
    end do
  end subroutine ora_owner_mask

  pure subroutine owner_mask_error(info, code, message)
    integer, optional, intent(out) :: info
    integer, intent(in) :: code
    character(*), intent(in) :: message

    if (.not. present(info)) error stop 'ora_owner_mask: '//message
    info = code
  end subroutine owner_mask_error

  recursive subroutine ora_symbolic(plan, row_ptr, col_idx, peers, halo_ptr, halo_lid, comm, owned, force_rebuild, &
    owned_order, dedup, ncomponent)
    type(ora_plan), intent(inout) :: plan
    integer, intent(in) :: row_ptr(:), col_idx(:), peers(:), halo_ptr(:), halo_lid(:), comm
    logical, optional, intent(in) :: owned(:), force_rebuild
    integer, optional, intent(in) :: owned_order(:), dedup, ncomponent
    integer(int64), allocatable, asynchronous :: send_meta(:), recv_meta(:), send_cols(:), recv_cols(:)
    integer, allocatable :: owner(:), seen(:), owned_rows(:), recv_row_ptr(:), fill_pos(:), recv_order(:)
    integer, allocatable :: meta_ptr(:), row_counts(:), row_runs(:), row_unique(:)
    integer :: rank, nproc, ierr, n, nb, i, j, k, lid, peer, count_owned, row, pos, m
    integer :: last, idx, width, info
    integer(int64) :: local_count, candidates
    logical, allocatable :: default_owned(:)
    logical :: rebuild, inter, use_hash

    rebuild = .false.
    if (present(force_rebuild)) rebuild = force_rebuild
    if (plan%comm /= MPI_COMM_NULL .and. .not. rebuild) then
      if (comm /= plan%comm) call fail(comm, 'communicator changed without a rebuild')
      return
    end if

    if (comm == MPI_COMM_NULL) error stop 'ora_symbolic requires a valid MPI communicator'
    use_hash = .true.
    if (present(dedup)) then
      if (dedup /= ora_dedup_hash .and. dedup /= ora_dedup_sort) call fail(comm, 'unknown dedup method')
      use_hash = dedup == ora_dedup_hash
    end if
    call MPI_Comm_test_inter(comm,inter,ierr)
    if (ierr /= MPI_SUCCESS) call fail(comm, 'MPI_Comm_test_inter failed')
    if (inter) call fail(comm, 'expected an MPI intracommunicator')
    call MPI_Comm_rank(comm,rank,ierr)
    if (ierr /= MPI_SUCCESS) call fail(comm, 'MPI_Comm_rank failed')
    call MPI_Comm_size(comm,nproc,ierr)
    if (ierr /= MPI_SUCCESS) call fail(comm, 'MPI_Comm_size failed')
    n = size(row_ptr) - 1
    nb = size(peers)
    if (n < 0 .or. .not. valid_ptr(row_ptr,size(col_idx))) call fail(comm, 'invalid CRS row_ptr')
    if (any(col_idx < 1 .or. col_idx > n)) call fail(comm, 'CRS column out of range')
    if (size(halo_ptr) /= nb+1 .or. .not. valid_ptr(halo_ptr,size(halo_lid))) then
      write(error_unit,'(a,i0,a,i0,a,i0,a,i0,a,*(1x,i0))') 'DIAG rank ',rank,' size(peers)=',nb,' size(halo_ptr)=', &
        size(halo_ptr),' size(halo_lid)=',size(halo_lid),' halo_ptr=',halo_ptr
      write(error_unit,'(a,*(1x,i0))') 'DIAG peers=',peers
      call fail(comm, 'invalid halo_ptr')
    end if
    if (any(halo_lid < 1 .or. halo_lid > n)) call fail(comm, 'halo DOF out of range')
    if (any(peers < 0 .or. peers >= nproc .or. peers == rank)) call fail(comm, 'invalid halo rank')

    allocate(seen(n),source=0)
    do i = 1, nb
      if (any(peers(:i-1) == peers(i))) call fail(comm, 'duplicate halo rank')
      do j = halo_ptr(i), halo_ptr(i+1)-1
        lid = halo_lid(j)
        if (seen(lid) == i) call fail(comm, 'duplicate DOF within a halo segment')
        seen(lid) = i
      end do
    end do
    if (present(owned)) then
      if (size(owned) /= n) call fail(comm, 'invalid owned mask length')
      owner = merge(rank,-1,owned)
    else
      allocate(default_owned(n))
      call ora_owner_mask(peers,halo_ptr,halo_lid,rank,default_owned,rule=ora_owner_min_rank,info=info)
      if (info /= 0) call fail(comm, 'invalid halo for default ownership')
      owner = merge(rank,-1,default_owned)
      deallocate(default_owned)
    end if

    plan = ora_plan()
    if (present(ncomponent)) then
      if (ncomponent < 1) call fail(comm, 'ncomponent must be positive')
      if (ncomponent > 1) then
        call block_symbolic(plan,row_ptr,col_idx,peers,halo_ptr,halo_lid,comm,owner == rank,ncomponent, &
          owned,owned_order,dedup)
        if (plan%blocked) return
      end if
    end if
    plan%peers = peers
    allocate(plan%requests(2*nb))
    count_owned = count(owner == rank)
    local_count = int(count_owned,int64)
    call MPI_Exscan(local_count,plan%offset,1,MPI_INTEGER8,MPI_SUM,comm,ierr)
    if (ierr /= MPI_SUCCESS) call fail(comm, 'owned-row prefix sum failed')
    if (rank == 0) plan%offset = 0_int64
    plan%row_start = plan%offset + 1
    plan%row_end = plan%offset + local_count
    if (present(owned_order)) then
      if (size(owned_order) /= count_owned) call fail(comm, 'invalid owned ordering length')
      seen = 0
      do i = 1, count_owned
        lid = owned_order(i)
        if (lid < 1 .or. lid > n) call fail(comm, 'ordered row out of range')
        if (owner(lid) /= rank .or. seen(lid) /= 0) call fail(comm, 'invalid owned ordering')
        seen(lid) = 1
      end do
      owned_rows = owned_order
    else
      owned_rows = pack([(i,i=1,n)],owner == rank)
    end if
    allocate(plan%local_to_global(n),source=0_int64)
    allocate(plan%own_ranges(2,count_owned))
    do i = 1, count_owned
      lid = owned_rows(i)
      plan%local_to_global(lid) = plan%offset + i
      plan%own_ranges(1,i) = row_ptr(lid)
      plan%own_ranges(2,i) = row_ptr(lid+1)-1
    end do

    ! The matched halo supplies row identities and lengths for both later exchanges.
    if (size(halo_lid,kind=int64)*2 >= huge(0)) call fail(comm, 'halo message plan exceeds local index range')
    meta_ptr = 2*(halo_ptr-1)+1
    allocate(send_meta(2*size(halo_lid)),recv_meta(2*size(halo_lid)))
    do j = 1, size(halo_lid)
      lid = halo_lid(j)
      send_meta(2*j-1) = plan%local_to_global(lid)
      send_meta(2*j) = row_ptr(lid+1)-row_ptr(lid)
    end do
    call exchange_ids(send_meta,recv_meta,meta_ptr,meta_ptr,10)
    seen = 0
    do i = 1, nb
      do j = halo_ptr(i), halo_ptr(i+1)-1
        lid = halo_lid(j)
        if (recv_meta(2*j-1) == 0_int64) cycle
        if (seen(lid) /= 0 .or. owner(lid) == rank) call fail(comm, 'multiple owners for a shared DOF')
        seen(lid) = 1
        owner(lid) = peers(i)
        plan%local_to_global(lid) = recv_meta(2*j-1)
      end do
    end do
    if (any(plan%local_to_global == 0_int64)) call fail(comm, 'missing owner for a local DOF')

    allocate(plan%send_ptr(nb+1),plan%recv_ptr(nb+1),row_counts(count_owned))
    plan%send_ptr(1) = 1
    plan%recv_ptr(1) = 1
    row_counts = 0
    do i = 1, nb
      peer = peers(i)
      plan%send_ptr(i+1) = plan%send_ptr(i)
      plan%recv_ptr(i+1) = plan%recv_ptr(i)
      do j = halo_ptr(i), halo_ptr(i+1)-1
        lid = halo_lid(j)
        ! The default owner claimed in the exchange must be no greater than any sharer.
        if (.not. present(owned) .and. owner(lid) > peer) call fail(comm, 'inconsistent inferred owner')
        if (owner(lid) == peer) then
          call add_count(plan%send_ptr(i+1),row_ptr(lid+1)-row_ptr(lid))
        else if (owner(lid) == rank) then
          row = int(plan%local_to_global(lid)-plan%offset)
          m = int(recv_meta(2*j))
          call add_count(plan%recv_ptr(i+1),m)
          call add_count(row_counts(row),m)
        end if
      end do
    end do
    allocate(send_cols(plan%send_ptr(nb+1)-1),recv_cols(plan%recv_ptr(nb+1)-1))
    allocate(plan%send_nz(size(send_cols)),plan%recv_slot(size(recv_cols)),recv_order(size(recv_cols)))
    allocate(recv_row_ptr(count_owned+1))
    recv_row_ptr(1) = 1
    do row = 1, count_owned
      recv_row_ptr(row+1) = recv_row_ptr(row) + row_counts(row)
    end do
    fill_pos = recv_row_ptr(:count_owned)
    do i = 1, nb
      pos = plan%send_ptr(i)
      idx = plan%recv_ptr(i)
      do j = halo_ptr(i), halo_ptr(i+1)-1
        lid = halo_lid(j)
        if (owner(lid) == peers(i)) then
          do k = row_ptr(lid), row_ptr(lid+1)-1
            plan%send_nz(pos) = k
            send_cols(pos) = plan%local_to_global(col_idx(k))
            pos = pos + 1
          end do
        else if (owner(lid) == rank) then
          row = int(plan%local_to_global(lid)-plan%offset)
          do k = 1, int(recv_meta(2*j))
            recv_order(fill_pos(row)) = idx
            fill_pos(row) = fill_pos(row) + 1
            idx = idx + 1
          end do
        end if
      end do
    end do
    call exchange_ids(send_cols,recv_cols,plan%send_ptr,plan%recv_ptr,11)
    if (any(recv_cols <= 0_int64)) call fail(comm, 'invalid received global column')
    deallocate(send_meta,recv_meta,send_cols,meta_ptr,owner,seen,fill_pos)

    ! Merge each owned row's local and received columns. The hash table is reused across rows
    ! and only the slots touched by a row are cleared.
    width = 0
    do row = 1, count_owned
      lid = owned_rows(row)
      candidates = int(row_counts(row),int64) + (row_ptr(lid+1)-row_ptr(lid))
      if (2*candidates+1 > huge(0)) call fail(comm, 'row hash exceeds local index range')
      width = max(width,int(candidates))
    end do
    ! Pass 1 counts each row's unique columns, pass 2 writes them and the slots. Rows are independent:
    ! each writes only its own part of col_ind, local_slot and recv_slot.
    allocate(plan%row_ptr(count_owned+1),source=1)
    allocate(plan%local_slot(size(col_idx)),row_runs(count_owned),row_unique(count_owned),plan%col_ind(0))
    call merge_rows(1)
    do row = 1, count_owned
      last = plan%row_ptr(row)
      call add_count(last,row_unique(row))
      plan%row_ptr(row+1) = last
    end do
    deallocate(plan%col_ind)
    allocate(plan%col_ind(plan%row_ptr(count_owned+1)-1))
    call merge_rows(2)

    allocate(plan%val(size(plan%col_ind)),source=0.0_real64)
    allocate(plan%send_values(size(plan%send_nz)),plan%recv_values(size(plan%recv_slot)))
    call move_alloc(recv_row_ptr,plan%recv_row_ptr)
    call move_alloc(recv_order,plan%recv_order)
    call find_runs(plan)
    plan%comm = comm
  contains
    subroutine add_count(total, extra)
      integer, intent(inout) :: total
      integer, intent(in) :: extra

      if (extra < 0 .or. extra > huge(total)-total) call fail(comm, 'symbolic plan exceeds local index range')
      total = total + extra
    end subroutine add_count

    subroutine merge_rows(pass)
      integer, intent(in) :: pass
      integer(int64), allocatable :: columns(:), keys(:)
      integer, allocatable :: touched(:), slot_of(:)
      integer :: row, lid, first, q

      !$omp parallel private(columns, keys, touched, slot_of, row, lid, first, q)
      allocate(columns(width))
      if (use_hash) then
        allocate(keys(2*width+1),source=0_int64)
        allocate(touched(width),slot_of(size(keys)))
      else
        allocate(keys(0),touched(0),slot_of(0))
      end if
      !$omp do schedule(dynamic,64)
      do row = 1, count_owned
        lid = owned_rows(row)
        first = row_ptr(lid)
        q = recv_row_ptr(row)-1
        call merge_row(pass,use_hash,first,row_ptr(lid+1)-first,q,recv_row_ptr(row+1)-1-q,plan%row_ptr(row)-1, &
          col_idx,plan%local_to_global,recv_cols,recv_order,row_runs(row),row_unique(row),plan%col_ind, &
          plan%local_slot,plan%recv_slot,columns,keys,touched,slot_of)
      end do
      !$omp end do
      !$omp end parallel
    end subroutine merge_rows

    subroutine exchange_ids(send, recv, sp, rp, tag)
      integer(int64), contiguous, asynchronous, intent(in) :: send(:)
      integer(int64), contiguous, asynchronous, intent(out) :: recv(:)
      integer, intent(in) :: sp(:), rp(:), tag
      integer :: r, nsend, nrecv, actual
      integer :: statuses(MPI_STATUS_SIZE,2*nb)

      plan%requests = MPI_REQUEST_NULL
      do r = 1, nb
        nsend = sp(r+1)-sp(r)
        nrecv = rp(r+1)-rp(r)
        if (nrecv > 0) then
          call MPI_Irecv(recv(rp(r):rp(r+1)-1),nrecv,MPI_INTEGER8,peers(r),tag,comm,plan%requests(r),ierr)
          if (ierr /= MPI_SUCCESS) call fail(comm, 'posting symbolic receive failed')
        end if
        if (nsend > 0) then
          call MPI_Isend(send(sp(r):sp(r+1)-1),nsend,MPI_INTEGER8,peers(r),tag,comm,plan%requests(nb+r),ierr)
          if (ierr /= MPI_SUCCESS) call fail(comm, 'posting symbolic send failed')
        end if
      end do
      call MPI_Waitall(2*nb,plan%requests,statuses,ierr)
      if (ierr /= MPI_SUCCESS) call fail(comm, 'symbolic MPI exchange failed')
      do r = 1, nb
        nrecv = rp(r+1)-rp(r)
        if (nrecv == 0) cycle
        call MPI_Get_count(statuses(:,r),MPI_INTEGER8,actual,ierr)
        if (ierr /= MPI_SUCCESS) call fail(comm, 'MPI_Get_count failed')
        if (actual /= nrecv) call fail(comm, 'halo peer sent an unexpected message length')
      end do
    end subroutine exchange_ids
  end subroutine ora_symbolic

  ! Symbolic phase on the node graph, expanded to the plan the general path would build. Input is already
  ! validated. Collective; leaves plan%blocked false on every rank if any rank does not have the block form.
  recursive subroutine block_symbolic(plan, row_ptr, col_idx, peers, halo_ptr, halo_lid, comm, mine, nc, owned, &
    owned_order, dedup)
    type(ora_plan), intent(inout) :: plan
    integer, intent(in) :: row_ptr(:), col_idx(:), peers(:), halo_ptr(:), halo_lid(:), comm, nc
    logical, intent(in) :: mine(:)
    logical, optional, intent(in) :: owned(:)
    integer, optional, intent(in) :: owned_order(:), dedup
    type(ora_plan) :: nodes
    integer, allocatable :: node_ptr(:), node_col(:), node_halo_ptr(:), node_halo(:), node_order(:)
    integer, allocatable :: slot_row(:), sent_at(:), node_slot(:)
    logical, allocatable :: node_owned(:)
    logical :: ok, coupled(nc,nc)
    integer :: votes(1+2*nc*nc), width(nc), before(nc), place(nc,nc), comps(nc,nc), cursor(nc)
    integer :: n, nnode, nrow, total, length, i, j, k, c, d, m, q, r, lo, row, pos, first, slot, ierr

    n = size(mine)
    nnode = n/nc
    coupled = .false.
    ok = mod(n,nc) == 0
    if (ok) ok = node_layout()
    if (ok) call split_blocks(row_ptr,col_idx,nc,node_ptr,node_col,coupled,ok)
    ! A rank without entries accepts any coupling table: both of its votes are 1.
    votes(1) = merge(1,0,ok)
    votes(2:1+nc*nc) = merge(1,0,reshape(coupled,[nc*nc]) .or. size(col_idx) == 0)
    votes(2+nc*nc:) = merge(1,0,.not. reshape(coupled,[nc*nc]) .or. size(col_idx) == 0)
    call MPI_Allreduce(MPI_IN_PLACE,votes,size(votes),MPI_INTEGER,MPI_MIN,comm,ierr)
    if (ierr /= MPI_SUCCESS) call fail(comm, 'block structure check failed')
    if (votes(1) == 0 .or. any(votes(2:1+nc*nc)+votes(2+nc*nc:) == 0)) return
    coupled = reshape(votes(2:1+nc*nc) == 1,[nc,nc])

    call ora_symbolic(nodes,node_ptr,node_col,peers,node_halo_ptr,node_halo,comm,owned=node_owned, &
      owned_order=node_order,dedup=dedup)
    call expand_slots(nodes,node_slot)

    total = 0
    do c = 1, nc
      before(c) = total
      width(c) = 0
      do d = 1, nc
        if (.not. coupled(c,d)) cycle
        width(c) = width(c)+1
        comps(width(c),c) = d
        place(c,d) = width(c)
      end do
      total = total+width(c)
    end do
    if (int(total,int64)*max(size(nodes%col_ind),size(nodes%send_nz),size(nodes%recv_slot)) >= huge(0)) &
      call fail(comm, 'symbolic plan exceeds local index range')

    nrow = size(nodes%row_ptr)-1
    plan%offset = nc*nodes%offset
    plan%row_start = plan%offset+1
    plan%row_end = plan%offset+int(nc,int64)*nrow
    plan%peers = peers
    plan%send_ptr = total*(nodes%send_ptr-1)+1
    plan%recv_ptr = total*(nodes%recv_ptr-1)+1
    allocate(plan%requests(2*size(peers)),plan%local_to_global(n),plan%own_ranges(2,nc*nrow))
    allocate(plan%row_ptr(nc*nrow+1),plan%col_ind(total*size(nodes%col_ind)),plan%local_slot(size(col_idx)))
    allocate(plan%send_nz(total*size(nodes%send_nz)),plan%recv_slot(total*size(nodes%recv_slot)))
    allocate(slot_row(size(nodes%col_ind)),sent_at(size(node_col)))

    ! Columns of a row: neighbor nodes ascending, then the coupled components of each.
    do r = 1, nrow
      slot_row(nodes%row_ptr(r):nodes%row_ptr(r+1)-1) = r
      length = nodes%row_ptr(r+1)-nodes%row_ptr(r)
      do c = 1, nc
        pos = total*(nodes%row_ptr(r)-1)+before(c)*length
        plan%row_ptr(nc*(r-1)+c) = pos+1
        do k = nodes%row_ptr(r), nodes%row_ptr(r+1)-1
          do d = 1, width(c)
            pos = pos+1
            plan%col_ind(pos) = nc*(nodes%col_ind(k)-1)+comps(d,c)
          end do
        end do
      end do
    end do
    plan%row_ptr(nc*nrow+1) = total*size(nodes%col_ind)+1

    ! Each node entry travels as its coupled values in (row component, column component) order.
    do j = 1, size(nodes%send_nz)
      sent_at(nodes%send_nz(j)) = total*(j-1)
    end do
    do i = 1, nnode
      r = 0
      if (mine(i)) r = int(nodes%local_to_global(i)-nodes%offset)
      do c = 1, nc
        row = i+(c-1)*nnode
        plan%local_to_global(row) = nc*(nodes%local_to_global(i)-1)+c
        cursor = node_ptr(i)-1
        ! Entries of one component usually follow each other: divide only when the component changes.
        d = 1
        lo = 0
        if (r > 0) then
          plan%own_ranges(:,nc*(r-1)+c) = [row_ptr(row),row_ptr(row+1)-1]
          pos = plan%row_ptr(nc*(r-1)+c)-1
          first = nodes%row_ptr(r)
          do j = row_ptr(row), row_ptr(row+1)-1
            if (col_idx(j) <= lo .or. col_idx(j) > lo+nnode) then
              d = (col_idx(j)-1)/nnode+1
              lo = (d-1)*nnode
            end if
            cursor(d) = cursor(d)+1
            plan%local_slot(j) = pos+(node_slot(cursor(d))-first)*width(c)+place(c,d)
          end do
        else
          do j = row_ptr(row), row_ptr(row+1)-1
            if (col_idx(j) <= lo .or. col_idx(j) > lo+nnode) then
              d = (col_idx(j)-1)/nnode+1
              lo = (d-1)*nnode
            end if
            cursor(d) = cursor(d)+1
            plan%send_nz(sent_at(cursor(d))+before(c)+place(c,d)) = j
          end do
        end if
      end do
    end do
    m = 0
    do j = 1, size(nodes%recv_slot)
      slot = nodes%recv_slot(j)
      r = slot_row(slot)
      do c = 1, nc
        pos = plan%row_ptr(nc*(r-1)+c)-1+(slot-nodes%row_ptr(r))*width(c)
        do d = 1, width(c)
          m = m+1
          plan%recv_slot(m) = pos+d
        end do
      end do
    end do
    ! Node entry j of row r carries the values total*(j-1)+before(c)+d of the row's component rows c.
    allocate(plan%recv_row_ptr(nc*nrow+1),plan%recv_order(size(plan%recv_slot)))
    plan%recv_row_ptr(1) = 1
    m = 0
    do r = 1, nrow
      do c = 1, nc
        do q = nodes%recv_row_ptr(r), nodes%recv_row_ptr(r+1)-1
          j = nodes%recv_order(q)
          do d = 1, width(c)
            m = m+1
            plan%recv_order(m) = total*(j-1)+before(c)+d
          end do
        end do
        plan%recv_row_ptr(nc*(r-1)+c+1) = m+1
      end do
    end do

    allocate(plan%val(size(plan%col_ind)),source=0.0_real64)
    allocate(plan%send_values(size(plan%send_nz)),plan%recv_values(size(plan%recv_slot)))
    call find_runs(plan)
    plan%blocked = .true.
    plan%comm = comm
  contains
    ! Reduce halo, ownership and row order to nodes; false unless every node moves as a whole.
    logical function node_layout()
      node_layout = .false.
      if (any(mod(halo_ptr-1,nc) /= 0)) return
      node_halo_ptr = (halo_ptr-1)/nc+1
      allocate(node_halo(size(halo_lid)/nc))
      do i = 1, size(peers)
        lo = halo_ptr(i)
        length = (halo_ptr(i+1)-lo)/nc
        if (any(halo_lid(lo:lo+length-1) > nnode)) return
        do c = 1, nc-1
          if (any(halo_lid(lo+c*length:lo+(c+1)*length-1) /= halo_lid(lo:lo+length-1)+c*nnode)) return
        end do
        node_halo(node_halo_ptr(i):node_halo_ptr(i+1)-1) = halo_lid(lo:lo+length-1)
      end do
      do c = 1, nc-1
        if (any(mine(c*nnode+1:(c+1)*nnode) .neqv. mine(:nnode))) return
      end do
      if (present(owned)) node_owned = mine(:nnode)
      nrow = count(mine(:nnode))
      if (present(owned_order)) then
        if (size(owned_order) /= nc*nrow) return
        node_order = owned_order(1::nc)
        if (any(node_order < 1 .or. node_order > nnode)) return
        do c = 1, nc-1
          if (any(owned_order(c+1::nc) /= node_order+c*nnode)) return
        end do
      else if (nrow > 0) then
        return ! component-major global numbering
      end if
      node_layout = .true.
    end function node_layout
  end subroutine block_symbolic

  ! Factor a component-major CRS into one node graph and one coupling table. Within a row, the entries of
  ! every coupled component must list the same nodes in the same order.
  pure subroutine split_blocks(row_ptr, col_idx, nc, node_ptr, node_col, coupled, ok)
    integer, intent(in) :: row_ptr(:), col_idx(:), nc
    integer, allocatable, intent(out) :: node_ptr(:), node_col(:)
    logical, intent(out) :: coupled(nc,nc), ok
    integer :: width(nc), cursor(nc), nnode, i, j, c, d, row, first, length, lead, lead_col, node

    ok = .false.
    coupled = .false.
    nnode = (size(row_ptr)-1)/nc
    allocate(node_ptr(nnode+1),source=1)
    if (size(col_idx) == 0) then
      allocate(node_col(0))
      ok = .true.
      return
    end if
    do i = 1, nnode
      do c = 1, nc
        row = i+(c-1)*nnode
        do j = row_ptr(row), row_ptr(row+1)-1
          coupled(c,(col_idx(j)-1)/nnode+1) = .true.
        end do
      end do
      if (any(coupled)) exit
    end do
    width = count(coupled,dim=2)
    if (mod(size(col_idx),sum(width)) /= 0) return
    allocate(node_col(size(col_idx)/sum(width)))
    lead = findloc(width > 0,.true.,dim=1)
    lead_col = findloc(coupled(lead,:),.true.,dim=1)

    do i = 1, nnode
      first = node_ptr(i)
      row = i+(lead-1)*nnode
      length = (row_ptr(row+1)-row_ptr(row))/width(lead)
      do c = 1, nc
        row = i+(c-1)*nnode
        if (row_ptr(row+1)-row_ptr(row) /= width(c)*length) return
      end do
      node_ptr(i+1) = first+length
      row = i+(lead-1)*nnode
      node = first
      do j = row_ptr(row), row_ptr(row+1)-1
        if ((col_idx(j)-1)/nnode+1 /= lead_col) cycle
        if (node == first+length) return
        node_col(node) = col_idx(j)-(lead_col-1)*nnode
        node = node+1
      end do
      if (node /= first+length) return
      do c = 1, nc
        row = i+(c-1)*nnode
        cursor = first
        do j = row_ptr(row), row_ptr(row+1)-1
          d = (col_idx(j)-1)/nnode+1
          if (.not. coupled(c,d) .or. cursor(d) == first+length) return
          if (node_col(cursor(d)) /= col_idx(j)-(d-1)*nnode) return
          cursor(d) = cursor(d)+1
        end do
      end do
    end do
    ok = .true.
  end subroutine split_blocks

  ! Describe each owned row that receives nothing and whose local entries hit every slot of the row exactly once
  ! as runs of constant stride. Runs shorter than min_run make the row fall back to the scattered kernel.
  ! Merge one owned row. Its candidates are its nloc local entries (global column l2g(col_idx(first+c-1))),
  ! then its nrecv received ones (recv_cols(recv_order(q+c))). Pass 1 sets nrun, the number of strictly
  ! ascending runs, and nunique; pass 2 writes the unique columns to col_ind(slot0+1:slot0+nunique) and the
  ! slot of every candidate to local_slot or recv_slot. A row of one run is copied, one of at most max_runs
  ! runs is merged in one sweep that keeps taking the smallest run head, and longer ones use the hash table
  ! or a sort; all give the same columns and slots. columns, keys, touched and slot_of are the calling
  ! thread's scratch (keys all zero on entry and on return). recursive: the locals live on the stack.
  recursive subroutine merge_row(pass, use_hash, first, nloc, q, nrecv, slot0, col_idx, l2g, recv_cols, &
    recv_order, nrun, nunique, col_ind, local_slot, recv_slot, columns, keys, touched, slot_of)
    integer, intent(in) :: pass, first, nloc, q, nrecv, slot0, col_idx(:), recv_order(:)
    logical, intent(in) :: use_hash
    integer(int64), intent(in) :: l2g(:), recv_cols(:)
    integer, intent(inout) :: nrun, nunique, local_slot(:), recv_slot(:), touched(:), slot_of(:)
    integer(int64), intent(inout) :: col_ind(:), columns(:), keys(:)
    integer :: head(max_runs), tail(max_runs), ncand, c, t, best, h
    integer(int64) :: cur(max_runs), key, previous

    ncand = nloc+nrecv
    if (pass == 1) then
      nrun = min(ncand,1)
      previous = 0_int64 ! global columns are positive
      do c = 1, ncand
        if (c <= nloc) then
          key = l2g(col_idx(first+c-1))
        else
          key = recv_cols(recv_order(q+c-nloc))
        end if
        if (key <= previous) nrun = nrun+1
        previous = key
      end do
    end if

    if (nrun <= 1) then
      ! Already ascending: the candidates are the row's columns in order.
      nunique = ncand
      if (pass == 1) return
      do c = 1, nloc
        col_ind(slot0+c) = l2g(col_idx(first+c-1))
        local_slot(first+c-1) = slot0+c
      end do
      do c = 1, nrecv
        t = recv_order(q+c)
        col_ind(slot0+nloc+c) = recv_cols(t)
        recv_slot(t) = slot0+nloc+c
      end do
      return
    end if

    if (nrun <= max_runs) then
      nrun = 0
      do c = 1, ncand
        if (c <= nloc) then
          key = l2g(col_idx(first+c-1))
        else
          key = recv_cols(recv_order(q+c-nloc))
        end if
        if (c == 1) then
          nrun = 1
          head(1) = 1
        else if (key <= columns(c-1)) then
          tail(nrun) = c-1
          nrun = nrun+1
          head(nrun) = c
        end if
        columns(c) = key
      end do
      tail(nrun) = ncand
      cur(:nrun) = columns(head(:nrun))
      nunique = 0
      previous = 0_int64
      do c = 1, ncand
        best = 1
        do t = 2, nrun
          if (cur(t) < cur(best)) best = t
        end do
        key = cur(best)
        if (key /= previous) then
          nunique = nunique+1
          previous = key
          if (pass == 2) col_ind(slot0+nunique) = key
        end if
        if (pass == 2) then
          t = head(best)
          if (t <= nloc) then
            local_slot(first+t-1) = slot0+nunique
          else
            recv_slot(recv_order(q+t-nloc)) = slot0+nunique
          end if
        end if
        head(best) = head(best)+1
        if (head(best) > tail(best)) then
          cur(best) = huge(key)
        else
          cur(best) = columns(head(best))
        end if
      end do
      return
    end if

    nunique = 0
    if (use_hash) then
      do c = 1, ncand
        if (c <= nloc) then
          key = l2g(col_idx(first+c-1))
        else
          key = recv_cols(recv_order(q+c-nloc))
        end if
        h = hash_slot(keys,key)
        if (keys(h) /= 0_int64) cycle
        keys(h) = key
        nunique = nunique+1
        touched(nunique) = h
        columns(nunique) = key
      end do
    else
      do c = 1, ncand
        if (c <= nloc) then
          columns(c) = l2g(col_idx(first+c-1))
        else
          columns(c) = recv_cols(recv_order(q+c-nloc))
        end if
      end do
      call sort_columns(columns(:ncand))
      do c = 1, ncand
        if (nunique > 0) then
          if (columns(c) == columns(nunique)) cycle
        end if
        nunique = nunique+1
        columns(nunique) = columns(c)
      end do
    end if
    if (pass == 2) then
      if (use_hash) call sort_columns(columns(:nunique))
      col_ind(slot0+1:slot0+nunique) = columns(:nunique)
      if (use_hash) then
        do c = 1, nunique
          slot_of(hash_slot(keys,columns(c))) = slot0+c
        end do
        do c = 1, nloc
          local_slot(first+c-1) = slot_of(hash_slot(keys,l2g(col_idx(first+c-1))))
        end do
        do c = 1, nrecv
          t = recv_order(q+c)
          recv_slot(t) = slot_of(hash_slot(keys,recv_cols(t)))
        end do
      else
        do c = 1, nloc
          local_slot(first+c-1) = slot0 + find_column(columns(:nunique),l2g(col_idx(first+c-1)))
        end do
        do c = 1, nrecv
          t = recv_order(q+c)
          recv_slot(t) = slot0 + find_column(columns(:nunique),recv_cols(t))
        end do
      end if
    end if
    if (use_hash) keys(touched(:nunique)) = 0_int64
  end subroutine merge_row

  subroutine find_runs(plan)
    type(ora_plan), intent(inout) :: plan
    integer, parameter :: min_run = 4
    integer, allocatable :: hit(:), runs(:,:)
    integer :: nrow, r, j, first, last, width, nrun, total, stride, start

    nrow = size(plan%row_ptr)-1
    width = 0
    do r = 1, nrow
      width = max(width,plan%row_ptr(r+1)-plan%row_ptr(r))
    end do
    ! Every run is at least min_run long unless it is the whole row.
    allocate(hit(width),source=0)
    allocate(runs(4,size(plan%local_slot)/min_run+nrow))
    allocate(plan%run_ptr(nrow+1))
    plan%run_ptr(1) = 1
    total = 0
    rows: do r = 1, nrow
      plan%run_ptr(r+1) = total+1
      first = plan%own_ranges(1,r)
      last = plan%own_ranges(2,r)
      if (plan%recv_row_ptr(r+1) /= plan%recv_row_ptr(r)) cycle
      if (last-first+1 /= plan%row_ptr(r+1)-plan%row_ptr(r) .or. last < first) cycle
      do j = first, last
        if (hit(plan%local_slot(j)-plan%row_ptr(r)+1) == r) cycle rows
        hit(plan%local_slot(j)-plan%row_ptr(r)+1) = r
      end do
      nrun = 0
      start = first
      do while (start <= last)
        stride = 1
        if (start < last) stride = plan%local_slot(start+1)-plan%local_slot(start)
        j = start+1
        do while (j <= last)
          if (plan%local_slot(j)-plan%local_slot(j-1) /= stride) exit
          j = j+1
        end do
        if (j-start < min(min_run,last-first+1)) cycle rows
        nrun = nrun+1
        runs(:,total+nrun) = [start,plan%local_slot(start),j-start,stride]
        start = j
      end do
      total = total+nrun
      plan%run_ptr(r+1) = total+1
    end do rows
    plan%runs = runs(:,:total)
    plan%row_bounds = plan%row_ptr

    ! Keep slots only for the rows that are not runs.
    allocate(plan%slot_ptr(nrow+1))
    plan%slot_ptr(1) = 1
    do r = 1, nrow
      plan%slot_ptr(r+1) = plan%slot_ptr(r)
      if (plan%run_ptr(r+1) == plan%run_ptr(r)) &
        plan%slot_ptr(r+1) = plan%slot_ptr(r)+plan%own_ranges(2,r)-plan%own_ranges(1,r)+1
    end do
    deallocate(hit)
    allocate(hit(plan%slot_ptr(nrow+1)-1))
    do r = 1, nrow
      first = plan%own_ranges(1,r)
      hit(plan%slot_ptr(r):plan%slot_ptr(r+1)-1) = plan%local_slot(first:first+plan%slot_ptr(r+1)-plan%slot_ptr(r)-1)
    end do
    plan%nin = size(plan%local_slot)
    call move_alloc(hit,plan%local_slot)
  end subroutine find_runs

  ! The slot of every local entry of an owned row (0 for other entries), from runs and kept slots.
  subroutine expand_slots(plan, slot)
    type(ora_plan), intent(in) :: plan
    integer, allocatable, intent(out) :: slot(:)
    integer :: r, q, k, first

    allocate(slot(plan%nin),source=0)
    do r = 1, size(plan%row_bounds)-1
      first = plan%own_ranges(1,r)
      do q = plan%run_ptr(r), plan%run_ptr(r+1)-1
        do k = 0, plan%runs(3,q)-1
          slot(plan%runs(1,q)+k) = plan%runs(2,q)+k*plan%runs(4,q)
        end do
      end do
      k = plan%slot_ptr(r+1)-plan%slot_ptr(r)
      slot(first:first+k-1) = plan%local_slot(plan%slot_ptr(r):plan%slot_ptr(r+1)-1)
    end do
  end subroutine expand_slots

  subroutine ora_numeric(plan, values)
    type(ora_plan), asynchronous, intent(inout) :: plan
    real(real64), intent(in) :: values(:)
    integer :: i, nb, nsend, nrecv, nrow, ierr

    if (plan%comm == MPI_COMM_NULL) error stop 'ora_numeric requires ora_symbolic first'
    if (size(values) /= plan%nin) call fail(plan%comm, 'numeric input length changed')
    nb = size(plan%peers)
    nrow = size(plan%row_bounds)-1
    call pack_values(size(plan%send_nz),size(values),plan%send_nz,values,plan%send_values)
    plan%requests = MPI_REQUEST_NULL
    do i = 1, nb
      nsend = plan%send_ptr(i+1)-plan%send_ptr(i)
      nrecv = plan%recv_ptr(i+1)-plan%recv_ptr(i)
      if (nrecv > 0) then
        call MPI_Irecv(plan%recv_values(plan%recv_ptr(i)),nrecv,MPI_DOUBLE_PRECISION, &
          plan%peers(i),20,plan%comm,plan%requests(i),ierr)
        if (ierr /= MPI_SUCCESS) call fail(plan%comm, 'posting numeric receive failed')
      end if
      if (nsend > 0) then
        call MPI_Isend(plan%send_values(plan%send_ptr(i)),nsend,MPI_DOUBLE_PRECISION, &
          plan%peers(i),20,plan%comm,plan%requests(nb+i),ierr)
        if (ierr /= MPI_SUCCESS) call fail(plan%comm, 'posting numeric send failed')
      end if
    end do
    ! Rows without received entries need no message; build them while the messages travel.
    call local_rows(nrow,size(plan%val),size(values),size(plan%runs,2),size(plan%local_slot),plan%row_bounds, &
      plan%own_ranges,plan%recv_row_ptr,plan%run_ptr,plan%runs,plan%slot_ptr,plan%local_slot,values,plan%val)
    call MPI_Waitall(2*nb,plan%requests,MPI_STATUSES_IGNORE,ierr)
    if (ierr /= MPI_SUCCESS) call fail(plan%comm, 'numeric MPI exchange failed')
    call received_rows(nrow,size(plan%val),size(values),size(plan%recv_slot),size(plan%local_slot),plan%row_bounds, &
      plan%own_ranges,plan%recv_row_ptr,plan%slot_ptr,plan%local_slot,values,plan%recv_order,plan%recv_slot, &
      plan%recv_values,plan%val)
  end subroutine ora_numeric

  ! The numeric kernels take explicit-shape arrays without the asynchronous attribute so the compiler can
  ! keep indexes in registers; ora_numeric calls them only while their arrays take no part in a pending
  ! message. Each output row is zeroed, then gets its local entries in input order and its received entries
  ! in receive order, so every value is summed in the same order as a separate zero pass would give.
  subroutine pack_values(nsend, nin, send_nz, values, send_values)
    integer, intent(in) :: nsend, nin, send_nz(nsend)
    real(real64), intent(in) :: values(nin)
    real(real64), intent(out) :: send_values(nsend)
    integer :: j

    !$omp parallel do schedule(static)
    do j = 1, nsend
      send_values(j) = values(send_nz(j))
    end do
  end subroutine pack_values

  subroutine local_rows(nrow, nval, nin, nrun, nslot, row_ptr, own_ranges, recv_row_ptr, run_ptr, runs, slot_ptr, &
    local_slot, values, val)
    integer, intent(in) :: nrow, nval, nin, nrun, row_ptr(nrow+1), own_ranges(2,nrow), recv_row_ptr(nrow+1)
    integer, intent(in) :: nslot, run_ptr(nrow+1), runs(4,nrun), slot_ptr(nrow+1), local_slot(nslot)
    real(real64), intent(in) :: values(nin)
    real(real64), intent(inout) :: val(nval)
    integer :: r, j, k, q, src, dst, stride
#ifdef ORA_NONTEMPORAL
    interface
      subroutine ora_stream_add0(dst, src, n) bind(c)
        use, intrinsic :: iso_c_binding, only: c_int
        import :: real64
        real(real64) :: dst(*)
        real(real64), intent(in) :: src(*)
        integer(c_int), value :: n
      end subroutine ora_stream_add0
      subroutine ora_store_fence() bind(c)
      end subroutine ora_store_fence
    end interface
#endif

    ! Rows are independent and each sums in a fixed order, so threads do not change the bits.
    !$omp parallel private(r, j, k, q, src, dst, stride)
    !$omp do schedule(dynamic,64)
    do r = 1, nrow
      if (recv_row_ptr(r+1) /= recv_row_ptr(r)) cycle
      if (run_ptr(r+1) > run_ptr(r)) then
        ! Each slot gets exactly one local value; adding it to +0.0 keeps the bits of the scattered kernel.
        do q = run_ptr(r), run_ptr(r+1)-1
          src = runs(1,q)
          dst = runs(2,q)
          stride = runs(4,q)
#ifdef ORA_NONTEMPORAL
          ! Non-temporal stores pay off only for contiguous runs; strided ones were slower.
          if (stride == 1) then
            call ora_stream_add0(val(dst),values(src),runs(3,q))
            cycle
          end if
#endif
          do k = 0, runs(3,q)-1
            val(dst+k*stride) = 0.0_real64 + values(src+k)
          end do
        end do
        cycle
      end if
      val(row_ptr(r):row_ptr(r+1)-1) = 0.0_real64
      q = slot_ptr(r)-own_ranges(1,r)
      do j = own_ranges(1,r), own_ranges(2,r)
        k = local_slot(q+j)
        val(k) = val(k) + values(j)
      end do
    end do
    !$omp end do nowait
#ifdef ORA_NONTEMPORAL
    call ora_store_fence() ! each thread orders its own non-temporal stores
#endif
    !$omp end parallel
  end subroutine local_rows

  subroutine received_rows(nrow, nval, nin, nrecv, nslot, row_ptr, own_ranges, recv_row_ptr, slot_ptr, local_slot, &
    values, recv_order, recv_slot, recv_values, val)
    integer, intent(in) :: nrow, nval, nin, nrecv, nslot, row_ptr(nrow+1), own_ranges(2,nrow), recv_row_ptr(nrow+1)
    integer, intent(in) :: slot_ptr(nrow+1), local_slot(nslot), recv_order(nrecv), recv_slot(nrecv)
    real(real64), intent(in) :: values(nin), recv_values(nrecv)
    real(real64), intent(inout) :: val(nval)
    integer :: r, j, k, q

    !$omp parallel do schedule(dynamic,64) private(j, k, q)
    do r = 1, nrow
      if (recv_row_ptr(r+1) == recv_row_ptr(r)) cycle
      val(row_ptr(r):row_ptr(r+1)-1) = 0.0_real64
      q = slot_ptr(r)-own_ranges(1,r)
      do j = own_ranges(1,r), own_ranges(2,r)
        k = local_slot(q+j)
        val(k) = val(k) + values(j)
      end do
      do q = recv_row_ptr(r), recv_row_ptr(r+1)-1
        j = recv_order(q)
        k = recv_slot(j)
        val(k) = val(k) + recv_values(j)
      end do
    end do
  end subroutine received_rows

  pure logical function valid_ptr(ptr, n)
    integer, intent(in) :: ptr(:), n
    integer :: k

    k = size(ptr)
    valid_ptr = .false.
    if (k == 0 .or. n == huge(n)) return
    valid_ptr = ptr(1) == 1 .and. ptr(k) == n+1 .and. all(ptr(:k-1) <= ptr(2:))
  end function valid_ptr

  subroutine fail(comm, message)
    integer, intent(in) :: comm
    character(*), intent(in) :: message
    integer :: ierr

    write(error_unit,'(a)') 'ora-f: '//message
    call MPI_Abort(comm,1,ierr)
    error stop
  end subroutine fail
end module ora
