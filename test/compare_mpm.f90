! Optional compatibility check against a local MPM linsolve and ppOpen-SOL.
program compare_mpm
  use linsolve_common
  use linsolve_halo, only: halo_owned
  use linsolve_example_grid, only: make_grid
  use linsolve_ppohsol
  use mpi
  use ora
  implicit none
  integer, parameter :: nc=4
  type(t_crs) :: a
  type(t_halo) :: h
  type(t_dirichlet) :: bc
  type(t_ppoh_solver) :: state
  type(t_ppoh_options) :: options
  type(t_ppoh_report) :: report
  type(t_solve_result) :: result
  type(ora_plan) :: plan
  integer :: ierr, rank, np, node, other, c, d, i, j, k, p, lo, hi, at, step, status, comparisons
  integer :: gid(9), xy(2,9), extent(2)
  integer, allocatable :: hp(:), hl(:)
  logical :: owned(nc*9)
  real(real64) :: b(nc*9), x(nc*9), factor

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  call require(np == 4,'requires four ranks')
  call make_grid(MPI_COMM_WORLD,h,gid,xy,extent)

  a%nrow = nc*h%nlocal
  a%ncol = a%nrow
  allocate(a%row_ptr(a%nrow+1),a%col_idx(a%nrow**2),a%val(a%nrow**2),bc%row(0),bc%value(0))
  k = 1
  do c = 0, nc-1
    do node = 1, h%nlocal
      i = c*h%nlocal+node
      a%row_ptr(i) = k
      do d = 0, nc-1
        do other = 1, h%nlocal
          if (sum(abs(xy(:,node)-xy(:,other)))+abs(c-d) > 1) cycle
          j = d*h%nlocal+other
          a%col_idx(k) = j
          a%val(k) = -0.07_real64 * (rank+1)
          if (i == j) a%val(k) = 2.41_real64 + 0.22_real64*rank + 0.03_real64*i
          k = k+1
        end do
      end do
    end do
    call halo_owned(h,MPI_COMM_WORLD,owned(c*h%nlocal+1:(c+1)*h%nlocal),status)
    call require(status == solve_ok,'MPM ownership')
  end do
  a%row_ptr(a%nrow+1) = k
  a%nnz = k-1
  a%col_idx = a%col_idx(:a%nnz)
  a%val = a%val(:a%nnz)

  hp = 1 + nc*(h%ptr-1)
  allocate(hl(nc*size(h%lid)))
  at = 1
  do p = 1, size(h%rank)
    lo = h%ptr(p)
    hi = h%ptr(p+1)-1
    do c = 0, nc-1
      do j = lo, hi
        hl(at) = h%lid(j)+c*h%nlocal
        at = at+1
      end do
    end do
  end do

  call ora_symbolic(plan,a%row_ptr,a%col_idx,h%rank,hp,hl,MPI_COMM_WORLD,owned)
  options%ncomponent = nc
  options%block_size = nc
  options%dof_order = 'component'
  options%debug_hooks = .true.
  b = 1.0_real64
  x = 0.0_real64
  comparisons = 0
  call ppoh_setup(state,a,h,owned,bc,options,MPI_COMM_WORLD,status)
  call require(status == solve_ok,'MPM setup status')
  do step = 1, 2
    call ppoh_solve(state,a,bc,b,x,options,MPI_COMM_WORLD,result,report,observe)
    call require(result%status == solve_ok,'MPM solve status')
    factor = 1.0_real64 + 0.013_real64*(rank+1)
    a%val = a%val*factor
  end do
  call require(comparisons == 2,'expected two assembled snapshots')
  if (rank == 0) print '(a)', 'PASS MPM component: row_ptr, global col_ind and value bits match at both steps'
  call ppoh_destroy(state,MPI_COMM_WORLD,status)
  call MPI_Finalize(ierr)
contains
  subroutine observe(stage, current)
    character(*), intent(in) :: stage
    type(t_ppoh_solver), intent(in) :: current

    if (stage /= 'assembled') return
    ! The observer sees the scaled local input and the ORA output before BC replacement.
    call ora_numeric(plan,current%context%crs%val)
    call require(size(plan%row_ptr) == size(current%matrix%row_ptr),'row_ptr size')
    call require(size(plan%col_ind) == size(current%matrix%col_ind),'column count')
    call require(size(plan%val) == size(current%matrix%val),'value count')
    call require(all(plan%row_ptr == current%matrix%row_ptr),'row_ptr mismatch')
    call require(all(plan%col_ind == current%matrix%col_ind),'global columns mismatch')
    call require(all(transfer(plan%val,0_int64,size(plan%val)) == &
      transfer(current%matrix%val,0_int64,size(plan%val))),'value bits mismatch')
    comparisons = comparisons+1
  end subroutine observe

  subroutine require(ok, message)
    logical, intent(in) :: ok
    character(*), intent(in) :: message

    if (ok) return
    print '(a)', 'FAIL MPM component: '//message
    call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    error stop
  end subroutine require
end program compare_mpm
