! Time ora_symbolic and ora_numeric on a trilinear (u,v,w,p) grid split in x and z.
! Arguments: elements in x, y, z, then ranks in x and z, then optionally 'component' to number the global
! DOFs component by component (no owned_order). The two paths must agree bit for bit.
program bench_ora
  use iso_fortran_env, only: int64, real64, error_unit
  use mpi
  use ora
  implicit none
  integer, parameter :: nc=4, nrepeat=10
  integer, parameter :: width(nc)=[2,2,2,4], comps(4,nc)=reshape([1,4,0,0, 2,4,0,0, 3,4,0,0, 1,2,3,4],[4,nc])
  type(ora_plan) :: general, block
  integer :: ierr, me, np, a, i, j, k, c, d, p, x, y, z, qx, qy, qz, nnode, nz, nh, nb, box(4), other(4), shared(4)
  integer :: cells(3), parts(2), nx
  ! peers and hp are allocatable: ifx 2023-2024 with -fiopenmp read these main-program explicit-shape arrays
  ! as zeros inside the internal procedure measure (host association).
  integer, allocatable :: peers(:), hp(:), node_ptr(:), node_col(:), rp(:), ci(:), hl(:), order(:)
  logical, allocatable :: owned(:)
  real(real64), allocatable :: vals(:)
  character(16) :: arg
  logical :: by_component = .false.

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,me,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  cells = [200,24,120]
  parts = [7,4]
  do a = 1, min(command_argument_count(),5)
    call get_command_argument(a,arg)
    if (a <= 3) read(arg,*) cells(a)
    if (a > 3) read(arg,*) parts(a-3)
  end do
  if (command_argument_count() >= 6) then
    call get_command_argument(6,arg)
    by_component = arg == 'component'
  end if
  call require(product(parts) == np,'rank count must equal the x-z split')

  ! box = first and last node in x, then in z; neighboring boxes share their boundary nodes.
  box = node_box(mod(me,parts(1)),me/parts(1))
  nx = box(2)-box(1)+1
  nnode = nx*(cells(2)+1)*(box(4)-box(3)+1)
  allocate(node_ptr(nnode+1),node_col(27*nnode))
  node_ptr(1) = 1
  k = 0
  i = 0
  do z = box(3), box(4)
    do y = 0, cells(2)
      do x = box(1), box(2)
        ! Keep the tests inside the loops: ifx 2024.0 to 2026.3.0 at -O2 and -O3 drop neighbors when they are loop bounds.
        do qz = z-1, z+1
          if (qz < box(3) .or. qz > box(4)) cycle
          do qy = y-1, y+1
            if (qy < 0 .or. qy > cells(2)) cycle
            do qx = x-1, x+1
              if (qx < box(1) .or. qx > box(2)) cycle
              k = k+1
              node_col(k) = local_id(qx,qy,qz)
            end do
          end do
        end do
        i = i+1
        node_ptr(i+1) = k+1
      end do
    end do
  end do
  nz = k
  call require(nz == (3*nx-2)*(3*cells(2)+1)*(3*(box(4)-box(3))+1),'grid graph has the wrong size')
  allocate(rp(nc*nnode+1),ci(sum(width)*nz),vals(sum(width)*nz))
  rp(1) = 1
  k = 0
  do c = 1, nc
    do i = 1, nnode
      do d = 1, width(c)
        do j = node_ptr(i), node_ptr(i+1)-1
          k = k+1
          ci(k) = node_col(j)+(comps(d,c)-1)*nnode
        end do
      end do
      rp(i+(c-1)*nnode+1) = k+1
    end do
  end do
  vals = [(sin(real(k,real64)+me),k=1,size(ci))]

  allocate(peers(8),hp(9))
  nb = 0
  nh = 0
  hp(1) = 1
  allocate(hl(8*nc*nnode))
  do p = 0, np-1
    if (p == me .or. abs(mod(p,parts(1))-mod(me,parts(1))) > 1 .or. abs(p/parts(1)-me/parts(1)) > 1) cycle
    other = node_box(mod(p,parts(1)),p/parts(1))
    shared = [max(box(1),other(1)),min(box(2),other(2)),max(box(3),other(3)),min(box(4),other(4))]
    nb = nb+1
    peers(nb) = p
    do c = 0, nc-1
      do z = shared(3), shared(4)
        do y = 0, cells(2)
          do x = shared(1), shared(2)
            nh = nh+1
            hl(nh) = local_id(x,y,z)+c*nnode
          end do
        end do
      end do
    end do
    hp(nb+1) = nh+1
  end do

  allocate(owned(nc*nnode))
  call ora_owner_mask(peers(:nb),hp(:nb+1),hl(:nh),me,owned)
  order = pack([((i+c*nnode,c=0,nc-1),i=1,nnode)],[((owned(i+c*nnode),c=0,nc-1),i=1,nnode)])
  if (me == 0) print '(a,3(1x,i0),a,2(1x,i0),a,i0)', 'elements',cells,', x-z split',parts,', local nonzeros on rank 0: ',size(ci)
  if (me == 0) print '(a24,4a12)', '[ms]','mean','max','first mean','first max'
  call measure(general,'general',1)
  call measure(block,'ncomponent=4',nc)

  call require(all(general%row_ptr == block%row_ptr) .and. all(general%col_ind == block%col_ind) .and. &
    all(general%local_to_global == block%local_to_global),'paths give different patterns')
  call require(all(transfer(general%val,0_int64,size(general%val)) == transfer(block%val,0_int64,size(block%val))), &
    'paths give different value bits')
  if (me == 0) print '(a)', 'PASS both paths agree bit for bit'
  call MPI_Finalize(ierr)
contains
  ! Mean over repeats; the first call, which also touches fresh memory, is listed separately.
  subroutine measure(plan, label, ncomponent)
    type(ora_plan), intent(inout) :: plan
    character(*), intent(in) :: label
    integer, intent(in) :: ncomponent
    real(real64) :: symbolic(nrepeat), numeric(nrepeat), start
    integer :: step

    do step = 1, nrepeat
      call MPI_Barrier(MPI_COMM_WORLD,ierr)
      start = MPI_Wtime()
      if (by_component) then
        call ora_symbolic(plan,rp,ci,peers(:nb),hp(:nb+1),hl(:nh),MPI_COMM_WORLD,owned=owned, &
          force_rebuild=.true.,ncomponent=ncomponent)
      else
        call ora_symbolic(plan,rp,ci,peers(:nb),hp(:nb+1),hl(:nh),MPI_COMM_WORLD,owned=owned,owned_order=order, &
          force_rebuild=.true.,ncomponent=ncomponent)
      end if
      symbolic(step) = MPI_Wtime()-start
    end do
    do step = 1, nrepeat
      call MPI_Barrier(MPI_COMM_WORLD,ierr)
      start = MPI_Wtime()
      call ora_numeric(plan,vals)
      numeric(step) = MPI_Wtime()-start
    end do
    call report('symbolic '//label,symbolic)
    call report('numeric '//label,numeric)
    call bits(plan%val,label)
  end subroutine measure

  ! Order-sensitive hash of the value bits, to compare builds and versions.
  subroutine bits(val, label)
    real(real64), intent(in) :: val(:)
    character(*), intent(in) :: label
    integer(int64) :: h, all
    integer :: q

    h = 0
    do q = 1, size(val)
      h = ieor(h*31_int64+q, transfer(val(q),0_int64))
    end do
    call MPI_Reduce(h,all,1,MPI_INTEGER8,MPI_BXOR,0,MPI_COMM_WORLD,ierr)
    if (me == 0) print '(a,z17)', 'value bits hash '//label//': ',all
  end subroutine bits

  subroutine report(label, seconds)
    character(*), intent(in) :: label
    real(real64), intent(in) :: seconds(:)
    real(real64) :: own(2), mean(2), longest(2)

    own = 1000*[sum(seconds(2:))/(size(seconds)-1),seconds(1)]
    call MPI_Reduce(own,mean,2,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
    call MPI_Reduce(own,longest,2,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
    if (me == 0) print '(a24,4f12.2)', label,mean(1)/np,longest(1),mean(2)/np,longest(2)
  end subroutine report

  pure function node_box(px, pz) result(limits)
    integer, intent(in) :: px, pz
    integer :: limits(4)

    limits = [px*cells(1)/parts(1),(px+1)*cells(1)/parts(1),pz*cells(3)/parts(2),(pz+1)*cells(3)/parts(2)]
  end function node_box

  pure integer function local_id(gx, gy, gz)
    integer, intent(in) :: gx, gy, gz

    local_id = gx-box(1)+1 + nx*(gy+(cells(2)+1)*(gz-box(3)))
  end function local_id

  subroutine require(condition, message)
    logical, intent(in) :: condition
    character(*), intent(in) :: message

    if (condition) return
    write(error_unit,'(a)') 'FAIL '//message
    call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    error stop
  end subroutine require
end program bench_ora
