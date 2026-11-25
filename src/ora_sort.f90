! Hoare partition and median-of-three pivot from MPM's linsolve_sort.
module ora_sort
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: sort_columns, find_column
contains
  recursive subroutine sort_columns(cols)
    integer(int64), intent(inout) :: cols(:)
    integer(int64) :: a, b, c, pivot, tmp
    integer :: n, i, j

    n = size(cols)
    if (n < 2) return
    a = cols(1)
    b = cols(1+(n-1)/2)
    c = cols(n)
    pivot = max(min(a,b), min(max(a,b),c))
    i = 1
    j = n
    do
      do while (cols(i) < pivot)
        i = i + 1
      end do
      do while (cols(j) > pivot)
        j = j - 1
      end do
      if (i >= j) exit
      tmp = cols(i)
      cols(i) = cols(j)
      cols(j) = tmp
      i = i + 1
      j = j - 1
    end do
    call sort_columns(cols(:j))
    call sort_columns(cols(j+1:))
  end subroutine sort_columns

  ! Position of key in sorted unique cols; key must be present.
  pure integer function find_column(cols, key) result(lo)
    integer(int64), intent(in) :: cols(:), key
    integer :: hi, mid

    lo = 1
    hi = size(cols)
    do while (lo < hi)
      mid = lo + (hi-lo)/2
      if (cols(mid) < key) then
        lo = mid + 1
      else
        hi = mid
      end if
    end do
  end function find_column
end module ora_sort
