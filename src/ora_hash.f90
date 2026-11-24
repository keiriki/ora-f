! Mixed linear probing from MPM's linsolve_hash, with int64 keys.
module ora_hash
  use iso_fortran_env, only: int64
  implicit none
  private
  public :: hash_slot
contains
  pure integer function hash_slot(keys, key) result(slot)
    integer(int64), intent(in) :: keys(:), key
    integer(int64), parameter :: mask=int(z'FFFFFFFF',int64), multiplier=int(z'45D9F3B',int64)
    integer(int64) :: mixed, high

    ! Mix both halves while keeping the products in signed int64 range.
    high = shiftr(key,32)
    high = iand(ieor(high,shiftr(high,16))*multiplier,mask)
    mixed = ieor(iand(key,mask),high)
    mixed = iand(ieor(mixed,shiftr(mixed,16))*multiplier,mask)
    mixed = iand(ieor(mixed,shiftr(mixed,16))*multiplier,mask)
    mixed = ieor(mixed,shiftr(mixed,16))
    slot = int(modulo(mixed,int(size(keys),int64))) + 1
    do while (keys(slot) /= 0_int64 .and. keys(slot) /= key)
      slot = slot + 1
      if (slot > size(keys)) slot = 1
    end do
  end function hash_slot
end module ora_hash
