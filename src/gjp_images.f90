! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief How coarray images divide a rule and put it together again.
module gjp_images
use gjp_types, only: dp
implicit none
private
public :: caf_root_owner, caf_owns_index, caf_share

contains

!> Image that owns 1-based index `i` under round-robin striding (1..nimg).
pure integer function caf_root_owner(i, nimg) result(owner)
    integer, intent(in) :: i, nimg
    if (nimg <= 1) then
        owner = 1
    else
        owner = mod(i - 1, nimg) + 1
    end if
end function caf_root_owner

!> True if image `me` owns index `i`.
pure logical function caf_owns_index(i, me, nimg) result(owns)
    integer, intent(in) :: i, me, nimg
    owns = (caf_root_owner(i, nimg) == me)
end function caf_owns_index

!> Give every image the entries the others computed.
!>
!> Each entry is zero except on its owner, so the collective sum is the owner's
!> value without a rounding error, and all images end up with the same bits.
!>
!> @param[in] n Number of elements of each array, whatever its rank
!> @param[inout] x Entries of this image, zero elsewhere. All entries afterwards
!> @param[inout] wts A second array that is shared in the same way
!> @param[inout] ok true afterwards only if it was true on every image
subroutine caf_share(n, x, wts, ok)
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n), wts(n)
    logical, intent(inout) :: ok
    integer :: failed
    failed = merge(0, 1, ok)
    call co_sum(failed)
    call co_sum(x)
    call co_sum(wts)
    ok = failed == 0
end subroutine caf_share

end module gjp_images
