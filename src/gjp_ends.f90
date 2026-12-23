! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief Gauss, Radau and Lobatto rules for the Jacobi weight.
!!
!! @details A rule with fixed nodes at one or both ends has the zeros of the
!! Jacobi polynomial with that exponent raised by one as free nodes. Their
!! weights are the Gauss weights over 1 - x or 1 + x, and the weight of a fixed
!! node is a ratio of gamma functions (Gautschi 2000,
!! doi:10.1016/S0378-4754(00)00179-8 and doi:10.1023/A:1016689830453).
!!
!! Next to the nodes and weights the rule has 1 - x and 1 + x, which the
!! rounded node cannot give near an end, the logarithm of the weights, which
!! neither overflows nor underflows, and the barycentric weights of the
!! interpolant through the nodes. The last ones follow from the quadrature
!! weights without differences of nodes (Wang, Huybrechs and Vandewalle,
!! Math. Comp. 83, 2014, doi:10.1090/S0025-5718-2014-02821-4).
module gjp_ends
use gjp_types, only: dp, GJP_ERR_BOUNDS
use gjp_dd, only: dd_t, dd, dd_zero, dd_one, dd_ln2, two_prod, jacobi_end_weight, &
                  jacobi_max_parameter, operator(+), operator(/)
use gjp_gst, only: gst_rule
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
private
public :: gauss_jacobi_ends, gauss_radau_rule

! Which ends of [-1, 1] are nodes.
integer, parameter, public :: GJP_ENDS_NONE = 0 !< Gauss
integer, parameter, public :: GJP_ENDS_LEFT = 1 !< Radau with the node -1
integer, parameter, public :: GJP_ENDS_RIGHT = 2 !< Radau with the node +1
integer, parameter, public :: GJP_ENDS_BOTH = 3 !< Lobatto
!> Status for an ends argument that is none of these.
integer, parameter, public :: GJP_ERR_ENDS = 8

contains

!> Rule for the weight (1-x)**alpha (1+x)**beta with the chosen ends as nodes.
!>
!> @param npts Number of nodes, the fixed ones included. At least 1, and at
!>        least 2 for GJP_ENDS_BOTH.
!> @param alpha Exponent of 1-x. Finite, above -1 and at most 1e60.
!> @param beta Exponent of 1+x. The same limits.
!> @param ends One of the GJP_ENDS_* values.
!> @param ierr 0 on success, 1 for npts, 2 for alpha, 3 for beta, 8 for ends. 7
!>        when a parameter is above 1e60, when the zeroth moment is above
!>        2**(2**30), when the iteration fails, or when wts is present and a
!>        weight overflows. The arrays are then undefined.
!> @param x Nodes in ascending order.
!> @param wts Weights.
!> @param one_minus_x 1 - x to full relative accuracy.
!> @param one_plus_x 1 + x to full relative accuracy.
!> @param log_wts Natural logarithm of the weights.
!> @param bary_wts Barycentric weights. Their signs alternate, the last one is
!>        positive, and the largest magnitude is 1.
subroutine gauss_jacobi_ends(npts, alpha, beta, ends, ierr, x, wts, one_minus_x, one_plus_x, &
                             log_wts, bary_wts)
    integer, intent(in) :: npts, ends
    real(dp), intent(in) :: alpha, beta
    integer, intent(out) :: ierr
    real(dp), intent(out), optional :: x(npts), wts(npts)
    real(dp), intent(out), optional :: one_minus_x(npts), one_plus_x(npts)
    real(dp), intent(out), optional :: log_wts(npts), bary_wts(npts)
    type(dd_t), allocatable :: xx(:), q(:), r(:), w(:)
    integer, allocatable :: e(:)
    type(dd_t) :: a, b
    integer :: left, right, free, i
    logical :: ok

    ierr = 0
    if (ends < GJP_ENDS_NONE .or. ends > GJP_ENDS_BOTH) then
        ierr = GJP_ERR_ENDS
    else if (npts < 1 .or. (npts < 2 .and. ends == GJP_ENDS_BOTH)) then
        ierr = 1
    else if (.not. ieee_is_finite(alpha) .or. .not. alpha > -1.0_dp) then
        ierr = 2
    else if (.not. ieee_is_finite(beta) .or. .not. beta > -1.0_dp) then
        ierr = 3
    else if (max(alpha, beta) > jacobi_max_parameter) then
        ierr = int(GJP_ERR_BOUNDS)
    end if
    if (ierr /= 0) return

    left = merge(1, 0, btest(ends, 0))
    right = merge(1, 0, btest(ends, 1))
    free = npts - left - right
    a = dd(alpha)
    b = dd(beta)
    allocate (xx(npts), q(npts), r(npts), w(npts), e(npts))
    if (free > 0) then
        call gst_rule(free, a + real(right, dp), b + real(left, dp), xx(left + 1:left + free), &
                      q(left + 1:left + free), r(left + 1:left + free), &
                      w(left + 1:left + free), e(left + 1:left + free), ok)
        if (.not. ok) then
            ierr = int(GJP_ERR_BOUNDS)
            return
        end if
        do i = left + 1, left + free
            if (left == 1) w(i) = w(i) / r(i)
            if (right == 1) w(i) = w(i) / q(i)
        end do
    end if
    if (left == 1) then
        xx(1) = dd(-1.0_dp)
        q(1) = dd(2.0_dp)
        r(1) = dd_zero
        call jacobi_end_weight(free, a, b, right, w(1), e(1), ok)
        if (.not. ok) ierr = int(GJP_ERR_BOUNDS)
    end if
    if (right == 1) then
        xx(npts) = dd_one
        q(npts) = dd_zero
        r(npts) = dd(2.0_dp)
        call jacobi_end_weight(free, b, a, left, w(npts), e(npts), ok)
        if (.not. ok) ierr = int(GJP_ERR_BOUNDS)
    end if
    if (ierr /= 0) return

    if (present(x)) x = xx%hi
    if (present(one_minus_x)) one_minus_x = q%hi
    if (present(one_plus_x)) one_plus_x = r%hi
    if (present(log_wts)) log_wts = log_scaled(w, e)
    if (present(wts)) then
        wts = scale(w%hi, e)
        if (.not. all(ieee_is_finite(wts))) ierr = int(GJP_ERR_BOUNDS)
    end if
    if (present(bary_wts)) then
        ! The square of a barycentric weight is w (1-x)**(1-right) (1+x)**(1-left),
        ! and a fixed node has the factor 1 + exponent as well.
        if (right == 0) w%hi = w%hi * q%hi
        if (left == 0) w%hi = w%hi * r%hi
        if (left == 1) w(1)%hi = w(1)%hi * (1.0_dp + beta)
        if (right == 1) w(npts)%hi = w(npts)%hi * (1.0_dp + alpha)
        call alternating_roots(npts, w%hi, e, bary_wts)
    end if
end subroutine gauss_jacobi_ends

!> Gauss-Radau rule: the Jacobi weight with one end of [-1, 1] as a node.
!>
!> Exact for polynomials of degree at most 2 npts - 2.
!>
!> @param npts Number of nodes, the fixed one included. Must be positive.
!> @param alpha Exponent of 1-x.
!> @param beta Exponent of 1+x.
!> @param fixed_end A negative value fixes -1, a positive one fixes +1.
!> @param x Nodes in ascending order.
!> @param wts Weights.
!> @param ierr Status as in gauss_jacobi_ends. If absent, a failure stops the
!>        program.
subroutine gauss_radau_rule(npts, alpha, beta, fixed_end, x, wts, ierr)
    integer, intent(in) :: npts, fixed_end
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    integer :: ends, st

    ends = -1
    if (fixed_end < 0) ends = GJP_ENDS_LEFT
    if (fixed_end > 0) ends = GJP_ENDS_RIGHT
    call gauss_jacobi_ends(npts, alpha, beta, ends, st, x=x, wts=wts)
    if (present(ierr)) then
        ierr = st
    else if (st /= 0) then
        error stop "gauss_radau_rule: invalid argument or non-finite weight"
    end if
end subroutine gauss_radau_rule

!> log(w * 2**e) with an absolute error of about one ulp of the larger of 1 and
!> the result.
elemental real(dp) function log_scaled(w, e) result(y)
    type(dd_t), intent(in) :: w
    integer, intent(in) :: e
    real(dp) :: m, p, err, rk
    integer :: k
    k = exponent(w%hi)
    m = fraction(w%hi)
    if (m < 0.70710678118654752_dp) then
        m = 2.0_dp * m
        k = k - 1
    end if
    rk = real(e, dp) + real(k, dp)
    call two_prod(rk, dd_ln2%hi, p, err)
    y = p + (log(m) + (err + rk * dd_ln2%lo + w%lo / w%hi))
end function log_scaled

!> (-1)**(n-i) sqrt(v(i) * 2**e(i)) over the largest of the roots.
pure subroutine alternating_roots(n, v, e, u)
    integer, intent(in) :: n, e(n)
    real(dp), intent(in) :: v(n)
    real(dp), intent(out) :: u(n)
    integer, allocatable :: half(:)
    integer :: i, k, top
    real(dp) :: m
    allocate (half(n))
    do i = 1, n
        k = e(i) + exponent(v(i))
        m = fraction(v(i))
        if (modulo(k, 2) == 1) then
            m = 0.5_dp * m
            k = k + 1
        end if
        half(i) = k / 2
        u(i) = sqrt(m)
        if (modulo(n - i, 2) == 1) u(i) = -u(i)
    end do
    top = maxval(half)
    u = scale(u, half - top)
    u = u / maxval(abs(u))
end subroutine alternating_roots

end module gjp_ends
