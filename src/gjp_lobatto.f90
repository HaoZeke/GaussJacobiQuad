! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Gauss-Lobatto nodes and weights on [-1, 1].
!>
!> The rule integrates polynomials of degree <= 2*npts - 3 against the Jacobi
!> weight, which is the Legendre weight unless alpha or beta is given. Its
!> interior nodes are the Gauss-Jacobi nodes for alpha + 1 and beta + 1.
module gjp_lobatto
use gjp_types, only: dp, GJP_ERR_BOUNDS
use gjp_dd, only: dd_t, dd, jacobi_end_weight
use gjp_ends, only: gauss_jacobi_ends, GJP_ENDS_BOTH
use gjp_methods, only: run_method, finite_status, GJP_ERR_METHOD, GJP_ERR_BOGAERT_AB
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
private
public :: gauss_lobatto_rule, gauss_lobatto

contains

!> n-point Gauss-Lobatto rule on [-1, 1].
!>
!> The default method rounds nodes and weights from double-double values. A
!> named method supplies the interior Gauss-Jacobi rule in binary64, and the
!> division of its weights by 1 - x**2 then adds the rounding error of the node,
!> which is about npts**2 ulp for the nodes next to the ends.
!>
!> @param npts Number of nodes. Must be >= 2.
!> @param x Nodes in ascending order, length npts. Endpoints are -1 and 1.
!> @param wts Weights, length npts. Their sum is the zeroth moment, 2 for the
!>        Legendre weight.
!> @param method Optional. Names match gauss_jacobi_rule, including *_caf.
!>        Absent, blank, "auto" and "gst" select gauss_jacobi_ends. bogaert is
!>        rejected because the interior rule has nonzero parameters.
!> @param ierr Optional status. 0 on success, 1 when npts < 2, 2 for alpha, 3 for
!>        beta, 4 for an unknown method, 5 for bogaert, 7 when the kernel fails or
!>        a node or weight is not finite. If absent, a failure stops the program.
!> @param alpha Optional exponent of 1-x, 0 if absent. Finite and above -1.
!> @param beta Optional exponent of 1+x, with the same rules.
subroutine gauss_lobatto_rule(npts, x, wts, method, ierr, alpha, beta)
    integer, intent(in) :: npts
    real(dp), intent(out) :: x(npts), wts(npts)
    character(len=*), intent(in), optional :: method
    integer, intent(out), optional :: ierr
    real(dp), intent(in), optional :: alpha, beta
    character(len=:), allocatable :: name
    real(dp) :: a, b
    integer :: st

    a = 0.0_dp
    b = 0.0_dp
    if (present(alpha)) a = alpha
    if (present(beta)) b = beta
    name = ""
    if (present(method)) name = trim(method)

    if (name == "" .or. name == "auto" .or. name == "gst") then
        call gauss_jacobi_ends(npts, a, b, GJP_ENDS_BOTH, st, x=x, wts=wts)
    else if (npts < 2) then
        st = 1
    else if (.not. ieee_is_finite(a) .or. a <= -1.0_dp) then
        st = 2
    else if (.not. ieee_is_finite(b) .or. b <= -1.0_dp) then
        st = 3
    else
        call lobatto_from_gauss(npts, a, b, name, x, wts, st)
    end if
    if (present(ierr)) then
        ierr = st
        return
    end if

    select case (st)
    case (0)
        return
    case (1)
        error stop "Number of Lobatto points must be at least 2"
    case (2)
        error stop "alpha must be greater than -1"
    case (3)
        error stop "beta must be greater than -1"
    case (GJP_ERR_METHOD)
        error stop "Unknown Lobatto method"
    case (GJP_ERR_BOGAERT_AB)
        error stop "bogaert requires alpha=beta=0"
    case default
        error stop "Lobatto rule failed or has a non-finite node or weight"
    end select
end subroutine gauss_lobatto_rule

!> The same routine under a shorter name.
subroutine gauss_lobatto(npts, x, wts, method, ierr, alpha, beta)
    integer, intent(in) :: npts
    real(dp), intent(out) :: x(npts), wts(npts)
    character(len=*), intent(in), optional :: method
    integer, intent(out), optional :: ierr
    real(dp), intent(in), optional :: alpha, beta

    call gauss_lobatto_rule(npts, x, wts, method, ierr, alpha, beta)
end subroutine gauss_lobatto

!> Lobatto rule from the interior Gauss-Jacobi rule of a named method.
subroutine lobatto_from_gauss(npts, a, b, method, x, wts, status)
    integer, intent(in) :: npts
    real(dp), intent(in) :: a, b
    character(len=*), intent(in) :: method
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out) :: status
    real(dp), allocatable :: xg(:), wg(:)
    type(dd_t) :: m
    integer :: free, k, e
    logical :: ok_left, ok_right

    free = npts - 2
    ! The two-node rule has no interior. One node is computed all the same, which
    ! checks the name.
    allocate (xg(max(free, 1)), wg(max(free, 1)))
    call run_method(method, size(xg), a + 1.0_dp, b + 1.0_dp, xg, wg, status)
    if (status /= 0) return

    x(1) = -1.0_dp
    x(npts) = 1.0_dp
    call jacobi_end_weight(free, dd(a), dd(b), 1, m, e, ok_left)
    wts(1) = scale(m%hi, e)
    call jacobi_end_weight(free, dd(b), dd(a), 1, m, e, ok_right)
    wts(npts) = scale(m%hi, e)
    if (.not. (ok_left .and. ok_right)) then
        status = int(GJP_ERR_BOUNDS)
        return
    end if
    do k = 1, free
        x(k + 1) = xg(k)
        wts(k + 1) = wg(k) / ((1.0_dp - xg(k)) * (1.0_dp + xg(k)))
    end do

    ! The matrix methods do not return an exactly symmetric rule.
    if (abs(a - b) <= 0.0_dp) then
        do k = 2, (npts + 1) / 2
            x(k) = 0.5_dp * (x(k) - x(npts + 1 - k))
            x(npts + 1 - k) = -x(k)
            wts(k) = 0.5_dp * (wts(k) + wts(npts + 1 - k))
            wts(npts + 1 - k) = wts(k)
        end do
        if (modulo(npts, 2) == 1) x((npts + 1) / 2) = 0.0_dp
    end if
    status = finite_status(x, wts)
end subroutine lobatto_from_gauss

end module gjp_lobatto
