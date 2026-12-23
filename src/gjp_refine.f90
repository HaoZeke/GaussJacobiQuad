! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief One Gauss-Jacobi node and its weight from an estimate of the node.
!!
!! @details Newton's method on the monic recurrence in double-double. The sign
!! changes of the recurrence values number the zero, so the node that comes out
!! is the one that was asked for: a rule made of refined nodes has none missing
!! and none twice. The weight is M / ((1-x)(1+x) P_n'(x)**2) at the zero and not
!! at the rounded node, with the norm M of the recurrence.
!!
!! Next to an end with a negative exponent 1 - x is too small for the
!! recurrence. That node comes from the hypergeometric series of gjp_gst.
module gjp_refine
use gjp_types, only: dp
use gjp_dd, only: dd_t, dd, jacobi_recurrence, jacobi_norm, jacobi_eval, jacobi_slope, &
                  jacobi_max_parameter, operator(+), operator(-), operator(*), operator(/)
use gjp_gst, only: gauss_jacobi_gst, outermost
use gjp_images, only: caf_share
implicit none
private
public :: refine_t, refine_setup, refine_node, complete_rule

!> What every node of one rule shares.
type :: refine_t
    integer :: n
    type(dd_t) :: a, b
    type(dd_t), allocatable :: al(:), be(:) ! monic recurrence
    type(dd_t) :: norm ! the norm is norm * 2**enorm
    integer :: enorm
end type refine_t

contains

!> Recurrence and norm of the polynomial for refine_node.
!>
!> @param[in] npts Number of nodes of the rule.
!> @param[in] alpha Exponent of 1-x.
!> @param[in] beta Exponent of 1+x.
!> @param[out] rule What refine_node takes.
!> @param[out] ok false when a parameter is above jacobi_max_parameter or the
!>             zeroth moment is above 2**(2**30).
subroutine refine_setup(npts, alpha, beta, rule, ok)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    type(refine_t), intent(out) :: rule
    logical, intent(out) :: ok
    ok = max(alpha, beta) <= jacobi_max_parameter
    if (.not. ok) return
    rule%n = npts
    rule%a = dd(alpha)
    rule%b = dd(beta)
    allocate (rule%al(0:npts - 1), rule%be(npts))
    call jacobi_recurrence(npts, rule%a, rule%b, rule%al, rule%be)
    call jacobi_norm(npts, rule%a, rule%b, rule%be, rule%norm, rule%enorm, ok)
end subroutine refine_setup

!> Node i, counted from -1, and its weight w * 2**e.
!>
!> @param[in] rule From refine_setup.
!> @param[in] i Number of the node.
!> @param[inout] x An estimate on entry, the node on return.
!> @param[out] w Weight without its power of two.
!> @param[out] e That power.
!> @param[out] ok false when the iteration does not converge or ends at another
!>             zero.
subroutine refine_node(rule, i, x, w, e, ok)
    type(refine_t), intent(in) :: rule
    integer, intent(in) :: i
    type(dd_t), intent(inout) :: x
    real(dp), intent(out) :: w
    integer, intent(out) :: e
    logical, intent(out) :: ok
    integer, parameter :: max_iter = 10
    real(dp), parameter :: tol = 1.0e-18_dp
    type(dd_t) :: p, pm, d, om
    real(dp) :: s, c, curv, lam
    integer :: it, above

    if (i == rule%n .and. rule%a%hi < 0.0_dp) then
        call end_node(rule, rule%a, x, w, e, ok)
        return
    end if
    if (i == 1 .and. rule%b%hi < 0.0_dp) then
        call end_node(rule, rule%b, x, w, e, ok)
        x = -x
        return
    end if

    lam = real(rule%n, dp) * (real(rule%n, dp) + 1.0_dp + (rule%a%hi + rule%b%hi))
    ok = .false.
    do it = 1, max_iter
        ! NaN fails this test as well.
        if (.not. abs(x%hi) < 1.0_dp) return
        om = (1.0_dp - x) * (1.0_dp + x)
        call jacobi_eval(rule%n, rule%al, rule%be, x, p, pm, e, above)
        d = jacobi_slope(rule%n, rule%a, rule%b, rule%be, x, om, p, pm)
        p = -(p / d)
        s = p%hi
        ! P_n''/P_n' is c + curv s. A Newton step therefore leaves c s**2 / 2 and
        ! terms in curv s**3, and P_n' grows by the factor 1 + c s along it.
        c = ((rule%a%hi + rule%b%hi + 2.0_dp) * x%hi + (rule%a%hi - rule%b%hi)) / om%hi
        curv = lam / om%hi
        x = x + p
        if (max(curv * s * s, (c * s)**2) <= tol .and. &
            abs(c) * s * s + curv * abs(s)**3 <= tol * abs(x%hi)) then
            ! above counts the zeros right of the iterate, which has the zero on
            ! its right when s > 0.
            ok = above == rule%n - i + merge(1, 0, s > 0.0_dp)
            exit
        end if
    end do
    if (.not. ok) return
    om = (1.0_dp - x) * (1.0_dp + x)
    d = d + d%hi * (c * s)
    d = rule%norm / (om * (d * d))
    w = d%hi
    e = rule%enorm - 2 * e
end subroutine refine_node

!> The node nearest to +1 when its exponent a is negative, seen from +1.
subroutine end_node(rule, a, x, w, e, ok)
    type(refine_t), intent(in) :: rule
    type(dd_t), intent(in) :: a
    type(dd_t), intent(out) :: x
    real(dp), intent(out) :: w
    integer, intent(out) :: e
    logical, intent(out) :: ok
    type(dd_t) :: q, d
    call outermost(rule%n, a, rule%a + rule%b, q, d, e, ok)
    if (.not. ok) return
    d = rule%norm / ((q * (2.0_dp - q)) * (d * d))
    x = 1.0_dp - q
    w = d%hi
    e = rule%enorm - 2 * e
end subroutine end_node

!> Finish a rule of which this image has computed its share of the nodes first
!> to npts and left the others zero.
!>
!> The nodes below first are mirror images. When a node failed on any image the
!> whole rule is computed again with gauss_jacobi_gst.
subroutine complete_rule(npts, alpha, beta, first, nimg, ok, x, wts, ierr)
    integer, intent(in) :: npts, first, nimg
    real(dp), intent(in) :: alpha, beta
    logical, intent(inout) :: ok
    real(dp), intent(inout) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    integer :: k
    if (nimg > 1) call caf_share(npts, x, wts, ok)
    if (.not. ok) then
        call gauss_jacobi_gst(npts, alpha, beta, x, wts, ierr)
        return
    end if
    do k = 1, first - 1
        x(k) = -x(npts + 1 - k)
        wts(k) = wts(npts + 1 - k)
    end do
    if (present(ierr)) ierr = 0
end subroutine complete_rule

end module gjp_refine
