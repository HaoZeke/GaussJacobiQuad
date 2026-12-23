! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Glaser-Liu-Rokhlin (GLR) O(n) root finding via Jacobi ODE Taylor marching.
!>
!> Structure (Glaser, Liu, Rokhlin, SIAM J. Sci. Comput. 2007):
!>   - Start from the zero in the middle of the range that is marched.
!>   - March outward in both directions in O(M) FLOPs per root (M = 30 Taylor
!>     terms). The Taylor coefficients follow from the Jacobi differential
!>     equation, the first estimate of a step from a short RK2 integration of
!>     the Prufer phase, and the weight from the change of P_n' along the step.
!>   - A step the series does not resolve, which happens next to the ends and at
!>     a zero next to x = 0, is replaced by an O(n) search with gjp_refine.
!>   - Short-circuit by symmetry when alpha == beta.
!>
!> The march is binary64. The position is a double-double sum of the steps, so
!> the nodes do not collect rounding errors and 1 - |x| stays accurate, but the
!> weights do. Up to n = 256 every node goes through gjp_refine afterwards. Above
!> that only the sixteen next to each end do, where the relative error of the
!> marched weights is largest. gauss_jacobi_gst has no such loss.
!>
!> The refinement numbers the zeros at both ends of the range, and the nodes
!> between them have to ascend, so none is missing. A failure sends the rule to
!> gauss_jacobi_gst.
!>
!> Multi-image =glr_caf=: every image marches over a range of its own.
!> DOI: 10.1137/06067016x (Glaser-Liu-Rokhlin 2007);
!> see docs/refs.bib key glaserFastAlgorithmCalculation2007
module gjp_glr
use gjp_types, only: dp
use gjp_constants, only: pi
use gjp_dd, only: dd_t, dd, operator(+), operator(-)
use gjp_gst, only: jacobi_omega
use gjp_rec, only: rec_estimates
use gjp_refine, only: refine_t, refine_setup, refine_node, complete_rule
use, intrinsic :: iso_fortran_env, only: int64
implicit none

private
public :: gauss_jacobi_glr, gauss_jacobi_glr_caf

integer, parameter :: taylor_ord = 30
integer, parameter :: glr_refine_all = 256
integer, parameter :: glr_refine_edge = 16

integer :: glr_m_idx
real(dp), parameter :: inv_m12(0:taylor_ord - 2) = &
                       [(1.0_dp / real((glr_m_idx + 2) * (glr_m_idx + 1), dp), glr_m_idx=0, taylor_ord - 2)]

!> What a step needs to know about the polynomial.
type :: march_t
    real(dp) :: ab, amb, lam ! alpha + beta, alpha - beta, n (n + alpha + beta + 1)
    real(dp) :: centre, peak, curv ! constants of jacobi_omega
end type march_t

contains

!> Gauss-Jacobi nodes and weights by the Taylor march.
!>
!> @param[in] npts Number of nodes. Must be positive.
!> @param[in] alpha Exponent of 1-x, above -1.
!> @param[in] beta Exponent of 1+x, above -1.
!> @param[out] x Nodes, ascending.
!> @param[out] wts Weights.
!> @param[out] ierr 0, or 7 for the cases gauss_jacobi_gst refuses. Without it
!>             those stop the program.
subroutine gauss_jacobi_glr(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    if (npts <= 0) error stop "glr: npts must be positive"
    if (alpha <= -1.0_dp .or. beta <= -1.0_dp) error stop "glr: alpha,beta > -1"
    call glr_rule(npts, alpha, beta, 1, 1, x, wts, ierr)
end subroutine gauss_jacobi_glr

!> CAF: every image marches over its own range of nodes.
subroutine gauss_jacobi_glr_caf(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    if (npts <= 0) error stop "glr_caf: npts must be positive"
    if (alpha <= -1.0_dp .or. beta <= -1.0_dp) error stop "glr_caf: alpha,beta > -1"
    call glr_rule(npts, alpha, beta, this_image(), num_images(), x, wts, ierr)
end subroutine gauss_jacobi_glr_caf

!> The range of image me, and the exchange with the others.
subroutine glr_rule(npts, alpha, beta, me, nimg, x, wts, ierr)
    integer, intent(in) :: npts, me, nimg
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    type(refine_t) :: rule
    integer(int64) :: nodes
    integer :: first, lo, hi
    logical :: ok

    x = 0.0_dp
    wts = 0.0_dp
    first = merge(npts / 2 + 1, 1, alpha == beta)
    nodes = npts - first + 1
    lo = first + int((me - 1) * nodes / nimg)
    hi = first + int(me * nodes / nimg) - 1
    ok = npts > 1
    if (ok) call refine_setup(npts, alpha, beta, rule, ok)
    if (ok .and. lo <= hi) call glr_range(rule, alpha, beta, lo, hi, x, wts, ok)
    call complete_rule(npts, alpha, beta, first, nimg, ok, x, wts, ierr)
end subroutine glr_rule

!> Nodes lo to hi and their weights.
subroutine glr_range(rule, alpha, beta, lo, hi, x, wts, ok)
    type(refine_t), intent(in) :: rule
    real(dp), intent(in) :: alpha, beta
    integer, intent(in) :: lo, hi
    real(dp), intent(inout) :: x(:), wts(:)
    logical, intent(out) :: ok
    type(march_t) :: march
    type(dd_t) :: at, start
    real(dp) :: w, w_start, h, slope, om
    integer :: e, e_start, k, k0, dir

    march%ab = alpha + beta
    march%amb = alpha - beta
    march%lam = real(rule%n, dp) * (real(rule%n, dp) + march%ab + 1.0_dp)
    call jacobi_omega(rule%n, rule%a, rule%b, march%centre, march%peak, march%curv)

    k0 = lo + (hi - lo) / 2
    call locate(rule, alpha, beta, k0, start, w_start, e_start, ok)
    if (.not. ok) return
    x(k0) = start%hi
    wts(k0) = scale(w_start, e_start)
    do dir = 1, -1, -2
        at = start
        w = w_start
        e = e_start
        om = one_minus_square(at)
        do k = k0 + dir, merge(hi, lo, dir == 1), dir
            call glr_taylor_step(march, at, dir, h, slope, ok)
            if (ok) then
                at = at + h
                w = w * (om / one_minus_square(at)) / (slope * slope)
                e = e + exponent(w)
                w = fraction(w)
            else
                call locate(rule, alpha, beta, k, at, w, e, ok)
                if (.not. ok) return
            end if
            om = one_minus_square(at)
            x(k) = at%hi
            wts(k) = scale(w, e)
        end do
    end do

    do k = lo, hi
        if (rule%n > glr_refine_all .and. k > glr_refine_edge .and. &
            k <= rule%n - glr_refine_edge .and. k /= lo .and. k /= hi) cycle
        at = dd(x(k))
        call refine_node(rule, k, at, w, e, ok)
        if (.not. ok) return
        x(k) = at%hi
        wts(k) = scale(w, e)
    end do
    ok = all(x(lo + 1:hi) > x(lo:hi - 1))
end subroutine glr_range

!> Node k without a neighbour to start from.
subroutine locate(rule, alpha, beta, k, x, w, e, ok)
    type(refine_t), intent(in) :: rule
    real(dp), intent(in) :: alpha, beta
    integer, intent(in) :: k
    type(dd_t), intent(out) :: x
    real(dp), intent(out) :: w
    integer, intent(out) :: e
    logical, intent(out) :: ok
    real(dp) :: est(1)
    call rec_estimates(rule%n, alpha, beta, [k], est)
    x = dd(est(1))
    call refine_node(rule, k, x, w, e, ok)
end subroutine locate

pure real(dp) function one_minus_square(x) result(om)
    type(dd_t), intent(in) :: x
    type(dd_t) :: q, r
    q = 1.0_dp - x
    r = 1.0_dp + x
    om = q%hi * r%hi
end function one_minus_square

!> Distance h from the zero x0 to the next one in the direction dir, and the
!> ratio of P_n' there to P_n' at x0.
!>
!> The Taylor terms carry the powers of the first estimate of the step, so none
!> of them overflows at any n.
pure subroutine glr_taylor_step(march, x0, dir, h, slope, ok)
    type(march_t), intent(in) :: march
    type(dd_t), intent(in) :: x0
    integer, intent(in) :: dir
    real(dp), intent(out) :: h, slope
    logical, intent(out) :: ok
    type(dd_t) :: q, r
    real(dp) :: t(0:taylor_ord)
    real(dp) :: dist, g, f, lin, dlin, rm, s, ds, u, up, upp, curved, size, tail
    integer :: m, it

    ok = .false.
    slope = 0.0_dp
    q = 1.0_dp - x0
    r = 1.0_dp + x0
    dist = min(q%hi, r%hi)
    h = phase_step(march, x0%hi, dir)
    if (.not. (abs(h) <= 0.55_dp * dist .and. h * real(dir, dp) > 0.0_dp)) return

    ! u(s) = P_n(x0 + h s) / (h P_n'(x0)), so u(0) = 0 and u'(0) = 1.
    g = h / (q%hi * r%hi)
    f = g * h
    lin = ((march%ab + 2.0_dp) * x0%hi + march%amb) * g
    dlin = 2.0_dp * x0%hi * g
    t(0) = 0.0_dp
    t(1) = 1.0_dp
    do m = 0, taylor_ord - 2
        rm = real(m, dp)
        t(m + 2) = inv_m12(m) * ((rm + 1.0_dp) * lin * t(m + 1) &
                                 + f * (rm * (rm + march%ab + 1.0_dp) - march%lam) * t(m))
        lin = lin + dlin
    end do

    s = 1.0_dp
    do it = 1, 8
        u = t(taylor_ord)
        up = 0.0_dp
        upp = 0.0_dp
        do m = taylor_ord - 1, 0, -1
            upp = upp * s + up
            up = up * s + u
            u = u * s + t(m)
        end do
        ds = -u / up
        curved = 1.0_dp + ds * (upp / up)
        if (abs(curved) > 0.25_dp) ds = ds / curved
        s = s + ds
        if (.not. (s > 0.0_dp .and. s < 1.8_dp .and. abs(h) * s <= 0.65_dp * dist)) return
        if (abs(ds) <= 1.0e-9_dp * s) exit
    end do

    u = t(taylor_ord)
    up = 0.0_dp
    size = abs(u)
    do m = taylor_ord - 1, 0, -1
        up = up * s + u
        u = u * s + t(m)
        size = size * s + abs(t(m))
    end do
    tail = abs(t(taylor_ord)) * s**taylor_ord + abs(t(taylor_ord - 1)) * s**(taylor_ord - 1)

    ! P_n' alternates in sign from zero to zero. The other tests bound the
    ! error of the zero and of the derivative relative to the step, and refuse a
    ! zero that is small against the step.
    if (.not. up < 0.0_dp) return
    if (max(tail * 1.0e16_dp, abs(u) * 1.0e14_dp, size * 1.0e-2_dp) > s * abs(up)) return
    h = h * s
    if (abs(x0%hi + h) < 0.5_dp * abs(h)) return
    slope = up
    ok = .true.
end subroutine glr_taylor_step

!> Fast 4-step RK2 Prufer phase step through Delta_theta = dir * pi.
pure real(dp) function phase_step(march, x0, dir) result(h)
    type(march_t), intent(in) :: march
    integer, intent(in) :: dir
    real(dp), intent(in) :: x0
    real(dp) :: xx, quarter, mid
    integer :: s
    quarter = real(dir, dp) * (pi * 0.25_dp)
    xx = x0
    do s = 1, 4
        mid = xx + 0.5_dp * quarter / phase_rate(march, xx)
        xx = xx + quarter / phase_rate(march, mid)
    end do
    h = xx - x0
end function phase_step

!> dtheta/dx = sqrt(Omega) / (1 - x**2), with Omega held positive. A step that
!> reaches the region where that matters is too long for the series.
pure real(dp) function phase_rate(march, x) result(rate)
    type(march_t), intent(in) :: march
    real(dp), intent(in) :: x
    rate = sqrt(max(march%peak - march%curv * (x - march%centre)**2, 1.0e-6_dp * march%peak)) &
           / ((1.0_dp - x) * (1.0_dp + x))
end function phase_rate

end module gjp_glr
