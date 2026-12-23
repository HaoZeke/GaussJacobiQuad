! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief Fourth-order globally convergent iteration for Gauss-Jacobi rules.
!!
!! @details The nodes are found one after the other, outwards from the point
!! where they are densest, with the iteration of Segura (SIAM J. Numer. Anal.
!! 48(2), 2010, doi:10.1137/090747762) in the form Gil, Segura and Temme give
!! for Gauss-Jacobi quadrature (Numer. Algorithms 87, 2021,
!! doi:10.1007/s11075-020-01012-6; SIAM J. Sci. Comput. 48(3), 2026,
!! doi:10.1137/25M1755448).
!!
!! In the variable z = artanh(x) the function (1-x)**(a/2) (1+x)**(b/2) P_n(x)
!! satisfies y'' + Omega y = 0, where
!!
!!     Omega(x) = Omega_max - (L**2 - 1)/4 (x - x_e)**2,    L = 2n + a + b + 1,
!!     x_e = (b**2 - a**2)/(L**2 - 1),
!!     Omega_max = (4 lam + 2(a+b)) (4 lam + 2(a+b) + 4ab) / (4 (L**2 - 1)),
!!     lam = n(n + a + b + 1).
!!
!! Omega decreases away from x_e. The step -arctan(sqrt(Omega) y/y') /
!! sqrt(Omega), with the branch that points outwards, therefore never passes the
!! next zero, needs no starting value and has order four.
!!
!! P_n at the iterates comes from its Taylor series about the last node, whose
!! coefficients follow from the Jacobi differential equation. The papers sum it
!! in working precision, so the weights lose accuracy slowly as n grows. Here
!! the coefficients, the last correction and the node are double-double: one
!! recurrence at x_e fixes P_n, and the error of a march over all nodes stays
!! far below one unit in the last place. The iteration itself needs only
!! binary64.
!!
!! At most one zero lies where Omega < 0, the outermost one on a side whose
!! exponent is negative. It is the least zero of the hypergeometric series in
!! (1-x)/2, where Newton's method from zero is monotone because every zero is
!! real. The series gives the derivative there as well. A Taylor step to this
!! node would start next to the singular end, where the second solution of the
!! differential equation does not decay in the series and rounding feeds it.
!! 1 - x keeps its relative accuracy for exponents down to -1.
!!
!! A weight is M / ((1-x)(1+x) P_n'(x)**2). M is the norm from the recurrence;
!! the weights are not rescaled to the zeroth moment, which is left as a check.
module gjp_gst
use gjp_types, only: dp, GJP_ERR_BOUNDS
use gjp_constants, only: pi
use gjp_dd, only: dd_t, dd, dd_zero, dd_one, dd_scale, dd_horner, dd_ode_series, two_prod, &
                  jacobi_moment, jacobi_recurrence, jacobi_norm, jacobi_eval, jacobi_slope, &
                  jacobi_max_parameter, operator(+), operator(-), operator(*), operator(/)
implicit none
private
public :: gauss_jacobi_gst, gst_rule, outermost, jacobi_omega

! The Taylor series is cut where the terms, for a step up to grow times the
! predicted one, are below series_tol of the largest. The error enters every
! later node, so it has to be small against 1/n and not against one ulp.
integer, parameter :: max_terms = 200
real(dp), parameter :: series_tol = 1.0e-28_dp
real(dp), parameter :: series_grow = 1.1_dp

!> Constants of one sweep, oriented so that it runs towards x = +1.
type :: side_t
    type(dd_t) :: amb, abm2 ! a - b and a + b - 2
    real(dp) :: a, b, peak, curv, slope0, slope1
end type side_t

!> P_n and its derivative at the point the series is expanded about.
type :: base_t
    type(dd_t) :: x, q, r ! the point, 1 - x and 1 + x
    type(dd_t) :: p, d
    real(dp) :: dist ! x - x_e
    integer :: e ! p and d carry the factor 2**e
end type base_t

contains

!> Gauss-Jacobi nodes and weights in binary64.
!>
!> @param[in] npts Number of nodes. Must be positive.
!> @param[in] alpha Exponent of 1-x, above -1.
!> @param[in] beta Exponent of 1+x, above -1.
!> @param[out] x Nodes, ascending.
!> @param[out] wts Weights.
!> @param[out] ierr 0, or 7 when a parameter is above jacobi_max_parameter, when
!>             the zeroth moment is above 2**(2**30), or when a step did not
!>             converge. Without it those cases stop the program.
subroutine gauss_jacobi_gst(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    type(dd_t), allocatable :: xx(:), q(:), r(:), w(:)
    integer, allocatable :: e(:)
    logical :: ok

    if (npts <= 0) error stop "gst: npts must be positive"
    if (.not. (alpha > -1.0_dp .and. beta > -1.0_dp)) error stop "gst: alpha,beta > -1"

    ok = max(alpha, beta) <= jacobi_max_parameter
    if (ok) then
        allocate (xx(npts), q(npts), r(npts), w(npts), e(npts))
        call gst_rule(npts, dd(alpha), dd(beta), xx, q, r, w, e, ok)
    end if
    if (present(ierr)) ierr = merge(0, int(GJP_ERR_BOUNDS), ok)
    if (ok) then
        x = xx%hi
        wts = scale(w%hi, e)
    else if (.not. present(ierr)) then
        error stop "gst: a parameter is above 1e60 or the iteration failed"
    end if
end subroutine gauss_jacobi_gst

!> n-point rule for exponents a, b in double-double.
!>
!> @param[in] n number of nodes, positive
!> @param[in] a exponent of 1-x, above -1
!> @param[in] b exponent of 1+x, above -1
!> @param[out] x nodes, ascending
!> @param[out] q 1 - x
!> @param[out] r 1 + x
!> @param[out] w weight mantissas
!> @param[out] e weight exponents; the weight is w * 2**e
!> @param[out] ok false when the zeroth moment is above 2**(2**30) or a step did
!>             not converge, which leaves the output undefined
subroutine gst_rule(n, a, b, x, q, r, w, e, ok)
    integer, intent(in) :: n
    type(dd_t), intent(in) :: a, b
    type(dd_t), intent(out) :: x(n), q(n), r(n), w(n)
    integer, intent(out) :: e(n)
    logical, intent(out) :: ok
    type(dd_t), allocatable :: al(:), be(:), u(:), v(:)
    type(dd_t) :: ab, norm, pm, xe, om
    type(base_t) :: start
    type(side_t) :: side
    real(dp) :: densest
    integer :: enorm, above, left, right, centre, j, k
    logical :: symmetric

    ab = a + b
    if (n == 1) then
        x(1) = (b - a) / (ab + 2.0_dp)
        q(1) = (a + 1.0_dp) * 2.0_dp / (ab + 2.0_dp)
        r(1) = (b + 1.0_dp) * 2.0_dp / (ab + 2.0_dp)
        call jacobi_moment(a, b, w(1), e(1), ok)
        return
    end if

    allocate (al(0:n - 1), be(n))
    call jacobi_recurrence(n, a, b, al, be)
    call jacobi_norm(n, a, b, be, norm, enorm, ok)
    if (.not. ok) return
    ! 1/(k+2) and (k-n)(k+n+a+b+1)/((k+2)(k+1)), the parts of the Taylor
    ! recurrence that do not depend on the point.
    k = min(n - 2, max_terms - 2)
    allocate (u(0:k), v(0:k))
    do j = 0, k
        u(j) = dd_one / real(j + 2, dp)
        v(j) = (ab + real(j + n + 1, dp)) * real(j - n, dp) / (real(j + 2, dp) * real(j + 1, dp))
    end do

    symmetric = a%hi == b%hi .and. a%lo == b%lo
    call jacobi_omega(n, a, b, densest, side%peak, side%curv)
    xe = dd(densest)
    call jacobi_eval(n, al, be, xe, start%p, pm, start%e, above)
    start%x = xe
    start%q = 1.0_dp - xe
    start%r = 1.0_dp + xe
    start%dist = 0.0_dp
    om = start%q * start%r
    start%d = jacobi_slope(n, a, b, be, xe, om, start%p, pm)
    k = exponent(max(abs(start%p%hi), abs(start%d%hi)))
    start%p = dd_scale(start%p, -k)
    start%d = dd_scale(start%d, -k)
    start%e = start%e + k

    right = above
    centre = merge(1, 0, start%p%hi == 0.0_dp)
    left = n - right - centre
    if (centre == 1) then
        j = left + 1
        x(j) = xe
        q(j) = start%q
        r(j) = start%r
        w(j) = norm / (om * (start%d * start%d))
        e(j) = enorm - 2 * start%e
    end if

    side%a = a%hi
    side%b = b%hi
    side%amb = a - b
    side%abm2 = ab - 2.0_dp
    side%slope0 = side%amb%hi
    side%slope1 = ab%hi + 2.0_dp
    if (right > 0) then
        call sweep(n, side, a, ab, u, v, start, norm, enorm, right, 1, &
                   x(n - right + 1:n), q(n - right + 1:n), r(n - right + 1:n), &
                   w(n - right + 1:n), e(n - right + 1:n), ok)
    end if
    if (.not. ok .or. left == 0) return

    if (symmetric) then
        do j = 1, left
            k = n + 1 - j
            x(j) = -x(k)
            q(j) = r(k)
            r(j) = q(k)
            w(j) = w(k)
            e(j) = e(k)
        end do
        return
    end if

    ! P_n for (a, b) at x is, up to its sign, P_n for (b, a) at -x.
    side%a = b%hi
    side%b = a%hi
    side%amb = b - a
    side%slope0 = side%amb%hi
    start%x = -xe
    pm = start%q
    start%q = start%r
    start%r = pm
    start%d = -start%d
    call sweep(n, side, b, ab, u, v, start, norm, enorm, left, -1, &
               x(1:left), r(1:left), q(1:left), w(1:left), e(1:left), ok)
    if (ok) then
        do j = 1, left
            x(j) = -x(j)
        end do
    end if
end subroutine gst_rule

!> Constants of Omega(x) = peak - curv (x - centre)**2.
!>
!> A march to the left sees the same function of the distance from centre.
pure subroutine jacobi_omega(n, a, b, centre, peak, curv)
    integer, intent(in) :: n
    type(dd_t), intent(in) :: a, b
    real(dp), intent(out) :: centre, peak, curv
    type(dd_t) :: ab, l2
    real(dp) :: lam4
    ab = a + b
    l2 = ab + (2.0_dp * real(n, dp) + 1.0_dp)
    l2 = l2 * l2 - 1.0_dp
    ! 4 lam + 2 (a+b), and L**2 - 1 = that + (a+b)**2.
    lam4 = 4.0_dp * real(n, dp) * (real(n, dp) + 1.0_dp + ab%hi) + 2.0_dp * ab%hi
    peak = 0.25_dp * lam4 * ((lam4 + 4.0_dp * a%hi * b%hi) / l2%hi)
    curv = 0.25_dp * l2%hi
    l2 = (b - a) * ab / l2
    centre = l2%hi
end subroutine jacobi_omega

!> The nodes nodes above the start point, in the orientation of side.
!>
!> dir = 1 stores them in ascending order, dir = -1 in descending order.
subroutine sweep(n, side, a, ab, u, v, start, norm, enorm, nodes, dir, x, q, r, w, e, ok)
    integer, intent(in) :: n, enorm, nodes, dir
    type(side_t), intent(in) :: side
    type(dd_t), intent(in) :: a, ab, norm
    type(dd_t), intent(in), contiguous :: u(0:), v(0:)
    type(base_t), intent(in) :: start
    type(dd_t), intent(out) :: x(nodes), q(nodes), r(nodes), w(nodes)
    integer, intent(out) :: e(nodes)
    logical, intent(out) :: ok
    integer, parameter :: max_iter = 50
    type(dd_t) :: t(0:max_terms), om, g, pv, dv, off
    type(base_t) :: at
    real(dp) :: c(0:max_terms), h, s, dx, delta, sgn, qs, rs, xs, ps, ds, hi, lo, shift
    integer :: i, j, k, m, it, head, marched

    ok = .false.
    at = start
    marched = nodes
    if (a%hi < 0.0_dp) then
        call outermost(n, a, ab, at%q, at%d, at%e, ok)
        if (.not. ok) return
        ok = .false.
        i = merge(nodes, 1, dir == 1)
        x(i) = 1.0_dp - at%q
        q(i) = at%q
        r(i) = 2.0_dp - at%q
        w(i) = norm / ((q(i) * r(i)) * (at%d * at%d))
        e(i) = enorm - 2 * at%e
        marched = nodes - 1
        at = start
    end if

    do j = 1, marched
        om = at%q * at%r
        sgn = at%d%hi
        if (at%p%hi /= 0.0_dp) sgn = at%p%hi
        sgn = sign(1.0_dp, sgn)
        h = predict(side, at%dist, at%q%hi, at%r%hi, sgn * at%p%hi, sgn * at%d%hi)
        if (.not. (h > 0.0_dp .and. h < at%q%hi)) return

        ! t(k) = h**k P_n^(k) / k! at the base point.
        g = h / om
        t(0) = at%p
        t(1) = at%d * h
        call dd_ode_series(u, v, (at%x * g) * 2.0_dp, (side%abm2 * at%x + side%amb) * g, &
                           g * h, n, series_grow, series_tol, t, m, head)
        if (m < 0) return

        do k = 0, m
            c(k) = t(k)%hi
        end do
        s = 1.0_dp
        do it = 1, max_iter
            ps = c(m)
            ds = 0.0_dp
            do k = m - 1, 0, -1
                ds = ds * s + ps
                ps = ps * s + c(k)
            end do
            shift = h * s
            dx = phase_move(side, at%dist + shift, at%q%hi - shift, at%r%hi + shift, &
                            sgn * ps, sgn * ds / h)
            s = s + dx / h
            if (.not. (s > 0.0_dp)) return
            if (abs(dx) <= 1.0e-4_dp * shift) exit
        end do
        if (it > max_iter .or. s > 1.5_dp) return

        ! One Newton step in double-double.
        call dd_horner(m, head, t(0:m), s, pv, dv)
        call two_prod(h, s, hi, lo)
        delta = -h * (pv%hi / dv%hi)
        off = dd_t(hi, lo) + delta
        at%x = at%x + off
        at%q = at%q - off
        at%r = at%r + off
        at%dist = at%dist + off%hi
        qs = at%q%hi
        rs = at%r%hi
        xs = at%x%hi
        dv = dv / h
        at%p = dd_zero
        at%d = dv + (delta * ((side%slope1 * xs + side%slope0) / (qs * rs))) * dv%hi
        ! P_n' alternates in sign from zero to zero.
        if (.not. (qs > 0.0_dp .and. sgn * at%d%hi < 0.0_dp)) return

        i = merge(j, nodes + 1 - j, dir == 1)
        x(i) = at%x
        q(i) = at%q
        r(i) = at%r
        w(i) = norm / ((at%q * at%r) * (at%d * at%d))
        e(i) = enorm - 2 * at%e
        k = exponent(at%d%hi)
        if (abs(k) > 200) then
            at%d = dd_scale(at%d, -k)
            at%e = at%e + k
        end if
    end do
    ! The marched nodes must stay inside the node the series gave.
    if (marched < nodes) then
        i = merge(nodes, 1, dir == 1)
        ok = at%q%hi > q(i)%hi
    else
        ok = .true.
    end if
end subroutine sweep

!> First estimate of the distance to the next zero.
!>
!> The step for Omega at the base point is short of it, since Omega decreases.
!> The mean of sqrt(Omega) over that step is a better frequency.
pure real(dp) function predict(side, dist, q, r, p, d) result(h)
    type(side_t), intent(in) :: side
    real(dp), intent(in) :: dist, q, r, p, d
    real(dp) :: omega, omega1, root
    omega = side%peak - side%curv * dist * dist
    root = sqrt(max(omega, 0.0_dp))
    h = phase_step(side, root, root, q, r, p, d)
    omega1 = side%peak - side%curv * (dist + h) * (dist + h)
    if (omega1 > 0.0_dp) h = phase_step(side, root, 0.5_dp * (root + sqrt(omega1)), q, r, p, d)
end function predict

!> Correction of the iteration at a point with P_n = p and P_n' = d, both times
!> the sign P_n has just before the zero that is looked for.
pure real(dp) function phase_move(side, dist, q, r, p, d) result(dx)
    type(side_t), intent(in) :: side
    real(dp), intent(in) :: dist, q, r, p, d
    real(dp) :: omega
    omega = side%peak - side%curv * dist * dist
    if (omega > 0.0_dp) then
        dx = phase_step(side, sqrt(omega), sqrt(omega), q, r, p, d)
    else
        dx = -p / d
    end if
end function phase_move

!> x(z - F) - x(z) with F = arctan(root y/y') / rate, y' = dy/dz.
!>
!> Before the zero (p >= 0) the branch in [-pi, 0) is taken, and past it the one
!> in (0, pi). atan2 with the sign of y' turned gives both without a difference
!> with pi, which would cancel close to the zero.
pure real(dp) function phase_step(side, root, rate, q, r, p, d) result(dx)
    type(side_t), intent(in) :: side
    real(dp), intent(in) :: root, rate, q, r, p, d
    real(dp) :: phase, tau, slope
    slope = q * r * d + 0.5_dp * (side%b * q - side%a * r) * p
    if (p == 0.0_dp) then
        phase = merge(-pi, 0.0_dp, d > 0.0_dp)
    else
        phase = -atan2(root * p, -slope)
    end if
    tau = tanh(phase / rate)
    ! 1 - x tau = (1 + tau) - (1 + x) tau, a sum of positive terms.
    dx = -tau * q * r / ((1.0_dp + tau) - r * tau)
end function phase_step

!> 1 - x and the derivative d * 2**e of monic P_n at its zero nearest to 1, for
!> -1 < a < 0.
!>
!> P_n(x) = P_n(1) F(s) with s = (1-x)/2, the terminating hypergeometric series
!> F(s) = sum((-n)_k (n+a+b+1)_k / ((a+1)_k k!) s**k) and, for the monic
!> polynomial, P_n(1) = product over k = 1 .. n of 2 (a+k)/(n+a+b+k). The least
!> zero of F lies below about 1.45/lam, so 40 terms are enough at every n.
subroutine outermost(n, a, ab, q, d, e, ok)
    integer, intent(in) :: n
    type(dd_t), intent(in) :: a, ab
    type(dd_t), intent(out) :: q, d
    integer, intent(out) :: e
    logical, intent(out) :: ok
    integer, parameter :: terms = 60, max_iter = 60
    type(dd_t) :: ratio(terms), s, term, f, df, step
    integer :: k, m, it, shift

    m = min(n, terms)
    do k = 1, m
        ratio(k) = (ab + real(n + k, dp)) * real(k - 1 - n, dp) / ((a + real(k, dp)) * real(k, dp))
    end do
    s = -1.0_dp / ratio(1)
    ok = .false.
    do it = 1, max_iter
        term = dd_one
        f = dd_one
        df = dd_zero
        do k = 1, m
            term = term * ratio(k) * s
            f = f + term
            df = df + term * real(k, dp)
            if (abs(term%hi) * real(k, dp) < 1.0e-34_dp) exit
        end do
        ! df is s F'(s). It belongs to the iterate before the step, so the step
        ! has to vanish in double-double before df is used.
        step = f / df
        s = s - s * step
        if (abs(step%hi) < 1.0e-24_dp) then
            ok = .true.
            exit
        end if
    end do
    q = s * 2.0_dp
    d = -df / q
    e = 0
    do k = 1, n
        d = d * ((a + real(k, dp)) * 2.0_dp / (ab + real(n + k, dp)))
        if (d%hi < 2.0_dp**(-200)) then
            shift = -exponent(d%hi)
            d = dd_scale(d, shift)
            e = e - shift
        end if
    end do
end subroutine outermost

end module gjp_gst
