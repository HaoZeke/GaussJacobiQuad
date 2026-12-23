! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief Double-double arithmetic, and Jacobi polynomials in it.
!!
!! @details A dd_t is an unevaluated sum hi + lo of two binary64 numbers with
!! abs(lo) <= ulp(hi)/2, so it carries about 32 decimal digits. The operations
!! are the ones Joldes, Muller and Popescu prove bounds for (ACM Trans. Math.
!! Softw. 44(2), 2017, doi:10.1145/3121432). With u = 2**-53 the relative error
!! is at most 3 u**2 for a sum of two dd_t (also under cancellation), 2 u**2
!! for a dd_t plus or times a binary64 number, 7 u**2 for a product and 15 u**2
!! for a quotient. They need round to nearest and no overflow, and they do not
!! survive value-changing compiler options such as -ffast-math.
!!
!! dd_dot2 and dd_muladd evaluate a*x + b*y and a*x + b with one renormalisation
!! instead of three. Their error is a multiple of u**2 times the sum of the
!! magnitudes of the two terms and not of the result, which is what a recurrence
!! or a Horner step needs: it amounts to a change of the coefficients.
!!
!! The Jacobi recurrence, its norm and the Taylor kernels are here as well, so
!! that the compiler can inline the arithmetic into their loops.
module gjp_dd
use gjp_types, only: dp
use, intrinsic :: iso_c_binding, only: c_double
implicit none
private

!> Unevaluated sum hi + lo.
type, public :: dd_t
    real(dp) :: hi
    real(dp) :: lo
end type dd_t

public :: two_sum, two_prod, dd, dd_scale
public :: operator(+), operator(-), operator(*), operator(/)
public :: dd_dot2, dd_muladd
public :: dd_sqrt, dd_exp, dd_log
public :: dd_horner, dd_ode_series
public :: jacobi_moment, jacobi_end_weight
public :: jacobi_recurrence, jacobi_norm, jacobi_eval, jacobi_slope

!> Largest alpha or beta jacobi_recurrence takes: it needs the fourth power of
!> alpha + beta as a binary64 number.
real(dp), parameter, public :: jacobi_max_parameter = 1.0e60_dp

interface
    pure real(c_double) function c_fma(a, b, c) bind(C, name="fma")
        import :: c_double
        real(c_double), value, intent(in) :: a, b, c
    end function c_fma
end interface

!> dd_t from one binary64 number, or the exact sum of two.
interface dd
    module procedure dd_from_one, dd_from_two
end interface dd

!> a*x + b with one renormalisation; x may be a binary64 number.
interface dd_muladd
    module procedure muladd_dd, muladd_dp
end interface dd_muladd

interface operator(+)
    module procedure add_dd_dd, add_dd_dp, add_dp_dd
end interface

interface operator(-)
    module procedure sub_dd_dd, sub_dd_dp, sub_dp_dd, neg_dd
end interface

interface operator(*)
    module procedure mul_dd_dd, mul_dd_dp, mul_dp_dd
end interface

interface operator(/)
    module procedure div_dd_dd, div_dd_dp, div_dp_dd
end interface

type(dd_t), parameter, public :: dd_zero = dd_t(0.0_dp, 0.0_dp)
type(dd_t), parameter, public :: dd_one = dd_t(1.0_dp, 0.0_dp)
type(dd_t), parameter :: dd_half = dd_t(0.5_dp, 0.0_dp)
type(dd_t), parameter, public :: dd_ln2 = &
                                 dd_t(0.6931471805599453_dp, 2.3190468138462996e-17_dp)
type(dd_t), parameter :: dd_pi = dd_t(3.141592653589793_dp, 1.2246467991473532e-16_dp)

! Series coefficients. The terms that carry a dd_t coefficient are the ones whose
! binary64 rounding error would be above 1e-33 of the sum.

!> 1/k! for k = 3 .. 6 and k = 7 .. 12.
type(dd_t), parameter :: inv_fact(3:6) = [ &
                         dd_t(0.16666666666666666_dp, 9.25185853854297e-18_dp), &
                         dd_t(0.041666666666666664_dp, 2.3129646346357427e-18_dp), &
                         dd_t(0.008333333333333333_dp, 1.1564823173178714e-19_dp), &
                         dd_t(0.001388888888888889_dp, -5.300543954373577e-20_dp)]
real(dp), parameter :: inv_fact_high(7:12) = 1.0_dp/ &
                       [5040.0_dp, 40320.0_dp, 362880.0_dp, 3628800.0_dp, 39916800.0_dp, &
                        479001600.0_dp]

!> 1/(2k (2k-1)) for k = 1 .. 7 and k = 8 .. 14.
type(dd_t), parameter :: log_series(7) = [ &
                         dd_t(0.5_dp, 0.0_dp), &
                         dd_t(0.08333333333333333_dp, 4.625929269271485e-18_dp), &
                         dd_t(0.03333333333333333_dp, 4.625929269271486e-19_dp), &
                         dd_t(0.017857142857142856_dp, 9.912705577010326e-19_dp), &
                         dd_t(0.011111111111111112_dp, -4.2404351634988616e-19_dp), &
                         dd_t(0.007575757575757576_dp, -2.1026951223961299e-19_dp), &
                         dd_t(0.005494505494505495_dp, -4.2891514515910067e-19_dp)]
real(dp), parameter :: log_series_high(8:14) = 1.0_dp/ &
                       [240.0_dp, 306.0_dp, 380.0_dp, 462.0_dp, 552.0_dp, 650.0_dp, 756.0_dp]

!> Stirling coefficients B(2k) / (2k (2k-1)) for k = 1 .. 5 and k = 6 .. 16.
type(dd_t), parameter :: stirling(5) = [ &
                         dd_t(0.08333333333333333_dp, 4.625929269271485e-18_dp), &
                         dd_t(-0.002777777777777778_dp, 1.0601087908747154e-19_dp), &
                         dd_t(0.0007936507936507937_dp, 6.883823317368282e-22_dp), &
                         dd_t(-0.0005952380952380953_dp, 5.36938218754726e-20_dp), &
                         dd_t(0.0008417508417508417_dp, 3.6870174889237694e-20_dp)]
real(dp), parameter :: stirling_high(6:16) = [ &
                       -0.0019175269175269176_dp, 0.00641025641025641_dp, &
                       -0.029550653594771242_dp, 0.17964437236883057_dp, &
                       -1.3924322169059011_dp, 13.402864044168393_dp, &
                       -156.84828462600203_dp, 2193.1033333333335_dp, &
                       -36108.77125372499_dp, 691472.268851313_dp, -15238221.539407415_dp]

! Scaled recurrences keep their values between these two powers of two.
integer, parameter :: rescale_bits = 400
real(dp), parameter :: scale_big = 2.0_dp**rescale_bits
real(dp), parameter :: scale_small = 2.0_dp**(-rescale_bits)

contains

!> Knuth's TwoSum: s + e is exactly a + b.
elemental subroutine two_sum(a, b, s, e)
    real(dp), intent(in) :: a, b
    real(dp), intent(out) :: s, e
    real(dp) :: t
    s = a + b
    t = s - a
    e = (a - (s - t)) + (b - t)
end subroutine two_sum

!> Dekker's Fast2Sum: exact when abs(a) >= abs(b) or a = 0.
elemental subroutine fast_two_sum(a, b, s, e)
    real(dp), intent(in) :: a, b
    real(dp), intent(out) :: s, e
    s = a + b
    e = b - (s - a)
end subroutine fast_two_sum

!> p + e is exactly a * b.
!>
!> p is an argument of the call below. A compiler that contracts products into
!> later sums, which is the gfortran default and what fpm builds with, therefore
!> has to keep the rounded product.
elemental subroutine two_prod(a, b, p, e)
    real(dp), intent(in) :: a, b
    real(dp), intent(out) :: p, e
    p = a * b
    e = c_fma(a, b, -p)
end subroutine two_prod

elemental function dd_from_one(a) result(z)
    real(dp), intent(in) :: a
    type(dd_t) :: z
    z%hi = a
    z%lo = 0.0_dp
end function dd_from_one

elemental function dd_from_two(a, b) result(z)
    real(dp), intent(in) :: a, b
    type(dd_t) :: z
    call two_sum(a, b, z%hi, z%lo)
end function dd_from_two

!> x * 2**k.
elemental function dd_scale(x, k) result(z)
    type(dd_t), intent(in) :: x
    integer, intent(in) :: k
    type(dd_t) :: z
    z%hi = scale(x%hi, k)
    z%lo = scale(x%lo, k)
end function dd_scale

! AccurateDWPlusDW, Algorithm 6 of Joldes, Muller and Popescu.
elemental function add_dd_dd(x, y) result(z)
    type(dd_t), intent(in) :: x, y
    type(dd_t) :: z
    real(dp) :: sh, sl, th, tl, vh, vl
    call two_sum(x%hi, y%hi, sh, sl)
    call two_sum(x%lo, y%lo, th, tl)
    call fast_two_sum(sh, sl + th, vh, vl)
    call fast_two_sum(vh, tl + vl, z%hi, z%lo)
end function add_dd_dd

! DWPlusFP, Algorithm 4.
elemental function add_dd_dp(x, y) result(z)
    type(dd_t), intent(in) :: x
    real(dp), intent(in) :: y
    type(dd_t) :: z
    real(dp) :: sh, sl
    call two_sum(x%hi, y, sh, sl)
    call fast_two_sum(sh, x%lo + sl, z%hi, z%lo)
end function add_dd_dp

elemental function add_dp_dd(x, y) result(z)
    real(dp), intent(in) :: x
    type(dd_t), intent(in) :: y
    type(dd_t) :: z
    z = add_dd_dp(y, x)
end function add_dp_dd

elemental function neg_dd(x) result(z)
    type(dd_t), intent(in) :: x
    type(dd_t) :: z
    z%hi = -x%hi
    z%lo = -x%lo
end function neg_dd

elemental function sub_dd_dd(x, y) result(z)
    type(dd_t), intent(in) :: x, y
    type(dd_t) :: z
    z = add_dd_dd(x, neg_dd(y))
end function sub_dd_dd

elemental function sub_dd_dp(x, y) result(z)
    type(dd_t), intent(in) :: x
    real(dp), intent(in) :: y
    type(dd_t) :: z
    z = add_dd_dp(x, -y)
end function sub_dd_dp

elemental function sub_dp_dd(x, y) result(z)
    real(dp), intent(in) :: x
    type(dd_t), intent(in) :: y
    type(dd_t) :: z
    z = add_dd_dp(neg_dd(y), x)
end function sub_dp_dd

! DWTimesDW1, Algorithm 10.
elemental function mul_dd_dd(x, y) result(z)
    type(dd_t), intent(in) :: x, y
    type(dd_t) :: z
    real(dp) :: ch, cl
    call two_prod(x%hi, y%hi, ch, cl)
    call fast_two_sum(ch, cl + (x%hi * y%lo + x%lo * y%hi), z%hi, z%lo)
end function mul_dd_dd

! DWTimesFP3, Algorithm 9.
elemental function mul_dd_dp(x, y) result(z)
    type(dd_t), intent(in) :: x
    real(dp), intent(in) :: y
    type(dd_t) :: z
    real(dp) :: ch, cl
    call two_prod(x%hi, y, ch, cl)
    call fast_two_sum(ch, c_fma(x%lo, y, cl), z%hi, z%lo)
end function mul_dd_dp

elemental function mul_dp_dd(x, y) result(z)
    real(dp), intent(in) :: x
    type(dd_t), intent(in) :: y
    type(dd_t) :: z
    z = mul_dd_dp(y, x)
end function mul_dp_dd

!> x * f for a power of two f, which is exact.
elemental function times_power(x, f) result(z)
    type(dd_t), intent(in) :: x
    real(dp), intent(in) :: f
    type(dd_t) :: z
    z%hi = x%hi * f
    z%lo = x%lo * f
end function times_power

!> x - y with an error of at most 3 u**2 (abs(x) + abs(y)).
elemental function dd_diff(x, y) result(z)
    type(dd_t), intent(in) :: x, y
    type(dd_t) :: z
    real(dp) :: s, e
    call two_sum(x%hi, -y%hi, s, e)
    call fast_two_sum(s, e + (x%lo - y%lo), z%hi, z%lo)
end function dd_diff

!> a*x + b*y with an error of at most 19 u**2 (abs(a*x) + abs(b*y)).
!>
!> Each product contributes 8 u**2 of itself: 1 for the term lo*lo that is left
!> out, 1 for each rounded cross product, 2 for their sum and 3 for its sum with
!> the error of the leading product. The two sums that follow add 3 and 4, and
!> the last step at most 4 when the leading terms cancel.
elemental function dd_dot2(a, x, b, y) result(z)
    type(dd_t), intent(in) :: a, x, b, y
    type(dd_t) :: z
    real(dp) :: p, ep, q, eq, s, e
    call two_prod(a%hi, x%hi, p, ep)
    call two_prod(b%hi, y%hi, q, eq)
    call two_sum(p, q, s, e)
    ep = ep + (a%hi * x%lo + a%lo * x%hi)
    eq = eq + (b%hi * y%lo + b%lo * y%hi)
    call fast_two_sum(s, e + (ep + eq), z%hi, z%lo)
end function dd_dot2

! The error is at most 19 u**2 abs(a*x) + 5 u**2 abs(b), counted as in dd_dot2.
elemental function muladd_dd(a, x, b) result(z)
    type(dd_t), intent(in) :: a, x, b
    type(dd_t) :: z
    real(dp) :: p, ep, s, e
    call two_prod(a%hi, x%hi, p, ep)
    call two_sum(b%hi, p, s, e)
    ep = ep + (a%hi * x%lo + a%lo * x%hi)
    call fast_two_sum(s, e + (ep + b%lo), z%hi, z%lo)
end function muladd_dd

elemental function muladd_dp(a, x, b) result(z)
    type(dd_t), intent(in) :: a, b
    real(dp), intent(in) :: x
    type(dd_t) :: z
    real(dp) :: p, ep, s, e
    call two_prod(a%hi, x, p, ep)
    call two_sum(b%hi, p, s, e)
    call fast_two_sum(s, e + ((ep + a%lo * x) + b%lo), z%hi, z%lo)
end function muladd_dp

! DWDivDW2, Algorithm 17, with the product y * th from DWTimesFP1, Algorithm 7.
elemental function div_dd_dd(x, y) result(z)
    type(dd_t), intent(in) :: x, y
    type(dd_t) :: z
    real(dp) :: th, ch, cl, sh, sl, rh, rl
    th = x%hi / y%hi
    call two_prod(y%hi, th, ch, cl)
    call fast_two_sum(ch, c_fma(y%lo, th, 0.0_dp), sh, sl)
    call fast_two_sum(sh, sl + cl, rh, rl)
    call fast_two_sum(th, ((x%hi - rh) + (x%lo - rl)) / y%hi, z%hi, z%lo)
end function div_dd_dd

! DWDivFP3, Algorithm 15.
elemental function div_dd_dp(x, y) result(z)
    type(dd_t), intent(in) :: x
    real(dp), intent(in) :: y
    type(dd_t) :: z
    real(dp) :: th, ph, pl
    th = x%hi / y
    call two_prod(th, y, ph, pl)
    call fast_two_sum(th, ((x%hi - ph) - pl + x%lo) / y, z%hi, z%lo)
end function div_dd_dp

elemental function div_dp_dd(x, y) result(z)
    real(dp), intent(in) :: x
    type(dd_t), intent(in) :: y
    type(dd_t) :: z
    z = div_dd_dd(dd_from_one(x), y)
end function div_dp_dd

!> Square root of x > 0. Lefevre, Louvet, Muller, Picot and Rideau bound the
!> relative error by 25/8 u**2 (ACM Trans. Math. Softw. 49(1), 2023,
!> doi:10.1145/3568672).
elemental function dd_sqrt(x) result(z)
    type(dd_t), intent(in) :: x
    type(dd_t) :: z
    real(dp) :: s
    s = sqrt(x%hi)
    call fast_two_sum(s, (x%lo + c_fma(-s, s, x%hi)) / (2.0_dp * s), z%hi, z%lo)
end function dd_sqrt

!> exp(x) = m * 2**k with m near 1.
!>
!> x - k ln 2 is divided by 2**6 and expm1 of it, a degree-12 Taylor sum with
!> remainder below 1e-36 of it, is squared back six times as y**2 + 2 y, which
!> keeps the error of y relative. The result is good to a few units of 1e-32
!> plus the error of x.
pure subroutine dd_exp(x, m, k)
    type(dd_t), intent(in) :: x
    type(dd_t), intent(out) :: m
    integer, intent(out) :: k
    type(dd_t) :: r, y
    real(dp) :: tail
    integer :: j
    tail = anint(x%hi / dd_ln2%hi)
    k = int(tail)
    r = times_power(x - dd_ln2 * tail, 2.0_dp**(-6))
    tail = 0.0_dp
    do j = 12, 7, -1
        tail = tail * r%hi + inv_fact_high(j)
    end do
    y = inv_fact(6) + tail * r%hi
    do j = 5, 3, -1
        y = dd_muladd(y, r, inv_fact(j))
    end do
    y = dd_muladd(dd_muladd(y, r, dd_half), r, dd_one) * r
    do j = 1, 6
        y = dd_muladd(y, y, times_power(y, 2.0_dp))
    end do
    m = y + 1.0_dp
end subroutine dd_exp

!> Natural logarithm of x > 0: one Newton step on the binary64 value. The error
!> is below 1e-31 times the larger of 1 and the result.
elemental function dd_log(x) result(y)
    type(dd_t), intent(in) :: x
    type(dd_t) :: y
    type(dd_t) :: m, e
    real(dp) :: y0
    integer :: k
    y0 = log(x%hi)
    call dd_exp(dd_from_one(-y0), m, k)
    e = dd_scale(x, k) * m - 1.0_dp
    y = e - 0.5_dp * (e%hi * e%hi) + y0
end function dd_log

!> Remainder of the Stirling series: log G(z) - (z-1/2) log(z) + z - log(2 pi)/2
!> at z = 1/inv >= 20, where 16 terms leave less than 1e-34.
elemental function stirling_tail(inv) result(y)
    type(dd_t), intent(in) :: inv
    type(dd_t) :: y
    type(dd_t) :: inv2
    real(dp) :: tail
    integer :: k
    inv2 = inv * inv
    tail = 0.0_dp
    do k = 16, 6, -1
        tail = tail * inv2%hi + stirling_high(k)
    end do
    y = stirling(5) + tail * inv2%hi
    do k = 4, 1, -1
        y = dd_muladd(y, inv2, stirling(k))
    end do
    y = y * inv
end function stirling_tail

!> Value p and derivative d (with respect to s) of sum t(k) s**k, k = 0 .. m.
!>
!> The terms above head are summed in binary64.
pure subroutine dd_horner(m, head, t, s, p, d)
    integer, intent(in) :: m, head
    type(dd_t), intent(in) :: t(0:m)
    real(dp), intent(in) :: s
    type(dd_t), intent(out) :: p, d
    real(dp) :: ps, ds
    integer :: k
    ps = t(m)%hi
    ds = 0.0_dp
    do k = m - 1, head, -1
        ds = ds * s + ps
        ps = ps * s + t(k)%hi
    end do
    p = dd_from_one(ps)
    if (m == head) p = t(m)
    d = dd_from_one(ds)
    do k = min(head, m) - 1, 0, -1
        d = dd_muladd(d, s, p)
        p = dd_muladd(p, s, t(k))
    end do
end subroutine dd_horner

!> Terms of t(k+2) = (c + d u(k)) t(k+1) + f v(k) t(k) from t(0) and t(1).
!>
!> It stops at the index deg, or after two terms in a row for which
!> k grow**k abs(t(k)) is at most tol times the largest term. m is the last
!> index set, or -1 when the array ends first. Once two terms in a row are below
!> 2**-40 of the largest one the recurrence goes on in binary64, whose rounding
!> errors are then below 1e-27 of it; head is the last index before that.
pure subroutine dd_ode_series(u, v, c, d, f, deg, grow, tol, t, m, head)
    type(dd_t), intent(in), contiguous :: u(0:), v(0:)
    type(dd_t), intent(in) :: c, d, f
    integer, intent(in) :: deg
    real(dp), intent(in) :: grow, tol
    type(dd_t), intent(inout), contiguous :: t(0:)
    integer, intent(out) :: m, head
    real(dp), parameter :: tail = 2.0_dp**(-40)
    real(dp) :: weight, largest, term
    integer :: k, small, minor
    largest = max(abs(t(0)%hi), abs(t(1)%hi))
    weight = grow
    small = 0
    minor = 0
    m = min(1, deg)
    head = m
    do k = 0, deg - 2
        if (k > ubound(v, 1) .or. k + 2 > ubound(t, 1)) then
            m = -1
            return
        end if
        m = k + 2
        if (minor < 2) then
            t(m) = dd_dot2(dd_muladd(d, u(k), c), t(k + 1), f * v(k), t(k))
            head = m
        else
            t(m)%hi = (c%hi + d%hi * u(k)%hi) * t(k + 1)%hi + (f%hi * v(k)%hi) * t(k)%hi
            t(m)%lo = 0.0_dp
        end if
        weight = weight * grow
        term = abs(t(m)%hi)
        largest = max(largest, term)
        if (minor < 2) minor = merge(minor + 1, 0, term <= tail * largest)
        if (term * weight * real(m, dp) <= tol * largest) then
            small = small + 1
            if (small == 2) return
        else
            small = 0
        end if
    end do
end subroutine dd_ode_series

!> Zeroth moment 2**(a+b+1) B(a+1, b+1) = m * 2**e for any a, b > -1.
!>
!> A finite product gives it when an exponent is a small integer. Otherwise,
!> with A = a + 1, B = b + 1 and H = (A + B)/2, both A and B at least 20, it is
!>
!>     sqrt(pi H / (A B)) exp(A log(A/H) + B log(B/H) + c(A) + c(B) - c(2H)),
!>
!> c being the Stirling remainder. The two products almost cancel when A is
!> close to B. They are then summed as the series 2H sum t**(2k) / (2k (2k-1))
!> in t = (A - B)/(2H), so no term is large unless the moment is. The logarithms
!> of three gamma functions would lose a log(a) units instead. A smaller argument
!> is raised with mu0(a, b) = mu0(a+1, b) H/A.
!>
!> @param[in] a Exponent of 1-x, above -1.
!> @param[in] b Exponent of 1+x, above -1.
!> @param[out] m Moment without its power of two.
!> @param[out] e That power.
!> @param[out] ok false when abs(e) would exceed 2**30.
pure subroutine jacobi_moment(a, b, m, e, ok)
    type(dd_t), intent(in) :: a, b
    type(dd_t), intent(out) :: m
    integer, intent(out) :: e
    logical, intent(out) :: ok
    real(dp), parameter :: largest_log = 2.0_dp**30 * 0.69_dp
    type(dd_t) :: p, q, h, t, y, num, den
    real(dp) :: tail
    integer :: k

    ok = .true.
    if (takes_product(a, b)) then
        call moment_product(nint(a%hi), b, m, e)
        return
    else if (takes_product(b, a)) then
        call moment_product(nint(b%hi), a, m, e)
        return
    end if

    p = a + 1.0_dp
    q = b + 1.0_dp
    h = times_power(p + q, 0.5_dp)
    num = dd_one
    den = dd_one
    e = 0
    do while (min(p%hi, q%hi) < 20.0_dp)
        num = num * h
        if (p%hi <= q%hi) then
            den = den * p
            p = p + 1.0_dp
        else
            den = den * q
            q = q + 1.0_dp
        end if
        ! At most 40 factors, so only large ones need care.
        if (h%hi > 1024.0_dp) then
            k = exponent(num%hi)
            num = dd_scale(num, -k)
            e = e + k
        end if
        h = h + 0.5_dp
    end do

    t = times_power(p - q, 0.5_dp) / h
    if (abs(t%hi) < 0.0625_dp) then
        t = t * t
        tail = 0.0_dp
        do k = 14, 8, -1
            tail = tail * t%hi + log_series_high(k)
        end do
        y = log_series(7) + tail * t%hi
        do k = 6, 1, -1
            y = dd_muladd(y, t, log_series(k))
        end do
        y = times_power((y * t) * h, 2.0_dp)
    else
        y = p * dd_log(p / h) + q * dd_log(q / h)
    end if
    ok = abs(y%hi) < largest_log
    if (.not. ok) return
    p = dd_one / p
    q = dd_one / q
    y = y + (stirling_tail(p) + stirling_tail(q) - stirling_tail(0.5_dp / h))
    call dd_exp(y, t, k)
    m = (num / den) * t * dd_sqrt(dd_pi * h * p * q)
    e = e + k
end subroutine jacobi_moment

!> True when a is an integer and the product of a + 1 factors up to a + b + 1
!> stays below 2**660.
elemental logical function takes_product(a, b)
    type(dd_t), intent(in) :: a, b
    takes_product = a%lo == 0.0_dp .and. a%hi == aint(a%hi) .and. &
                    a%hi >= 0.0_dp .and. a%hi <= 64.0_dp .and. b%hi <= 1024.0_dp
end function takes_product

!> The moment for an integer first exponent j:
!> 2**(j+b+1) j! / ((b+1) (b+2) ... (b+j+1)).
pure subroutine moment_product(j, b, m, e)
    integer, intent(in) :: j
    type(dd_t), intent(in) :: b
    type(dd_t), intent(out) :: m
    integer, intent(out) :: e
    type(dd_t) :: num, den
    real(dp) :: whole
    integer :: i, k
    num = dd_one
    den = b + 1.0_dp
    do i = 1, j
        num = num * real(i, dp)
        den = den * (b + real(i + 1, dp))
    end do
    m = num / den
    whole = anint(b%hi)
    e = j + 1 + nint(whole)
    num = b - whole
    if (abs(num%hi) > 0.0_dp) then
        call dd_exp(num * dd_ln2, den, k)
        m = m * den
        e = e + k
    end if
end subroutine moment_product

!> Weight m * 2**e of the fixed node -1 next to n free nodes.
!>
!> With c = 1 when +1 is a node as well (Lobatto) and c = 0 otherwise (Radau) it
!> is 2**(a+b+1) G(b+1) G(b+2) G(n+1) G(n+a+c+1) / (G(n+b+2) G(n+a+b+c+2)),
!> which is mu0(a+c, b)/2**c times the product of
!> k (k+a+c) / ((k+b+1) (k+a+b+c+1)) over k = 1 .. n. Exchange a and b for the
!> node +1. Gautschi, Math. Comput. Simulation 54, 2000,
!> doi:10.1016/S0378-4754(00)00179-8 and Numer. Algorithms 25, 2000,
!> doi:10.1023/A:1016689830453.
pure subroutine jacobi_end_weight(n, a, b, c, m, e, ok)
    integer, intent(in) :: n, c
    type(dd_t), intent(in) :: a, b
    type(dd_t), intent(out) :: m
    integer, intent(out) :: e
    logical, intent(out) :: ok
    type(dd_t) :: ac, abc
    real(dp) :: rk
    integer :: k
    ac = a + real(c, dp)
    abc = ac + b
    call jacobi_moment(ac, b, m, e, ok)
    if (.not. ok) return
    e = e - c
    do k = 1, n
        rk = real(k, dp)
        m = m * (((ac + rk) * rk) / ((b + (rk + 1.0_dp)) * (abc + (rk + 1.0_dp))))
        if (m%hi < scale_small) then
            m = dd_scale(m, rescale_bits)
            e = e - rescale_bits
        end if
    end do
end subroutine jacobi_end_weight

!> Coefficients of the monic recurrence p(k+1) = (x - al(k)) p(k) - be(k) p(k-1).
!>
!> be(n) does not enter p(n); jacobi_norm and jacobi_slope use it.
pure subroutine jacobi_recurrence(n, a, b, al, be)
    integer, intent(in) :: n
    type(dd_t), intent(in) :: a, b
    type(dd_t), intent(out) :: al(0:n - 1), be(n)
    type(dd_t) :: ab, diff, s, s2
    real(dp) :: rk
    integer :: k
    ab = a + b
    if (a%hi == b%hi .and. a%lo == b%lo) then
        ! al = 0 and be(k) = k (k+2a) / ((2k+2a)**2 - 1), where 1 + 2a cancels
        ! from be(1).
        al = dd_zero
        be(1) = dd_one / (ab + 3.0_dp)
        do k = 2, n
            rk = real(k, dp)
            s = ab + 2.0_dp * rk
            be(k) = ((ab + rk) * rk) / (s * s - 1.0_dp)
        end do
        return
    end if
    diff = b - a
    al(0) = diff / (ab + 2.0_dp)
    diff = diff * ab
    do k = 1, n
        rk = real(k, dp)
        s = ab + 2.0_dp * rk
        s2 = s * s
        if (k < n) al(k) = diff / (s2 + 2.0_dp * s)
        if (k == 1) then
            ! (1 + a + b) cancels, and it may be zero.
            be(1) = (4.0_dp * (a + 1.0_dp)) * (b + 1.0_dp) / (s2 * (s + 1.0_dp))
        else
            be(k) = ((a + rk) * (b + rk)) * ((4.0_dp * rk) * (ab + rk)) &
                    / (s2 * (s2 - 1.0_dp))
        end if
    end do
end subroutine jacobi_recurrence

!> m * 2**e = (2n+a+b+1) mu0 be(1) ... be(n).
!>
!> The weight at a zero x is this over (1 - x**2) p(n)'(x)**2 for monic p(n).
pure subroutine jacobi_norm(n, a, b, be, m, e, ok)
    integer, intent(in) :: n
    type(dd_t), intent(in) :: a, b, be(n)
    type(dd_t), intent(out) :: m
    integer, intent(out) :: e
    logical, intent(out) :: ok
    integer :: k
    call jacobi_moment(a, b, m, e, ok)
    if (.not. ok) return
    m = m * (a + b + real(2 * n + 1, dp))
    do k = 1, n
        m = m * be(k)
        if (m%hi < scale_small) then
            m = dd_scale(m, rescale_bits)
            e = e - rescale_bits
        end if
    end do
end subroutine jacobi_norm

!> Monic p(n) = p * 2**e and p(n-1) = pm * 2**e at x, n >= 1.
!>
!> above is the number of zeros of p(n) greater than x: the sign changes of
!> p(0) .. p(n), or of p(0) .. p(n-1) when p(n) is zero.
pure subroutine jacobi_eval(n, al, be, x, p, pm, e, above)
    integer, intent(in) :: n
    type(dd_t), intent(in) :: al(0:n - 1), be(n), x
    type(dd_t), intent(out) :: p, pm
    integer, intent(out) :: e, above
    type(dd_t) :: next
    real(dp) :: last, size
    integer :: k, shift
    e = 0
    above = 0
    pm = dd_one
    p = x - al(0)
    last = 1.0_dp
    if (p%hi < 0.0_dp) above = 1
    if (p%hi /= 0.0_dp) last = p%hi
    do k = 1, n - 1
        next = dd_dot2(dd_diff(x, al(k)), p, -be(k), pm)
        pm = p
        p = next
        if (p%hi /= 0.0_dp) then
            if ((p%hi < 0.0_dp) .neqv. (last < 0.0_dp)) above = above + 1
            last = p%hi
        end if
        size = max(abs(p%hi), abs(pm%hi))
        if (size < scale_small .or. size > scale_big) then
            shift = merge(rescale_bits, -rescale_bits, size < scale_small)
            p = dd_scale(p, shift)
            pm = dd_scale(pm, shift)
            e = e - shift
        end if
    end do
end subroutine jacobi_eval

!> Derivative of monic p(n) from p(n) and p(n-1); om is (1 - x)(1 + x).
pure function jacobi_slope(n, a, b, be, x, om, p, pm) result(d)
    integer, intent(in) :: n
    type(dd_t), intent(in) :: a, b, be(n), x, om, p, pm
    type(dd_t) :: d
    type(dd_t) :: s
    s = a + b + 2.0_dp * real(n, dp)
    d = (be(n) * (s + 1.0_dp)) * pm
    if (p%hi /= 0.0_dp) d = d + (((a - b) / s - x) * real(n, dp)) * p
    d = d / om
end function jacobi_slope

end module gjp_dd
