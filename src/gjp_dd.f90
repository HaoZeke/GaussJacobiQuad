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
type(dd_t), parameter, public :: dd_ln2 = &
                                 dd_t(0.6931471805599453_dp, 2.3190468138462996e-17_dp)
type(dd_t), parameter :: dd_pi = dd_t(3.141592653589793_dp, 1.2246467991473532e-16_dp)

!> 1/k! for k = 3 .. 10.
type(dd_t), parameter :: inv_fact(3:10) = [ &
                         dd_t(0.16666666666666666_dp, 9.25185853854297e-18_dp), &
                         dd_t(0.041666666666666664_dp, 2.3129646346357427e-18_dp), &
                         dd_t(0.008333333333333333_dp, 1.1564823173178714e-19_dp), &
                         dd_t(0.001388888888888889_dp, -5.300543954373577e-20_dp), &
                         dd_t(0.0001984126984126984_dp, 1.7209558293420705e-22_dp), &
                         dd_t(2.48015873015873e-05_dp, 2.1511947866775882e-23_dp), &
                         dd_t(2.7557319223985893e-06_dp, -1.858393274046472e-22_dp), &
                         dd_t(2.755731922398589e-07_dp, 2.3767714622250297e-23_dp)]

!> Stirling coefficients B(2k) / (2k (2k-1)), k = 1 .. 13.
type(dd_t), parameter :: stirling(13) = [ &
                         dd_t(0.08333333333333333_dp, 4.625929269271485e-18_dp), &
                         dd_t(-0.002777777777777778_dp, 1.0601087908747154e-19_dp), &
                         dd_t(0.0007936507936507937_dp, 6.883823317368282e-22_dp), &
                         dd_t(-0.0005952380952380953_dp, 5.36938218754726e-20_dp), &
                         dd_t(0.0008417508417508417_dp, 3.6870174889237694e-20_dp), &
                         dd_t(-0.0019175269175269176_dp, 1.0675702776872475e-19_dp), &
                         dd_t(0.00641025641025641_dp, 2.2240044563805217e-19_dp), &
                         dd_t(-0.029550653594771242_dp, 4.861760957508855e-19_dp), &
                         dd_t(0.17964437236883057_dp, -6.401600482710946e-19_dp), &
                         dd_t(-1.3924322169059011_dp, 1.5837056989230303e-17_dp), &
                         dd_t(13.402864044168393_dp, -6.154114101993966e-16_dp), &
                         dd_t(-156.84828462600203_dp, 9.391823141715389e-15_dp), &
                         dd_t(2193.1033333333335_dp, -1.3339255626002948e-13_dp)]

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
!> x - k ln 2 is divided by 2**9 and expm1 of it, a degree-10 Taylor sum with
!> remainder below 1e-34, is squared back nine times as y (y + 2), which keeps
!> the error of y relative. The result is good to a few units of 1e-32 plus the
!> error of x.
pure subroutine dd_exp(x, m, k)
    type(dd_t), intent(in) :: x
    type(dd_t), intent(out) :: m
    integer, intent(out) :: k
    type(dd_t) :: r, y
    real(dp) :: rk
    integer :: j
    rk = anint(x%hi / dd_ln2%hi)
    k = int(rk)
    r = dd_scale(x - dd_ln2 * rk, -9)
    y = inv_fact(10)
    do j = 9, 3, -1
        y = y * r + inv_fact(j)
    end do
    y = ((y * r + 0.5_dp) * r + 1.0_dp) * r
    do j = 1, 9
        y = y * (y + 2.0_dp)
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
!> at z = 1/inv >= 32, where 13 terms leave less than 1e-36.
elemental function stirling_tail(inv) result(y)
    type(dd_t), intent(in) :: inv
    type(dd_t) :: y
    type(dd_t) :: inv2
    integer :: k
    inv2 = inv * inv
    y = stirling(13)
    do k = 12, 1, -1
        y = y * inv2 + stirling(k)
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
        d = d * s + p
        p = p * s + t(k)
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
            t(m) = (c + d * u(k)) * t(k + 1) + (f * v(k)) * t(k)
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
!> With A = a + 1, B = b + 1 and H = (A + B)/2, both A and B at least 32, it is
!>
!>     sqrt(pi H / (A B)) exp(A log(A/H) + B log(B/H) + c(A) + c(B) - c(2H)),
!>
!> c being the Stirling remainder. The two products almost cancel when A is
!> close to B. They are then summed as the series 2H sum t**(2k) / (2k (2k-1))
!> in t = (A - B)/(2H), so no term is large unless the moment is. The logarithms
!> of three gamma functions would lose a log(a) units instead. A smaller argument
!> is raised with mu0(a, b) = mu0(a+1, b) H/A.
!>
!> @param[out] ok false when abs(e) would exceed 2**30.
pure subroutine jacobi_moment(a, b, m, e, ok)
    type(dd_t), intent(in) :: a, b
    type(dd_t), intent(out) :: m
    integer, intent(out) :: e
    logical, intent(out) :: ok
    real(dp), parameter :: largest_log = 2.0_dp**30 * 0.69_dp
    type(dd_t) :: p, q, h, t, t2, y
    integer :: k
    p = a + 1.0_dp
    q = b + 1.0_dp
    h = dd_scale(p, -1) + dd_scale(q, -1)
    m = dd_one
    e = 0
    do while (min(p%hi, q%hi) < 32.0_dp)
        if (p%hi <= q%hi) then
            m = m * (h / p)
            p = p + 1.0_dp
        else
            m = m * (h / q)
            q = q + 1.0_dp
        end if
        h = h + 0.5_dp
        k = exponent(m%hi)
        m = dd_scale(m, -k)
        e = e + k
    end do

    t = (dd_scale(p, -1) - dd_scale(q, -1)) / h
    if (abs(t%hi) < 0.0625_dp) then
        t2 = t * t
        y = dd_zero
        do k = 14, 1, -1
            y = y * t2 + dd_one / real(2 * k * (2 * k - 1), dp)
        end do
        y = dd_scale((y * t2) * h, 1)
    else
        y = p * dd_log(p / h) + q * dd_log(q / h)
    end if
    ok = abs(y%hi) < largest_log
    if (.not. ok) return
    y = y + (stirling_tail(1.0_dp / p) + stirling_tail(1.0_dp / q) - stirling_tail(0.5_dp / h))
    call dd_exp(y, t, k)
    m = m * t * dd_sqrt(dd_pi * (h / p) / q)
    e = e + k
end subroutine jacobi_moment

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
        next = (x - al(k)) * p - be(k) * pm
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
