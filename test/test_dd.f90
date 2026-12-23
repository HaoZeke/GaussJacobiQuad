! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Double-double functions against constants and exact identities.
!>
!> A decimal constant is read into a dd_t digit by digit, which costs a few units
!> of 1e-32. The bound of 1e-30 on a function is above that and far below what the
!> rules need, which is 1e-17 times the condition of the quantity.
program test_dd
use gjp_dd, only: dd_t, dd, dd_one, dd_scale, dd_sqrt, dd_exp, dd_log, dd_dot2, dd_muladd, &
                  two_prod, two_sum, jacobi_moment, jacobi_end_weight, operator(+), &
                  operator(-), operator(*), operator(/)
use gjp_types, only: dp
implicit none

type(dd_t) :: z, m, pi
real(dp) :: s, e, step
integer :: failed, k, n

failed = 0

! 2**53 + 1 and (1 + 2**-52)**2 need the second word.
call two_sum(2.0_dp**53, 1.0_dp, s, e)
call expect(abs(s - 2.0_dp**53) <= 0.0_dp .and. abs(e - 1.0_dp) <= 0.0_dp, "two_sum")
step = epsilon(1.0_dp)
call two_prod(1.0_dp + step, 1.0_dp + step, s, e)
call expect(abs((s - 1.0_dp) - 2.0_dp * step) <= 0.0_dp .and. abs(e - step * step) <= 0.0_dp, &
            "two_prod")

! (a + b) - a and (a * b) / b for operands with two full words.
z = decimal("1.414213562373095048801688724209698078569672")
m = decimal("2.302585092994045684017991454684364207601101")
call near((z + m) - m, z, 4.0e-32_dp, "sum and difference")
call near((z * m) / m, z, 4.0e-32_dp, "product and quotient")
call near(z * 3.0_dp - z - z - z, dd(0.0_dp), 1.0e-31_dp, "product with an integer")
call check_fused()

call near(dd_sqrt(dd(2.0_dp)), z, 2.0e-32_dp, "sqrt(2)")
call near(dd_sqrt(z * z), z, 4.0e-32_dp, "sqrt(z*z)")
call dd_exp(dd(1.0_dp), m, k)
call near(dd_scale(m, k), decimal("2.718281828459045235360287471352662497757247"), 1.0e-31_dp, "exp(1)")
call dd_exp(dd(50.0_dp), m, k)
call near(dd_scale(m, k), decimal("5184705528587072464087.45332293348538482747"), 1.0e-30_dp, "exp(50)")
! The argument is large, so its error is 1e6 units.
call dd_exp(dd(1.0e6_dp), m, k)
call near(dd_scale(m, k - 1442695), decimal("1.028747527600573533664645566932422897152454"), &
          1.0e-25_dp, "exp(1e6) / 2**1442695")
call near(dd_log(dd(10.0_dp)), decimal("2.302585092994045684017991454684364207601101"), 1.0e-31_dp, "log(10)")
! log((1 + t)/(1 - t)) = 2 (t + t**3/3 + ...) for t = 2**-20, where 1e-31 is absolute.
s = 2.0_dp**(-20)
z = dd(2.0_dp * s) + 2.0_dp * s**3 / 3.0_dp
call near(dd_log((1.0_dp + dd(s)) / (1.0_dp - dd(s))), z, 1.0e-24_dp, "log near 1")

pi = decimal("3.141592653589793238462643383279502884197169")
call moment(-0.5_dp, -0.5_dp, pi, 0, 1.0e-30_dp)
call moment(0.5_dp, 0.5_dp, pi, -1, 1.0e-30_dp)
call moment(0.5_dp, -0.5_dp, pi, 0, 1.0e-30_dp)
call moment(0.0_dp, 0.0_dp, dd_one, 1, 1.0e-30_dp)
! mu0(a, 0) = 2**(a+1) / (a+1). The error of the logarithm is relative.
call moment(300.0_dp, 0.0_dp, dd_one / 301.0_dp, 301, 1.0e-28_dp)
call moment(0.0_dp, 1.0e8_dp, dd_one / (1.0e8_dp + 1.0_dp), 100000001, 1.0e-22_dp)
call moment(-1.0_dp + 2.0_dp**(-40), 0.0_dp, dd_scale(root_of_two_power(), 40), 0, 1.0e-30_dp)
! mu0(m, m) = 2 prod 2k / (2k + 1).
do n = 10, 1000, 990
    z = dd(2.0_dp)
    do k = 1, n
        z = z * (dd(2.0_dp * real(k, dp)) / (2.0_dp * real(k, dp) + 1.0_dp))
    end do
    call moment(real(n, dp), real(n, dp), z, 0, 1.0e-28_dp)
end do
! From the last exponent that takes the finite product to the first one that does not.
call raised(64.0_dp, -0.3_dp, 1.0e-29_dp)
call raised(64.0_dp, 3.7_dp, 1.0e-29_dp)
call raised(64.0_dp, 700.25_dp, 1.0e-28_dp)
call raised(1024.0_dp, 0.0_dp, 1.0e-28_dp)
call raised(1024.0_dp, 5.0_dp, 1.0e-28_dp)

! Fixed nodes for the Legendre weight: 2/n**2 (Radau) and 2/(n(n-1)) (Lobatto).
do n = 2, 402, 100
    call end_weight(n - 1, 0, dd(2.0_dp) / (real(n, dp) * real(n, dp)))
    call end_weight(n - 2, 1, dd(2.0_dp) / (real(n, dp) * real(n - 1, dp)))
end do

if (failed > 0) error stop "test_dd FAILED"
print '(A)', "test_dd PASSED"

contains

subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) return
    print '(A,A)', "FAIL ", what
    failed = failed + 1
end subroutine expect

!> Relative error of z, or its size when the reference is zero.
subroutine near(z, ref, tol, what)
    type(dd_t), intent(in) :: z, ref
    real(dp), intent(in) :: tol
    character(len=*), intent(in) :: what
    type(dd_t) :: gap
    real(dp) :: err
    gap = z - ref
    err = abs(gap%hi)
    if (abs(ref%hi) > 0.0_dp) err = err / abs(ref%hi)
    print '(A32,ES10.2)', what, err
    call expect(err <= tol, what)
end subroutine near

!> The kernels with one renormalisation against separate operations.
!>
!> With u**2 = 2**-106 a fused result is within 19 u**2 of the sum of the two
!> magnitudes. The separate operations add 7 u**2 for a product and 3 u**2 for the
!> sum, so the two agree to 29 u**2, also when the terms cancel.
subroutine check_fused()
    type(dd_t) :: a, b, x, y
    real(dp) :: worst
    integer :: k
    worst = 0.0_dp
    do k = 4, 40000, 4
        a = operand(k)
        x = operand(k + 1)
        b = operand(k + 2)
        y = operand(k + 3)
        if (mod(k, 8) == 0) y = dd_scale(y, -50) - (a * x) / b
        worst = max(worst, distance(dd_dot2(a, x, b, y), a * x, b * y))
        if (mod(k, 8) == 0) y = b * y
        worst = max(worst, distance(dd_muladd(a, x, y), a * x, y))
        worst = max(worst, distance(dd_muladd(a, x%hi, y), a * x%hi, y))
    end do
    print '(A32,ES10.2)', "fused kernels", worst
    call expect(worst <= 29.5_dp * 2.0_dp**(-106), "fused kernels")
end subroutine check_fused

!> A number with two full words, its sign and size taken from k.
function operand(k) result(z)
    integer, intent(in) :: k
    type(dd_t) :: z
    real(dp) :: s
    s = cos(real(k, dp))
    z = dd_scale(dd(s, 0.49_dp * spacing(s) * sin(3.0_dp * real(k, dp))), mod(7 * k, 41) - 20)
end function operand

!> Distance of z from p + q over the sum of their magnitudes.
real(dp) function distance(z, p, q)
    type(dd_t), intent(in) :: z, p, q
    type(dd_t) :: gap
    gap = z - (p + q)
    distance = abs(gap%hi) / (abs(p%hi) + abs(q%hi))
end function distance

subroutine moment(alpha, beta, ref, shift, tol)
    real(dp), intent(in) :: alpha, beta, tol
    type(dd_t), intent(in) :: ref
    integer, intent(in) :: shift
    type(dd_t) :: m
    character(len=40) :: what
    integer :: e
    logical :: ok
    call jacobi_moment(dd(alpha), dd(beta), m, e, ok)
    write (what, '(A,2ES11.3)') "moment", alpha, beta
    call expect(ok, what)
    call near(dd_scale(m, e - shift), ref, tol, trim(what))
end subroutine moment

!> mu0(a+1, b) = mu0(a, b) 2 (a+1) / (a+b+2).
subroutine raised(alpha, beta, tol)
    real(dp), intent(in) :: alpha, beta, tol
    type(dd_t) :: a, low, high
    character(len=40) :: what
    integer :: e_low, e_high
    logical :: ok_low, ok_high
    a = dd(alpha)
    call jacobi_moment(a, dd(beta), low, e_low, ok_low)
    call jacobi_moment(a + 1.0_dp, dd(beta), high, e_high, ok_high)
    write (what, '(A,2F9.2)') "raised", alpha, beta
    call expect(ok_low .and. ok_high, what)
    low = low * ((a + 1.0_dp) * 2.0_dp / (a + beta + 2.0_dp))
    call near(dd_scale(high, e_high - e_low), low, tol, trim(what))
end subroutine raised

subroutine end_weight(free, both, ref)
    integer, intent(in) :: free, both
    type(dd_t), intent(in) :: ref
    type(dd_t) :: m
    character(len=40) :: what
    integer :: e
    logical :: ok
    call jacobi_end_weight(free, dd(0.0_dp), dd(0.0_dp), both, m, e, ok)
    write (what, '(A,2I5)') "end weight", free, both
    call expect(ok, what)
    call near(dd_scale(m, e), ref, 1.0e-28_dp, trim(what))
end subroutine end_weight

!> 2**(2**-40), by forty square roots.
function root_of_two_power() result(z)
    type(dd_t) :: z
    integer :: k
    z = dd(2.0_dp)
    do k = 1, 40
        z = dd_sqrt(z)
    end do
end function root_of_two_power

!> A positive decimal number with a point.
function decimal(text) result(z)
    character(len=*), intent(in) :: text
    type(dd_t) :: z, power
    integer :: i
    logical :: after
    z = dd(0.0_dp)
    power = dd_one
    after = .false.
    do i = 1, len(text)
        if (text(i:i) == ".") then
            after = .true.
            cycle
        end if
        z = z * 10.0_dp + real(iachar(text(i:i)) - iachar("0"), dp)
        if (after) power = power * 10.0_dp
    end do
    z = z / power
end function decimal

end program test_dd
