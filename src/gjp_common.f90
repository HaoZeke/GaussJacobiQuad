! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief This module provides utility functions for computing Jacobi matrices and zeroth moments.
!!
!! @details This module contains essential functions for working with Jacobi polynomials. These
!! functions are particularly useful for various numerical methods that utilize Jacobi polynomials.
!! The module provides a function for generating a Jacobi matrix and another for calculating the
!! zeroth moment of Jacobi polynomials.
!!
!! Functions included are:
!! - jacobi_matrix: Generates a Jacobi matrix based on given alpha and beta parameters.
!! - jacobi_zeroeth_moment: Calculates the zeroth moment of Jacobi polynomials.
module gjp_common
use gjp_types, only: dp, gjp_sparse_matrix
use rgsafemath, only: sum2
use, intrinsic :: iso_c_binding, only: c_double
implicit none

private :: c_fma, c_log1p, eft_two_sum, eft_two_prod, dd_add, dd_sub, dd_mul, dd_div
private :: gjp_jacobi_dd_coeffs, gjp_jacobi_dd_eval, gjp_jacobi_weight_from_dd
private :: gjp_stirling_corr, gjp_sab_h, gjp_sum_log_rising, gjp_log_mu
private :: gjp_log_c_stable, gjp_pos_inf, gjp_log_jacobi_weight_c

interface
    pure real(c_double) function c_fma(a, b, c) bind(C, name="fma")
        import :: c_double
        real(c_double), value, intent(in) :: a, b, c
    end function c_fma
    pure real(c_double) function c_log1p(x) bind(C, name="log1p")
        import :: c_double
        real(c_double), value, intent(in) :: x
    end function c_log1p
end interface

contains
!> @brief Computes the Jacobi matrix for given parameters.
!>
!> The Jacobi matrix is computed as:
!> \f[
!> J_{i,j} = \begin{cases}
!>   \alpha & \text{if } i = j \\
!>   \beta  & \text{if } |i-j| = 1 \\
!>   0     & \text{otherwise}
!> \end{cases}
!> \f]
!>
!> @param[in] n Size of the matrix, number of points
!> @param[in] alpha parameter for Jacobi polynomials
!> @param[in] beta parameter for Jacobi polynomials
!> @return A gjp_sparse_matrix representing the Jacobi matrix
function jacobi_matrix(n, alpha, beta) result(jacmat)
    integer, intent(in) :: n ! Size of the matrix, number of points
    real(dp), intent(in) :: alpha, beta
    type(gjp_sparse_matrix) :: jacmat
    integer :: idx
    real(dp) :: ab, abi, a2b2
    real(dp) :: rk, diff, rm1, one_r, inv, d1, d2, base, r, s, sb

    allocate (jacmat%diagonal(n))
    allocate (jacmat%off_diagonal(n - 1))

    ab = alpha + beta
    ! (2*i + alpha + beta)**4 and (beta - alpha)*(alpha + beta) overflow
    ! above about 1e77 while the entries stay O(1) or O(1/sqrt(alpha+beta)).
    if (max(abs(alpha), abs(beta)) > 1.0e60_dp .or. ab > huge(1.0_dp)) then
        if (abs(alpha) >= abs(beta)) then
            diff = beta - alpha
            rm1 = diff / alpha
            one_r = 2.0_dp + rm1
            inv = 1.0_dp / alpha
            base = alpha
            r = 1.0_dp + rm1
        else
            diff = alpha - beta
            rm1 = -diff / beta
            one_r = 2.0_dp + diff / beta
            inv = 1.0_dp / beta
            base = beta
            r = 1.0_dp - rm1
        end if
        do idx = 1, n
            rk = real(idx, dp)
            d1 = (2.0_dp * rk - 2.0_dp) * inv + one_r
            d2 = (2.0_dp * rk) * inv + one_r
            jacmat%diagonal(idx) = (rm1 * one_r) / (d1 * d2)
        end do
        if (ab > huge(1.0_dp)) then
            s = 1.0_dp + r
            sb = sqrt(base)
            do idx = 1, n - 1
                rk = real(idx, dp)
                jacmat%off_diagonal(idx) = 2.0_dp * sqrt(rk * r / s) / (s * sb)
            end do
        else
            do idx = 1, n - 1
                rk = real(idx, dp)
                abi = 2.0_dp * rk + ab
                jacmat%off_diagonal(idx) = 2.0_dp * sqrt(rk / (abi - 1.0_dp)) &
                                           * sqrt((rk + alpha) / abi) &
                                           * sqrt((rk + beta) / abi) &
                                           * sqrt((rk + ab) / (abi + 1.0_dp))
            end do
        end if
        return
    end if
    abi = (1.0_dp + alpha) + (1.0_dp + beta)
    jacmat%diagonal(1) = (beta - alpha) / abi
    ! n = 1 is a 1x1 Jacobi matrix: off_diagonal has size 0.
    if (n > 1) then
        jacmat%off_diagonal(1) = 4.0_dp * (1.0_dp + alpha) * (1.0_dp + beta) &
                                 / ((abi + 1.0_dp) * abi * abi)
    end if
    a2b2 = (beta - alpha) * ab
    do idx = 2, n
        abi = 2.0_dp * idx + ab
        jacmat%diagonal(idx) = a2b2 / ((abi - 2.0_dp) * abi)
        abi = abi**2
        if (idx < n) then
            jacmat%off_diagonal(idx) = 4.0_dp * idx * (idx + alpha) * (idx + beta) &
                                       * (idx + ab) / ((abi - 1.0_dp) * abi)
        end if
    end do
    jacmat%off_diagonal(1:n - 1) = sqrt(jacmat%off_diagonal(1:n - 1))
end function jacobi_matrix

!> @brief Computes the zeroth moment for Jacobi polynomials.
!>
!> The zeroth moment is computed using the formula:
!> \f[
!> \text{zmom} = 2^{(\alpha + \beta + 1)} \frac{\Gamma(\alpha + 1) \Gamma(\beta + 1)}{\Gamma(2 + \alpha + \beta)}
!> \f]
!> Where \f$\Gamma\f$ is the gamma function.
!>
!> @param[in] alpha parameter for Jacobi polynomials
!> @param[in] beta parameter for Jacobi polynomials
!> @return The zeroth moment value
!> @note The zeroth moment should always be positive
function jacobi_zeroeth_moment(alpha, beta) result(zmom)
    real(dp), intent(in) :: alpha, beta
    real(dp) :: zmom
    real(dp) :: ap1, bp1, abi

    ! (1+a)+(1+b) is a+b+2 without cancellation when both parameters
    ! approach -1. For max(1+a,1+b) >= 512 and both arguments at least 8,
    ! the four log_gamma terms cancel O(a log a). a=b=1e16 then returns
    ! about 1e55 instead of sqrt(pi/(a+1)) ~ 1.77e-8, and a=b=huge
    ! returns NaN. Below the threshold the original expression is kept.
    ap1 = 1.0_dp + alpha
    bp1 = 1.0_dp + beta
    if (max(ap1, bp1) >= 512.0_dp .and. min(ap1, bp1) >= 8.0_dp) then
        zmom = exp(gjp_log_mu(alpha, beta))
    else
        abi = ap1 + bp1
        zmom = exp((abi - 1.0_dp) * log(2.0_dp) + log_gamma(ap1) &
                   + log_gamma(bp1) - log_gamma(abi))
        ! Finite inputs whose log_gamma difference overflows are +Inf,
        ! not NaN. NaN inputs stay NaN (NaN compares false).
        if (zmom /= zmom .and. alpha == alpha .and. beta == beta) then
            zmom = gjp_pos_inf()
        end if
    end if

    if (zmom <= 0.0_dp) then
        error stop "Zeroth moment is not positive but should be"
    end if
end function jacobi_zeroeth_moment

!> Stable ln of the zeroth moment 2**(a+b+1)*B(a+1,b+1).
!>
!> Direct log_gamma(a+1)+log_gamma(b+1)-log_gamma(a+b+2) cancels
!> O(a log a) once a and b are large. For a=b the moment is about
!> sqrt(pi/(a+1)), which stays normal through a=huge (~1e-154).
!> h below is A*log(A/S)+B*log(B/S)+S*log(2), S=A+B, evaluated
!> without that cancellation. The 7-term Stirling correction is
!> B(2m)/(2m(2m-1)) * z**(1-2m) for m=1..7.
pure real(dp) function gjp_stirling_corr(z) result(s)
    real(dp), intent(in) :: z
    real(dp) :: inv, inv2
    if (.not. (z > 0.0_dp) .or. z > huge(1.0_dp)) then
        s = 0.0_dp
        return
    end if
    inv = 1.0_dp / z
    inv2 = inv * inv
    s = inv * (0.08333333333333333_dp + inv2 * (-0.002777777777777778_dp + inv2 * ( &
        0.0007936507936507937_dp + inv2 * (-0.0005952380952380953_dp + inv2 * ( &
        0.0008417508417508417_dp + inv2 * (-0.0019175269175269176_dp + inv2 * &
        0.00641025641025641_dp))))))
end function gjp_stirling_corr

!> A*log(A/(A+B))+B*log(B/(A+B))+(A+B)*log(2), homogeneous of degree 1.
pure real(dp) function gjp_sab_h(aa, bb) result(sh)
    real(dp), intent(in) :: aa, bb
    real(dp) :: a, b, u, diff, sm, uu, poly, q, h, br
    integer :: e
    if (aa == bb .or. .not. (aa > 0.0_dp .and. bb > 0.0_dp)) then
        sh = 0.0_dp
        return
    end if
    e = 0
    a = aa
    b = bb
    ! Near overflow a one-ulp gap is lost by b/a, and a+b overflows.
    ! Scale only when both operands stay normal (within a factor of two).
    if (max(aa, bb) > 1.0e150_dp .and. max(aa, bb) <= 2.0_dp * min(aa, bb)) then
        e = max(exponent(aa), exponent(bb))
        a = scale(aa, -e)
        b = scale(bb, -e)
    end if
    if (a < b) then
        br = a
        a = b
        b = br
    end if
    br = b / a
    if (br == 0.0_dp) then
        sh = a * log(2.0_dp) + b * (log(b) - log(a)) - b
    else
        u = (1.0_dp - br) / (1.0_dp + br)
        if (u < 1.0e-3_dp) then
            diff = a - b
            sm = a + b
            uu = (diff / sm)**2
            poly = 0.5_dp + uu * (1.0_dp / 12.0_dp + uu * (1.0_dp / 30.0_dp + uu * ( &
                   1.0_dp / 56.0_dp + uu / 90.0_dp)))
            sh = diff * (diff / sm) * poly
        else if (u < 0.5_dp) then
            h = 0.5_dp * c_log1p(-u * u) + 0.5_dp * u * log((1.0_dp + u) / (1.0_dp - u))
            sh = (h * (1.0_dp + br)) * a
        else
            q = br / (1.0_dp + br)
            sh = a * log(2.0_dp * (1.0_dp - q)) + b * log(2.0_dp * q)
        end if
    end if
    sh = scale(sh, e)
end function gjp_sab_h

!> Kahan sum of log(s0+j) for j = 0..n.
pure real(dp) function gjp_sum_log_rising(s0, n) result(sm)
    real(dp), intent(in) :: s0
    integer, intent(in) :: n
    real(dp) :: c, v, t, sj
    integer :: j
    sm = 0.0_dp
    c = 0.0_dp
    do j = 0, n
        sj = s0 + real(j, dp)
        v = log(sj) - c
        t = sm + v
        c = (t - sm) - v
        sm = t
    end do
end function gjp_sum_log_rising

pure real(dp) function gjp_log_mu(alpha, beta) result(lm)
    real(dp), intent(in) :: alpha, beta
    real(dp) :: a, b, sh, sc, sab
    a = 1.0_dp + alpha
    b = 1.0_dp + beta
    sh = gjp_sab_h(a, b)
    sab = a + b
    if (sab > huge(1.0_dp)) then
        sc = gjp_stirling_corr(a) + gjp_stirling_corr(b)
    else
        sc = gjp_stirling_corr(a) + gjp_stirling_corr(b) - gjp_stirling_corr(sab)
    end if
    lm = -log(2.0_dp) + sh + 0.5_dp * log(1.0_dp / a + 1.0_dp / b) &
         + 0.5_dp * log(2.0_dp * acos(-1.0_dp)) + sc
end function gjp_log_mu

!> log(2**(a+b+1) * Gamma(n+a+1)*Gamma(n+b+1) / (Gamma(n+a+b+1)*Gamma(n+1))).
pure real(dp) function gjp_log_c_stable(npts, alpha, beta) result(lc)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp) :: a, b, s, sh, sc, sm, sab, rn
    rn = real(npts, dp)
    a = rn + alpha + 1.0_dp
    b = rn + beta + 1.0_dp
    s = rn + alpha + beta + 1.0_dp
    sh = gjp_sab_h(a, b)
    sab = a + b
    if (sab > huge(1.0_dp)) then
        sc = gjp_stirling_corr(a) + gjp_stirling_corr(b)
    else
        sc = gjp_stirling_corr(a) + gjp_stirling_corr(b) - gjp_stirling_corr(sab)
    end if
    sm = gjp_sum_log_rising(s, npts)
    lc = -(2.0_dp * rn + 1.0_dp) * log(2.0_dp) + sh &
         + 0.5_dp * log(1.0_dp / a + 1.0_dp / b) &
         + 0.5_dp * log(2.0_dp * acos(-1.0_dp)) + sc + sm - log_gamma(rn + 1.0_dp)
end function gjp_log_c_stable

pure real(dp) function gjp_pos_inf() result(y)
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
    y = ieee_value(0.0_dp, ieee_positive_inf)
end function gjp_pos_inf

!> Full log weight constant, including 2**(alpha+beta+1).
!> Uses the existing series or 4-term log_gamma path whenever that path
!> is the one already shipped, and the stable log only when a gamma
!> argument is at least 512 and the centered series gate is false.
real(dp) function gjp_log_jacobi_weight_c(npts, alpha, beta) result(lc)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), parameter :: ln2_dp = 0.693147180559945309417232121458176568_dp
    real(dp) :: rn, a1, b1
    logical :: use_series
    rn = real(npts, dp)
    use_series = rn > 20.0_dp * max(1.0_dp, abs(alpha) + abs(beta)) .or. &
                 (rn >= 100.0_dp .and. rn > 8.0_dp * (abs(alpha) + abs(beta)))
    a1 = rn + alpha + 1.0_dp
    b1 = rn + beta + 1.0_dp
    if ((.not. use_series) .and. max(a1, b1) >= 512.0_dp .and. min(a1, b1) >= 8.0_dp) then
        lc = gjp_log_c_stable(npts, alpha, beta)
    else
        lc = (alpha + beta + 1.0_dp) * ln2_dp + gjp_log_gamma_jacobi_ratio(npts, alpha, beta)
    end if
    if (lc /= lc .and. alpha == alpha .and. beta == beta) lc = gjp_pos_inf()
end function gjp_log_jacobi_weight_c

!> Cancellation-free log-gamma ratio for Gauss-Jacobi weight normalization:
!>   ln(Gamma(n+a+1)*Gamma(n+b+1) / (Gamma(n+a+b+1)*Gamma(n+1)))
!>
!> Uses the SymPy-verified centered Stirling odd-power series around
!> M = n + (a + b + 1)/2 through M^(-9) for large n (where naive 4-term
!> log_gamma loses > 10 digits to cancellation) and rgsafemath sum2 of
!> log_gamma terms for small n.
real(dp) function gjp_log_gamma_jacobi_ratio(npts, alpha, beta) result(lr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp) :: rn, m_val, u, u2, a2, b2, c3, c5, c7, c9
    real(dp) :: terms(4)

    if (abs(alpha) <= 0.0_dp .or. abs(beta) <= 0.0_dp) then
        lr = 0.0_dp
        return
    end if

    rn = real(npts, dp)
    ! Second clause covers n=1000, a=b=50, where 4-term log_gamma
    ! still loses about 1e-12 and the M^-9 series is already ~1e-15.
    if (rn > 20.0_dp * max(1.0_dp, abs(alpha) + abs(beta)) .or. &
        (rn >= 100.0_dp .and. rn > 8.0_dp * (abs(alpha) + abs(beta)))) then
        m_val = rn + 0.5_dp * (alpha + beta + 1.0_dp)
        u = 1.0_dp / m_val
        u2 = u * u
        a2 = alpha * alpha
        b2 = beta * beta
        c3 = (a2 + b2 - 1.0_dp) / 12.0_dp
        c5 = (3.0_dp * a2 * a2 + 10.0_dp * a2 * b2 - 10.0_dp * a2 &
              + 3.0_dp * b2 * b2 - 10.0_dp * b2 + 7.0_dp) / 240.0_dp
        c7 = (3.0_dp * a2**3 + 21.0_dp * a2 * a2 * b2 - 21.0_dp * a2 * a2 &
              + 21.0_dp * a2 * b2 * b2 - 70.0_dp * a2 * b2 + 49.0_dp * a2 &
              + 3.0_dp * b2**3 - 21.0_dp * b2 * b2 + 49.0_dp * b2 - 31.0_dp) / 1344.0_dp
        c9 = (5.0_dp * a2**4 + 60.0_dp * a2**3 * b2 - 60.0_dp * a2**3 &
              + 126.0_dp * a2 * a2 * b2 * b2 - 420.0_dp * a2 * a2 * b2 + 294.0_dp * a2 * a2 &
              + 60.0_dp * a2 * b2**3 - 420.0_dp * a2 * b2 * b2 + 980.0_dp * a2 * b2 &
              - 620.0_dp * a2 + 5.0_dp * b2**4 - 60.0_dp * b2**3 &
              + 294.0_dp * b2 * b2 - 620.0_dp * b2 + 381.0_dp) / 11520.0_dp
        lr = -(alpha * beta) * u * (1.0_dp + u2 * (c3 + u2 * (c5 + u2 * (c7 + u2 * c9))))
    else
        terms(1) = log_gamma(rn + alpha + 1.0_dp)
        terms(2) = log_gamma(rn + beta + 1.0_dp)
        terms(3) = -log_gamma(rn + alpha + beta + 1.0_dp)
        terms(4) = -log_gamma(rn + 1.0_dp)
        lr = sum2(terms)
    end if
end function gjp_log_gamma_jacobi_ratio

!> Weights C / ((1 - x^2) P'(x)^2) with a double-double Jacobi derivative.
!>
!> Binary64 three-term recurrence cancels near the endpoints (subtracted
!> terms agree through ~12 digits at n = 64, beta ~ -0.5). DLMF 18.9.15
!> then loses several ulps in P', and both the recurrence and GLR rules
!> miss Golub-Welsch weights by about 2e-14. Coefficients and the
!> recurrence are accumulated with Knuth two_sum and an IEEE-fma two_prod.
!> One Newton step evaluates (1 - x^2) and P' at the root rather than at
!> the rounded node.
subroutine gjp_jacobi_weights(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta, x(npts)
    real(dp), intent(out) :: wts(npts)
    real(dp), allocatable :: cb_h(:), cb_l(:), cc_h(:), cc_l(:), cd_h(:), cd_l(:)
    real(dp) :: log_c, c_wt, amb, ab2, lam
    integer :: idx, nm1

    if (npts <= 0) return
    if (npts == 1) then
        wts(1) = jacobi_zeroeth_moment(alpha, beta)
        return
    end if

    log_c = gjp_log_jacobi_weight_c(npts, alpha, beta)
    if (abs(log_c) < 600.0_dp) then
        c_wt = exp(log_c)
    else
        c_wt = 0.0_dp
    end if
    amb = alpha - beta
    ab2 = alpha + beta + 2.0_dp
    lam = real(npts, dp) * (real(npts, dp) + alpha + beta + 1.0_dp)
    nm1 = npts - 1
    allocate (cb_h(nm1), cb_l(nm1), cc_h(nm1), cc_l(nm1), cd_h(nm1), cd_l(nm1))
    call gjp_jacobi_dd_coeffs(npts, alpha, beta, cb_h, cb_l, cc_h, cc_l, cd_h, cd_l)

    do idx = 1, npts
        wts(idx) = gjp_jacobi_weight_from_dd(x(idx), npts, alpha, beta, &
                                             cb_h, cb_l, cc_h, cc_l, cd_h, cd_l, &
                                             log_c, c_wt, amb, ab2, lam)
    end do
    deallocate (cb_h, cb_l, cc_h, cc_l, cd_h, cd_l)
end subroutine gjp_jacobi_weights

!> Compute double-double Jacobi weights for a selected subset of node indices.
!> Costs O(size(indices) * npts), keeping O(n) GLR fast when refreshing only
!> endpoint / fallback nodes for large npts.
subroutine gjp_jacobi_weights_subset(npts, alpha, beta, x, indices, m_idx, wts)
    integer, intent(in) :: npts, m_idx
    real(dp), intent(in) :: alpha, beta, x(npts)
    integer, intent(in) :: indices(m_idx)
    real(dp), intent(inout) :: wts(npts)
    real(dp), allocatable :: cb_h(:), cb_l(:), cc_h(:), cc_l(:), cd_h(:), cd_l(:)
    real(dp) :: log_c, c_wt, amb, ab2, lam
    integer :: j, idx, nm1

    if (npts <= 0 .or. m_idx <= 0) return
    if (npts == 1) then
        wts(1) = jacobi_zeroeth_moment(alpha, beta)
        return
    end if

    log_c = gjp_log_jacobi_weight_c(npts, alpha, beta)
    if (abs(log_c) < 600.0_dp) then
        c_wt = exp(log_c)
    else
        c_wt = 0.0_dp
    end if
    amb = alpha - beta
    ab2 = alpha + beta + 2.0_dp
    lam = real(npts, dp) * (real(npts, dp) + alpha + beta + 1.0_dp)
    nm1 = npts - 1
    allocate (cb_h(nm1), cb_l(nm1), cc_h(nm1), cc_l(nm1), cd_h(nm1), cd_l(nm1))
    call gjp_jacobi_dd_coeffs(npts, alpha, beta, cb_h, cb_l, cc_h, cc_l, cd_h, cd_l)

    do j = 1, m_idx
        idx = indices(j)
        if (idx >= 1 .and. idx <= npts) then
            wts(idx) = gjp_jacobi_weight_from_dd(x(idx), npts, alpha, beta, &
                                                 cb_h, cb_l, cc_h, cc_l, cd_h, cd_l, &
                                                 log_c, c_wt, amb, ab2, lam)
        end if
    end do
    deallocate (cb_h, cb_l, cc_h, cc_l, cd_h, cd_l)
end subroutine gjp_jacobi_weights_subset

!> Single-node double-double log|P_n'(x)| for seeding O(n) GLR marching.
subroutine gjp_jacobi_dd_log_der_one(xi, npts, alpha, beta, ld_out)
    real(dp), intent(in) :: xi, alpha, beta
    integer, intent(in) :: npts
    real(dp), intent(out) :: ld_out
    real(dp), parameter :: ln2_dp = 0.693147180559945309417232121458176568_dp
    real(dp), allocatable :: cb_h(:), cb_l(:), cc_h(:), cc_l(:), cd_h(:), cd_l(:)
    real(dp) :: pp, p, one_h, one_l, one, dx, pp_use, ode_c, om_try
    real(dp) :: corr_h, corr_l, om_h, om_l, amb, ab2, lam
    integer :: eshift, nm1

    if (npts <= 1) then
        ld_out = log(abs(0.5_dp * ((1.0_dp + alpha) + (1.0_dp + beta))))
        return
    end if
    nm1 = npts - 1
    allocate (cb_h(nm1), cb_l(nm1), cc_h(nm1), cc_l(nm1), cd_h(nm1), cd_l(nm1))
    call gjp_jacobi_dd_coeffs(npts, alpha, beta, cb_h, cb_l, cc_h, cc_l, cd_h, cd_l)
    call gjp_jacobi_dd_eval(xi, npts, alpha, beta, cb_h, cb_l, cc_h, cc_l, &
                            cd_h, cd_l, pp, eshift, one_h, one_l, p)
    deallocate (cb_h, cb_l, cc_h, cc_l, cd_h, cd_l)
    one = one_h + one_l
    pp_use = pp
    if (pp /= 0.0_dp .and. one > 0.0_dp) then
        dx = -p / pp
        if (abs(dx) <= 1.0e-4_dp) then
            amb = alpha - beta
            ab2 = alpha + beta + 2.0_dp
            lam = real(npts, dp) * (real(npts, dp) + alpha + beta + 1.0_dp)
            call dd_mul(2.0_dp * xi + dx, 0.0_dp, dx, 0.0_dp, corr_h, corr_l)
            call dd_sub(one_h, one_l, corr_h, corr_l, om_h, om_l)
            om_try = om_h + om_l
            if (om_try > 0.0_dp) then
                ode_c = (amb + ab2 * xi) / one
                pp_use = pp + dx * (ode_c * pp - lam * p / one)
                if (abs(om_try - one) > 1.0e-18_dp * max(one, 1.0e-30_dp)) then
                    ode_c = (amb + ab2 * (xi + dx)) / om_try
                    pp_use = pp + dx * (ode_c * pp - lam * p / om_try)
                end if
            end if
        end if
    end if
    ld_out = log(max(abs(pp_use), tiny(1.0_dp))) + real(eshift, dp) * ln2_dp
end subroutine gjp_jacobi_dd_log_der_one

pure real(dp) function gjp_jacobi_weight_from_dd(xi, npts, alpha, beta, &
                                                 cb_h, cb_l, cc_h, cc_l, cd_h, cd_l, &
                                                 log_c, c_wt, amb, ab2, lam) result(w)
    real(dp), intent(in) :: xi, alpha, beta, log_c, c_wt, amb, ab2, lam
    integer, intent(in) :: npts
    real(dp), intent(in) :: cb_h(*), cb_l(*), cc_h(*), cc_l(*), cd_h(*), cd_l(*)
    real(dp), parameter :: ln2_dp = 0.693147180559945309417232121458176568_dp
    real(dp) :: pp, p, one_h, one_l, one, om, om_try, dx, pp_use, ode_c
    real(dp) :: corr_h, corr_l, om_h, om_l
    integer :: eshift

    call gjp_jacobi_dd_eval(xi, npts, alpha, beta, cb_h, cb_l, cc_h, cc_l, &
                            cd_h, cd_l, pp, eshift, one_h, one_l, p)
    one = one_h + one_l
    pp_use = pp
    om = one
    if (pp /= 0.0_dp .and. one > 0.0_dp) then
        dx = -p / pp
        if (abs(dx) <= 1.0e-4_dp) then
            call dd_mul(2.0_dp * xi + dx, 0.0_dp, dx, 0.0_dp, corr_h, corr_l)
            call dd_sub(one_h, one_l, corr_h, corr_l, om_h, om_l)
            om_try = om_h + om_l
            if (om_try > 0.0_dp) then
                ode_c = (amb + ab2 * xi) / one
                pp_use = pp + dx * (ode_c * pp - lam * p / one)
                if (abs(om_try - one) > 1.0e-18_dp * max(one, 1.0e-30_dp)) then
                    ode_c = (amb + ab2 * (xi + dx)) / om_try
                    pp_use = pp + dx * (ode_c * pp - lam * p / om_try)
                end if
                om = om_try
            end if
        end if
    end if
    if (eshift == 0 .and. abs(log_c) < 600.0_dp .and. abs(pp_use) < 1.0e140_dp &
        .and. om > 0.0_dp .and. pp_use /= 0.0_dp) then
        w = c_wt / ((om * pp_use) * pp_use)
    else if (om > 0.0_dp .and. pp_use /= 0.0_dp) then
        w = exp(log_c - log(om) - 2.0_dp * log(abs(pp_use)) &
                - 2.0_dp * real(eshift, dp) * ln2_dp)
    else
        w = 0.0_dp
    end if
end function gjp_jacobi_weight_from_dd

!> Knuth TwoSum. Exact for binary64 inputs under IEEE round-to-nearest.
pure subroutine eft_two_sum(a, b, s, e)
    real(dp), intent(in) :: a, b
    real(dp), intent(out) :: s, e
    real(dp) :: t
    s = a + b
    t = s - a
    e = (a - (s - t)) + (b - t)
end subroutine eft_two_sum

!> Error of a rounded product via C99 fma (exact across gfortran 11-16, ifx, flang).
pure subroutine eft_two_prod(a, b, p, e)
    real(dp), intent(in) :: a, b
    real(dp), intent(out) :: p, e
    p = a * b
    e = c_fma(a, b, -p)
end subroutine eft_two_prod

pure subroutine dd_add(ah, al, bh, bl, ch, cl)
    real(dp), intent(in) :: ah, al, bh, bl
    real(dp), intent(out) :: ch, cl
    real(dp) :: s, e
    call eft_two_sum(ah, bh, s, e)
    e = e + (al + bl)
    call eft_two_sum(s, e, ch, cl)
end subroutine dd_add

pure subroutine dd_sub(ah, al, bh, bl, ch, cl)
    real(dp), intent(in) :: ah, al, bh, bl
    real(dp), intent(out) :: ch, cl
    call dd_add(ah, al, -bh, -bl, ch, cl)
end subroutine dd_sub

pure subroutine dd_mul(ah, al, bh, bl, ch, cl)
    real(dp), intent(in) :: ah, al, bh, bl
    real(dp), intent(out) :: ch, cl
    real(dp) :: p, e, t1, t2
    call eft_two_prod(ah, bh, p, e)
    ! ah*bl + al*bh is an FMA candidate under gfortran -ffp-contract=fast
    ! (fpm -O3). c_fma(x, y, 0) is the IEEE rounded product, so the adds
    ! below are not fused. dd_div residuals go through dd_mul and dd_sub
    ! and contain no a*b-c expression.
    t1 = c_fma(ah, bl, 0.0_dp)
    t2 = c_fma(al, bh, 0.0_dp)
    t1 = t1 + t2
    e = e + t1
    call eft_two_sum(p, e, ch, cl)
end subroutine dd_mul

pure subroutine dd_div(ah, al, bh, bl, ch, cl)
    real(dp), intent(in) :: ah, al, bh, bl
    real(dp), intent(out) :: ch, cl
    real(dp) :: q1, q2, q3, ph, pl, rh, rl, rh2, rl2, s, e
    q1 = ah / bh
    call dd_mul(q1, 0.0_dp, bh, bl, ph, pl)
    call dd_sub(ah, al, ph, pl, rh, rl)
    q2 = rh / bh
    call dd_mul(q2, 0.0_dp, bh, bl, ph, pl)
    call dd_sub(rh, rl, ph, pl, rh2, rl2)
    q3 = (rh2 + rl2) / bh
    call eft_two_sum(q1, q2, s, e)
    call eft_two_sum(s, e + q3, ch, cl)
end subroutine dd_div

!> Double-double three-term coefficients, k = 1 .. npts-1.
pure subroutine gjp_jacobi_dd_coeffs(npts, alpha, beta, cb_h, cb_l, cc_h, cc_l, cd_h, cd_l)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: cb_h(*), cb_l(*), cc_h(*), cc_l(*), cd_h(*), cd_l(*)
    real(dp) :: ab_h, ab_l, amb_h, amb_l, rk, kp1
    real(dp) :: tw_h, tw_l, tw1_h, tw1_l, tw2_h, tw2_l
    real(dp) :: kab_h, kab_l, den1_h, den1_l, den_h, den_l
    real(dp) :: num_h, num_l, ka_h, ka_l, kb_h, kb_l, t_h, t_l
    integer :: k

    call eft_two_sum(alpha, beta, ab_h, ab_l)
    call eft_two_sum(alpha, -beta, amb_h, amb_l)
    do k = 1, npts - 1
        rk = real(k, dp)
        kp1 = rk + 1.0_dp
        call dd_add(2.0_dp * rk, 0.0_dp, ab_h, ab_l, tw_h, tw_l)
        call dd_add(kp1, 0.0_dp, ab_h, ab_l, kab_h, kab_l)
        call dd_add(tw_h, tw_l, 1.0_dp, 0.0_dp, tw1_h, tw1_l)
        call dd_add(tw_h, tw_l, 2.0_dp, 0.0_dp, tw2_h, tw2_l)
        call dd_mul(kp1, 0.0_dp, kab_h, kab_l, den1_h, den1_l)
        ! c_c = (tw+1)*(tw+2) / (2*(k+1)*(k+ab+1))
        call dd_mul(tw1_h, tw1_l, tw2_h, tw2_l, num_h, num_l)
        call dd_mul(2.0_dp * kp1, 0.0_dp, kab_h, kab_l, den_h, den_l)
        call dd_div(num_h, num_l, den_h, den_l, cc_h(k), cc_l(k))
        ! c_d = (k+a)*(k+b)*(tw+2) / ((k+1)*(k+ab+1)*tw)
        call eft_two_sum(rk, alpha, ka_h, ka_l)
        call eft_two_sum(rk, beta, kb_h, kb_l)
        call dd_mul(ka_h, ka_l, kb_h, kb_l, t_h, t_l)
        call dd_mul(t_h, t_l, tw2_h, tw2_l, num_h, num_l)
        call dd_mul(den1_h, den1_l, tw_h, tw_l, den_h, den_l)
        call dd_div(num_h, num_l, den_h, den_l, cd_h(k), cd_l(k))
        ! c_b = (tw+1)*(a-b)*(a+b) / (2*(k+1)*(k+ab+1)*tw)
        call dd_mul(amb_h, amb_l, ab_h, ab_l, t_h, t_l)
        call dd_mul(tw1_h, tw1_l, t_h, t_l, num_h, num_l)
        call dd_mul(den1_h, den1_l, tw_h, tw_l, den_h, den_l)
        call dd_mul(den_h, den_l, 2.0_dp, 0.0_dp, t_h, t_l)
        call dd_div(num_h, num_l, t_h, t_l, cb_h(k), cb_l(k))
    end do
end subroutine gjp_jacobi_dd_coeffs

!> Scaled P_n'(x) at a binary64 node. pp_true = pp * 2**eshift.
!> one_h + one_l = (1 - x)*(1 + x) in double-double. p is the scaled P_n(x).
pure subroutine gjp_jacobi_dd_eval(x, npts, alpha, beta, cb_h, cb_l, cc_h, cc_l, &
                                   cd_h, cd_l, pp, eshift, one_h, one_l, p)
    real(dp), intent(in) :: x, alpha, beta
    integer, intent(in) :: npts
    real(dp), intent(in) :: cb_h(*), cb_l(*), cc_h(*), cc_l(*), cd_h(*), cd_l(*)
    real(dp), intent(out) :: pp, one_h, one_l, p
    integer, intent(out) :: eshift
    real(dp) :: ab_h, ab_l, amb_h, amb_l, rn
    real(dp) :: pm_h, pm_l, p_h, p_l, pa_h, pa_l
    real(dp) :: lin0_h, lin0_l, lin_h, lin_l, term_h, term_l, sub_h, sub_l
    real(dp) :: apb2_h, apb2_l, tx_h, tx_l, s_h, s_l
    real(dp) :: two_h, two_l, na0_h, na0_l, na_h, na_l, na1_h, na1_l, nb1_h, nb1_l
    real(dp) :: d_h, d_l, t10_h, t10_l, t1_h, t1_l, t2_h, t2_l
    real(dp) :: num_h, num_l, den_h, den_l, pp_h, pp_l
    integer :: k

    eshift = 0
    rn = real(npts, dp)
    call eft_two_sum(alpha, beta, ab_h, ab_l)
    call eft_two_sum(alpha, -beta, amb_h, amb_l)
    pm_h = 1.0_dp
    pm_l = 0.0_dp
    call dd_add(ab_h, ab_l, 2.0_dp, 0.0_dp, apb2_h, apb2_l)
    call dd_mul(apb2_h, apb2_l, x, 0.0_dp, tx_h, tx_l)
    call dd_add(amb_h, amb_l, tx_h, tx_l, s_h, s_l)
    call dd_mul(s_h, s_l, 0.5_dp, 0.0_dp, p_h, p_l)
    if (npts == 1) then
        pp = 0.5_dp * (alpha + beta + 2.0_dp)
        call dd_mul(1.0_dp - x, 0.0_dp, 1.0_dp + x, 0.0_dp, one_h, one_l)
        p = p_h + p_l
        return
    end if

    do k = 1, npts - 1
        call dd_mul(cc_h(k), cc_l(k), x, 0.0_dp, lin0_h, lin0_l)
        call dd_add(lin0_h, lin0_l, cb_h(k), cb_l(k), lin_h, lin_l)
        call dd_mul(lin_h, lin_l, p_h, p_l, term_h, term_l)
        call dd_mul(cd_h(k), cd_l(k), pm_h, pm_l, sub_h, sub_l)
        call dd_sub(term_h, term_l, sub_h, sub_l, pa_h, pa_l)
        if (abs(pa_h) > 1.0e150_dp) then
            pa_h = scale(pa_h, -500)
            pa_l = scale(pa_l, -500)
            p_h = scale(p_h, -500)
            p_l = scale(p_l, -500)
            eshift = eshift + 500
        else if (pa_h /= 0.0_dp .and. abs(pa_h) < 1.0e-150_dp) then
            pa_h = scale(pa_h, 500)
            pa_l = scale(pa_l, 500)
            p_h = scale(p_h, 500)
            p_l = scale(p_l, 500)
            eshift = eshift - 500
        end if
        pm_h = p_h
        pm_l = p_l
        p_h = pa_h
        p_l = pa_l
    end do

    call dd_add(2.0_dp * rn, 0.0_dp, ab_h, ab_l, two_h, two_l)
    call eft_two_sum(rn, alpha, na1_h, na1_l)
    call eft_two_sum(rn, beta, nb1_h, nb1_l)
    call dd_mul(na1_h, na1_l, nb1_h, nb1_l, na0_h, na0_l)
    call dd_mul(na0_h, na0_l, 2.0_dp, 0.0_dp, na_h, na_l)
    call dd_mul(two_h, two_l, x, 0.0_dp, tx_h, tx_l)
    call dd_sub(amb_h, amb_l, tx_h, tx_l, d_h, d_l)
    call dd_mul(d_h, d_l, p_h, p_l, t10_h, t10_l)
    call dd_mul(t10_h, t10_l, rn, 0.0_dp, t1_h, t1_l)
    call dd_mul(na_h, na_l, pm_h, pm_l, t2_h, t2_l)
    call dd_add(t1_h, t1_l, t2_h, t2_l, num_h, num_l)
    call dd_mul(1.0_dp - x, 0.0_dp, 1.0_dp + x, 0.0_dp, one_h, one_l)
    call dd_mul(one_h, one_l, two_h, two_l, den_h, den_l)
    call dd_div(num_h, num_l, den_h, den_l, pp_h, pp_l)
    pp = pp_h + pp_l
    p = p_h + p_l
end subroutine gjp_jacobi_dd_eval

end module gjp_common
