! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief The Jacobi matrix, the zeroth moment and Golub-Welsch weights.
!!
!! @details What the kernels that solve the tridiagonal eigenvalue problem share.
!! The matrix entries and the moment are formed in double-double by gjp_dd and
!! then rounded, so neither parameters close to -1 nor large ones cost digits.
!!
!! Functions included are:
!! - jacobi_matrix: the symmetric tridiagonal matrix whose eigenvalues are the nodes.
!! - jacobi_zeroeth_moment: the integral of the weight function.
!! - golub_welsch_weights: weights from the first components of the eigenvectors.
!! - gjp_log_gamma_jacobi_ratio: logarithm of a ratio of gamma functions.
module gjp_common
use gjp_types, only: dp, gjp_sparse_matrix
use gjp_dd, only: dd_t, dd, dd_sqrt, jacobi_moment, jacobi_recurrence, jacobi_max_parameter
use rgsafemath, only: sum2
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf
implicit none
private
public :: jacobi_matrix, jacobi_zeroeth_moment, golub_welsch_weights
public :: gjp_log_gamma_jacobi_ratio

contains

!> @brief Computes the Jacobi matrix for given parameters.
!>
!> With \f$s_k = 2k + \alpha + \beta\f$ the entries are
!> \f[
!> J_{k,k} = \frac{\beta^2 - \alpha^2}{s_{k-1} s_k}, \qquad
!> J_{k,k+1}^2 = J_{k+1,k}^2 =
!>   \frac{4k(k+\alpha)(k+\beta)(k+\alpha+\beta)}{s_k^2 (s_k^2 - 1)}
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
    type(dd_t), allocatable :: al(:), be(:)

    allocate (jacmat%diagonal(n), jacmat%off_diagonal(n - 1))
    if (max(alpha, beta) > jacobi_max_parameter) then
        call scaled_entries(n, alpha, beta, jacmat%diagonal, jacmat%off_diagonal)
        return
    end if
    allocate (al(0:n - 1), be(n))
    call jacobi_recurrence(n, dd(alpha), dd(beta), al, be)
    be = dd_sqrt(be)
    jacmat%diagonal = al%hi
    jacmat%off_diagonal = be(1:n - 1)%hi
end function jacobi_matrix

!> Entries for a parameter above jacobi_max_parameter, where a fourth power of
!> alpha + beta overflows and the sum itself may. Every factor is divided by the
!> larger parameter.
pure subroutine scaled_entries(n, alpha, beta, diagonal, off_diagonal)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: diagonal(n), off_diagonal(n - 1)
    real(dp) :: base, root, inv, total, diff, rk, s
    integer :: k
    base = max(alpha, beta)
    root = sqrt(base)
    inv = 1.0_dp / base
    total = 1.0_dp + min(alpha, beta) / base
    diff = (beta - alpha) / base
    do k = 1, n
        rk = real(k, dp)
        s = 2.0_dp * rk * inv + total
        diagonal(k) = diff * total / ((2.0_dp * (rk - 1.0_dp) * inv + total) * s)
        if (k == n) exit
        off_diagonal(k) = 2.0_dp * (sqrt(rk) / root) * (sqrt(rk + alpha) / root) &
                          * (sqrt(rk + beta) / root) * sqrt(rk * inv + total) &
                          / (s * sqrt(s * s - inv * inv))
    end do
end subroutine scaled_entries

!> @brief Computes the zeroth moment for Jacobi polynomials.
!>
!> The zeroth moment is
!> \f[
!> \text{zmom} = 2^{(\alpha + \beta + 1)} \frac{\Gamma(\alpha + 1) \Gamma(\beta + 1)}{\Gamma(2 + \alpha + \beta)}
!> \f]
!> Where \f$\Gamma\f$ is the gamma function. It is the correctly rounded value up
!> to the rounding of a double-double result; see jacobi_moment.
!>
!> @param[in] alpha parameter for Jacobi polynomials
!> @param[in] beta parameter for Jacobi polynomials
!> @return The zeroth moment value, +Inf when it overflows, NaN for a NaN argument
!> @note The zeroth moment should always be positive
function jacobi_zeroeth_moment(alpha, beta) result(zmom)
    real(dp), intent(in) :: alpha, beta
    real(dp) :: zmom
    type(dd_t) :: m
    integer :: e
    logical :: ok

    zmom = alpha + beta
    if (zmom /= zmom) return
    if (alpha <= -1.0_dp .or. beta <= -1.0_dp) then
        error stop "Zeroth moment is not positive but should be"
    end if
    call jacobi_moment(dd(alpha), dd(beta), m, e, ok)
    if (ok) then
        zmom = scale(m%hi, e)
    else
        zmom = ieee_value(zmom, ieee_positive_inf)
    end if
end function jacobi_zeroeth_moment

!> Weights mu0 q(i)**2 from the first components q of unit eigenvectors.
!>
!> Exponents are added as integers, so nothing overflows or underflows unless
!> the weight does.
!>
!> @param[in] alpha Exponent of 1-x.
!> @param[in] beta Exponent of 1+x.
!> @param[in] q First components of the unit eigenvectors.
!> @param[out] wts Weights. One above the range of binary64 is +Inf.
!> @param[out] ok false when the zeroth moment is above 2**(2**30), where every
!>             weight overflows.
!> @param[in] q_exp if given, component i is q(i) * 2**q_exp(i). A weight can be a
!>             normal number where its component is below the range of binary64.
subroutine golub_welsch_weights(alpha, beta, q, wts, ok, q_exp)
    real(dp), intent(in) :: alpha, beta, q(:)
    real(dp), intent(out) :: wts(size(q))
    logical, intent(out) :: ok
    integer, intent(in), optional :: q_exp(size(q))
    type(dd_t) :: m
    integer :: e, total(size(q))
    call jacobi_moment(dd(alpha), dd(beta), m, e, ok)
    if (.not. ok) return
    total = e + 2 * exponent(q)
    if (present(q_exp)) total = total + 2 * q_exp
    wts = scale(m%hi * fraction(q)**2, total)
end subroutine golub_welsch_weights

!> Cancellation-free log-gamma ratio for Gauss-Jacobi weight normalization:
!>   ln(Gamma(n+a+1)*Gamma(n+b+1) / (Gamma(n+a+b+1)*Gamma(n+1)))
!>
!> Uses the SymPy-verified centered Stirling odd-power series around
!> M = n + (a + b + 1)/2 through M^(-9) for large n (where naive 4-term
!> log_gamma loses > 10 digits to cancellation) and rgsafemath sum2 of
!> log_gamma terms for small n.
!>
!> The expansion of a ratio of gamma functions is due to Tricomi and Erdelyi
!> (Pacific J. Math. 1, 1951, doi:10.2140/pjm.1951.1.133). About the right
!> centre, which is M for this ratio, every second power drops out (Fields,
!> Proc. Edinburgh Math. Soc. 15, 1966, doi:10.1017/S0013091500013171).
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

end module gjp_common
