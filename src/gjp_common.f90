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
implicit none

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

    allocate (jacmat%diagonal(n))
    allocate (jacmat%off_diagonal(n - 1))

    ab = alpha + beta
    abi = 2.0_dp + ab
    jacmat%diagonal(1) = (beta - alpha) / abi
    jacmat%off_diagonal(1) = 4.0_dp * (1.0_dp + alpha) * (1.0_dp + beta) &
                             / ((abi + 1.0_dp) * abi * abi)
    a2b2 = beta * beta - alpha * alpha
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
    real(dp) :: ab, abi

    ab = alpha + beta
    abi = 2.0_dp + ab

    zmom = 2.0_dp**(alpha + beta + 1.0_dp) * exp(log_gamma(alpha + 1.0_dp) &
                                                 + log_gamma(beta + 1.0_dp) - log_gamma(abi))

    if (zmom <= 0.0_dp) then
        error stop "Zeroth moment is not positive but should be"
    end if
end function jacobi_zeroeth_moment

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
    if (rn > 20.0_dp * max(1.0_dp, abs(alpha) + abs(beta))) then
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
