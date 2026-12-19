! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief Module for computing Gauss-Jacobi quadrature nodes and weights using the Golub-Welsch (GW) method
!> @details The implementation is based on the Golub-Welsch method as used in chebfun (https://chebfun.org) and references:
!>   [1] G. H. Golub and J. A. Welsch, "Calculation of Gauss quadrature
!>       rules", Math. Comp. 23:221-230, 1969.
!>   [2] N. Hale and A. Townsend, "Fast computation of Gauss-Jacobi
!>       quadrature nodes and weights", SISC, 2012.
!>   [3] Kautsky, J., Elhay, S. Calculation of the weights of interpolatory
!>   quadratures. Numer. Math. 40, 407-422 (1982).
!>   https://doi.org/10.1007/BF01396453
module gjp_gw
use gjp_types, only: dp, gjp_sparse_matrix
use gjp_lapack, only: DSTEQR
use gjp_common, only: jacobi_matrix
use gjp_rec, only: gjp_mu0_times_qsq
implicit none
contains

!> @brief Computes the zeros and weights for Gauss-Jacobi quadrature.
!>
!> This subroutine computes the zeros (`x`) and weights (`w`) for Gauss-Jacobi quadrature
!> by diagonalizing the Jacobi matrix. The solution involves finding the eigenvalues of the Jacobi matrix,
!> which are the roots of the Jacobi polynomial. Since the Jacobi matrix is a symmetric tridiagonal matrix,
!> the LAPACK DSTEQR routine is used, utilizing its specific form for tridiagonal matrices.
!>
!> The Jacobi matrix is represented as:
!> \f[
!> J = \begin{bmatrix}
!>   \alpha & \beta  & 0      & \cdots & 0      \\
!>   \beta  & \alpha & \beta  & \cdots & 0      \\
!>   \vdots & \vdots & \ddots & \ddots & \vdots \\
!>   0      & 0      & \cdots & \beta  & \alpha
!> \end{bmatrix}
!> \f]
!>
!> `Z` is initialized as the identity matrix, and the eigenvectors are used to compute the wts.
!>
!> @param[in] npts Number of x
!> @param[in] alpha parameter for Jacobi polynomials
!> @param[in] beta parameter for Jacobi polynomials
!> @param[out] x Zeros of Jacobi polynomials
!> @param[out] wts weights for Gauss-Jacobi quadrature
subroutine gauss_jacobi_gw(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    type(gjp_sparse_matrix) :: jacobi_mat
    ! n = 1 has no subdiagonal and no DSTEQR workspace. Keep both arrays
    ! length >= 1: DSTEQR references WORK(1), and a zero-sized E is not a
    ! valid LAPACKE pointer.
    real(dp) :: diagonal_elements(npts), &
                off_diagonal_elements(max(1, npts - 1)), &
                eigenvectors(npts, npts), &
                workspace(max(1, 2 * npts - 2))
    integer :: computation_info, i

    if (npts == 1) then
        x(1) = (beta - alpha) / ((1.0_dp + alpha) + (1.0_dp + beta))
        wts(1) = gjp_mu0_times_qsq(alpha, beta, 1.0_dp)
        return
    end if

    jacobi_mat = jacobi_matrix(npts, alpha, beta)

    ! Extract diagonal and off-diagonal elements
    diagonal_elements = jacobi_mat%diagonal(1:npts)
    off_diagonal_elements = 0.0_dp
    if (npts > 1) then
        off_diagonal_elements(1:npts - 1) = jacobi_mat%off_diagonal(1:npts - 1)
    end if

    ! Initialize eigenvectors as identity matrix
    eigenvectors = 0.0_dp
    do i = 1, npts
        eigenvectors(i, i) = 1.0_dp
    end do

    ! Diagonalize the Jacobi matrix using DSTEQR.
    call DSTEQR('V', npts, diagonal_elements, off_diagonal_elements, &
                eigenvectors, npts, workspace, computation_info)

    if (computation_info /= 0) then
        write (*, *) 'Error in DSTEQR, info:', computation_info
        error stop
    end if

    ! The eigenvalues are the nodes
    x = diagonal_elements
    ! Golub-Welsch: mu0 * q1^2, with q1 the first component of a unit eigenvector.
    do i = 1, npts
        wts(i) = gjp_mu0_times_qsq(alpha, beta, abs(eigenvectors(1, i)))
    end do

end subroutine gauss_jacobi_gw

end module gjp_gw
