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
!>   [1] G. H. Golub and J. H. Welsch, "Calculation of Gauss quadrature
!>       rules", Math. Comp. 23:221-230, 1969.
!>       https://doi.org/10.1090/S0025-5718-69-99647-1
!>   [2] N. Hale and A. Townsend, "Fast and accurate computation of
!>       Gauss-Legendre and Gauss-Jacobi quadrature nodes and weights",
!>       SIAM J. Sci. Comput. 35(2):A652-A674, 2013.
!>       https://doi.org/10.1137/120889873
!>   [3] Kautsky, J., Elhay, S. Calculation of the weights of interpolatory
!>       quadratures. Numer. Math. 40, 407-422 (1982).
!>       https://doi.org/10.1007/BF01396453
module gjp_gw
use gjp_types, only: dp, gjp_sparse_matrix, GJP_ERR_BOUNDS
use gjp_lapack, only: DSTEQR
use gjp_common, only: jacobi_matrix, golub_welsch_weights
implicit none
private
public :: gauss_jacobi_gw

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
!> @param[out] ierr 0, or 7 when DSTEQR does not converge or the zeroth moment is
!>             above 2**(2**30). Without it those cases stop the program.
subroutine gauss_jacobi_gw(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    type(gjp_sparse_matrix) :: jacobi_mat
    real(dp), allocatable :: eigenvectors(:, :)
    ! n = 1 has no subdiagonal and no DSTEQR workspace. Keep both arrays
    ! length >= 1: DSTEQR references WORK(1), and a zero-sized E is not a
    ! valid LAPACKE pointer.
    real(dp) :: off_diagonal_elements(max(1, npts - 1)), &
                workspace(max(1, 2 * npts - 2))
    integer :: computation_info, i
    logical :: ok

    jacobi_mat = jacobi_matrix(npts, alpha, beta)
    x = jacobi_mat%diagonal
    off_diagonal_elements = 0.0_dp
    off_diagonal_elements(1:npts - 1) = jacobi_mat%off_diagonal

    ! Initialize eigenvectors as identity matrix
    allocate (eigenvectors(npts, npts))
    eigenvectors = 0.0_dp
    do i = 1, npts
        eigenvectors(i, i) = 1.0_dp
    end do

    ! Diagonalize the Jacobi matrix using DSTEQR. The eigenvalues are the nodes.
    computation_info = 0
    if (npts > 1) then
        call DSTEQR('V', npts, x, off_diagonal_elements, &
                    eigenvectors, npts, workspace, computation_info)
    end if
    ok = computation_info == 0
    if (ok) call golub_welsch_weights(alpha, beta, eigenvectors(1, :), wts, ok)
    if (present(ierr)) then
        ierr = merge(0, int(GJP_ERR_BOUNDS), ok)
    else if (.not. ok) then
        error stop "gw: DSTEQR did not converge or the zeroth moment overflows"
    end if
end subroutine gauss_jacobi_gw

end module gjp_gw
