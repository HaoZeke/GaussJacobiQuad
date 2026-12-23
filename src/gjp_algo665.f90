! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief This module provides routines for numerical integration using Gauss-Jacobi quadrature.
!! @details The implementation is based on the GW method as implemented in the GaussJacobiQuad
!! with a modernized version of the implicit QL in Algorithm 655 from ACM Collected Algorithms.
!!
!! References:
!!  - Elhay, S., & Kautsky, J. (1987). Algorithm 655: IQPACK: FORTRAN Subroutines for the Weights
!!    of Interpolatory Quadratures. ACM Transactions on Mathematical Software, 13(4), 399-415.
!!    DOI: 10.1145/35078.214351
!!  - Martin, R. S., & Wilkinson, J. H. (1968). The implicit QL algorithm. Numerische Mathematik, 12(5), 377-383.
!!    DOI: 10.1007/bf02161360
!!  Bibliography: docs/refs.bib (ookcite collection GaussJacobiQuad)
module gjp_algo665
use gjp_types, only: dp, gjp_sparse_matrix, GJP_ERR_BOUNDS
use gjp_imtqlx, only: imtqlx
use gjp_imtqlx_dc, only: imtqlx_dc
use gjp_common, only: jacobi_matrix, golub_welsch_weights
implicit none
private
public :: gauss_jacobi_algo665, gauss_jacobi_algo665_dc

contains

!> @brief Computes the zeros and weights for Gauss-Jacobi quadrature.
!>
!> This subroutine computes the zeros (`x`) and weights (`w`) for Gauss-Jacobi quadrature
!> by diagonalizing the Jacobi matrix. The solution involves finding the eigenvalues of the Jacobi matrix,
!> which are the roots of the Jacobi polynomial. Since the Jacobi matrix is a symmetric tridiagonal matrix,
!> the implicit QL iteration works on its two diagonals.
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
!> The first row of the eigenvector matrix starts as the one of the identity and gives the wts.
!>
!> @param[in] npts Number of x
!> @param[in] alpha parameter for Jacobi polynomials
!> @param[in] beta parameter for Jacobi polynomials
!> @param[out] x Zeros of Jacobi polynomials
!> @param[out] wts weights for Gauss-Jacobi quadrature
!> @param[out] ierr 0, or 7 when the iteration does not converge or the zeroth
!>             moment is above 2**(2**30). Without it those cases stop the program.
subroutine gauss_jacobi_algo665(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    type(gjp_sparse_matrix) :: jacobi_mat
    real(dp) :: off_diagonal_elements(npts), first_row(1, npts)
    logical :: ok

    jacobi_mat = jacobi_matrix(npts, alpha, beta)
    x = jacobi_mat%diagonal
    off_diagonal_elements(1:npts - 1) = jacobi_mat%off_diagonal
    first_row = 0.0_dp
    first_row(1, 1) = 1.0_dp

    ! Diagonalize the Jacobi matrix using the modified implicitly shifted QL method.
    call imtqlx(npts, x, off_diagonal_elements, first_row, ok)
    if (ok) call golub_welsch_weights(alpha, beta, first_row(1, :), wts, ok)
    if (present(ierr)) then
        ierr = merge(0, int(GJP_ERR_BOUNDS), ok)
    else if (.not. ok) then
        error stop "algo665: the QL iteration failed or the zeroth moment overflows"
    end if
end subroutine gauss_jacobi_algo665

!> Same Golub-Welsch / ACM-655 *problem* as gauss_jacobi_algo665, but the
!> tridiagonal eigen-solve is Cuppen divide-and-conquer with imtqlx leaves
!> and (optionally) CAF-parallel secular roots. See scripts/imtqlx_parallel_math.py.
subroutine gauss_jacobi_algo665_dc(npts, alpha, beta, x, wts, use_caf, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    logical, intent(in), optional :: use_caf
    integer, intent(out), optional :: ierr
    type(gjp_sparse_matrix) :: jacobi_mat
    real(dp) :: q1(npts)
    logical :: caf, ok

    caf = .false.
    if (present(use_caf)) caf = use_caf

    jacobi_mat = jacobi_matrix(npts, alpha, beta)
    call imtqlx_dc(npts, jacobi_mat%diagonal, jacobi_mat%off_diagonal, x, q1, caf, ok)
    if (ok) call golub_welsch_weights(alpha, beta, q1, wts, ok)
    if (present(ierr)) then
        ierr = merge(0, int(GJP_ERR_BOUNDS), ok)
    else if (.not. ok) then
        error stop "algo665_dc: the iteration failed or the zeroth moment overflows"
    end if
end subroutine gauss_jacobi_algo665_dc

end module gjp_algo665
