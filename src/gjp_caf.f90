! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Coarray Fortran helpers and multi-rule batching.
!>
!> Single-rule node/index CAF: rec_caf, sturm_caf, glr_caf, bogaert_caf, algo665_dc_caf.
!> Batch CAF partitions independent *rules* (α/β) across images for every kernel.
module gjp_caf
use gjp_types, only: dp
use gjp_images, only: caf_root_owner, caf_owns_index, caf_share
use gjp_methods, only: run_method, resolve_method, serial_method, method_len, GJP_ERR_METHOD
implicit none

private
public :: caf_root_owner, caf_owns_index
public :: gauss_jacobi_batch_caf

contains

!> Compute nbatch independent rules, partitioning batch indices across images.
!>
!> Every rule is computed by one image with the serial kernel, so a name ending
!> in _caf means the same as the name without it.
!>
!> @param[in] npts Number of nodes of every rule.
!> @param[in] nbatch Number of rules.
!> @param[in] alphas Exponents of 1-x, one for each rule.
!> @param[in] betas Exponents of 1+x, one for each rule.
!> @param[out] xs Nodes, column i for rule i. Every image gets all columns.
!> @param[out] wts Weights in the same order.
!> @param[in] method Any method of gauss_jacobi_rule; blank or "auto" selects the
!>            policy for every rule on its own.
!> @param[out] ierr 0, 4 for an unknown method, or the status of the first rule of
!>             an image that failed. Without it a failure stops the program.
subroutine gauss_jacobi_batch_caf(npts, nbatch, alphas, betas, xs, wts, method, ierr)
    integer, intent(in) :: npts, nbatch
    real(dp), intent(in) :: alphas(nbatch), betas(nbatch)
    real(dp), intent(out) :: xs(npts, nbatch), wts(npts, nbatch)
    character(len=*), intent(in) :: method
    integer, intent(out), optional :: ierr
    character(len=method_len) :: kernel
    integer :: i, st
    logical :: ok

    if (nbatch <= 0) error stop "gauss_jacobi_batch_caf: nbatch must be positive"
    if (npts <= 0) error stop "gauss_jacobi_batch_caf: npts must be positive"

    xs = 0.0_dp
    wts = 0.0_dp
    st = 0
    do i = this_image(), nbatch, num_images()
        kernel = serial_method(resolve_method(method, npts, alphas(i), betas(i)))
        call run_method(kernel, npts, alphas(i), betas(i), xs(:, i), wts(:, i), st)
        if (st /= 0) exit
    end do
    ok = st == 0
    if (num_images() > 1) then
        call caf_share(npts * nbatch, xs, wts, ok)
        call co_max(st)
    end if
    if (present(ierr)) then
        ierr = st
    else if (st == GJP_ERR_METHOD) then
        error stop "gauss_jacobi_batch_caf: unknown method"
    else if (st /= 0) then
        error stop "gauss_jacobi_batch_caf: a rule failed"
    end if
end subroutine gauss_jacobi_batch_caf

end module gjp_caf
