! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Method auto-selection policy for GaussJacobiQuad.
!>
!> Empirical Pareto-optimal policy calibrated from paired x86_64 timing + 35-digit
!> mpmath accuracy sweeps (`scripts/bench_dispatch_sweep.py` +
!> `scripts/pysr_dispatch_fit.py`, 91.8% oracle match, 1.018x mean regret).
!> When num_images() > 1 the CAF-capable names are preferred so multi-image
!> runs actually partition work.
!>
!> Single-image:
!>  1. alpha=beta=0 and n >= 21                   -> bogaert    (O(n) asymptotic)
!>  2. abmax >= 12 and n < 25                     -> algo665    (small-n high-ab safety)
!>  3. n >= max(25, 575 - 26.66 * abmax)          -> glr        (O(n) Taylor march)
!>  4. n >= 8                                     -> rec        (SIMD Halley)
!>  5. else (n < 8)                               -> algo665
!>
!> Multi-image: same regimes with *_caf where available
!>  (bogaert_caf, rec_caf, glr_caf, sturm_caf).
module gjp_auto
use gjp_types, only: dp
use gjp_bogaert, only: bogaert_min_n
implicit none

private
public :: select_method_auto, method_is_legendre_only

real(dp), parameter :: ab_small_n_thresh = 12.0_dp
real(dp), parameter :: n_glr_base = 575.0_dp
real(dp), parameter :: n_glr_slope = -26.66_dp
integer, parameter :: n_glr_min = 25
integer, parameter :: n_rec_min = 8

contains

!> Return a deferred-length method string for auto policy.
function select_method_auto(npts, alpha, beta) result(method)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    character(len=:), allocatable :: method
    real(dp) :: abmax, glr_cut
    logical :: multi

    abmax = max(abs(alpha), abs(beta))
    multi = (num_images() > 1)
    glr_cut = max(real(n_glr_min, dp), n_glr_base + n_glr_slope * abmax)

    if (abs(alpha) == 0.0_dp .and. abs(beta) == 0.0_dp .and. npts >= bogaert_min_n) then
        if (multi) then
            method = "bogaert_caf"
        else
            method = "bogaert"
        end if
    else if (abmax >= ab_small_n_thresh .and. npts < n_glr_min) then
        if (multi) then
            method = "sturm_caf"
        else
            method = "algo665"
        end if
    else if (real(npts, dp) >= glr_cut) then
        if (multi) then
            method = "glr_caf"
        else
            method = "glr"
        end if
    else if (npts >= n_rec_min) then
        if (multi) then
            method = "rec_caf"
        else
            method = "rec"
        end if
    else
        if (multi) then
            method = "sturm_caf"
        else
            method = "algo665"
        end if
    end if
end function select_method_auto

logical function method_is_legendre_only(method) result(leg)
    character(len=*), intent(in) :: method
    leg = (trim(method) == "bogaert" .or. trim(method) == "bogaert_caf")
end function method_is_legendre_only

end module gjp_auto
