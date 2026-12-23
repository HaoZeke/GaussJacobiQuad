! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> The one table from method names to kernels.
!>
!> The facade, the Lobatto rules, the batches and the C interface all come here,
!> so a kernel added to run_method is known to every one of them.
module gjp_methods
use gjp_types, only: dp, GJP_ERR_BOUNDS
use gjp_rec, only: gauss_jacobi_rec, gauss_jacobi_rec_caf
use gjp_gw, only: gauss_jacobi_gw
use gjp_algo665, only: gauss_jacobi_algo665, gauss_jacobi_algo665_dc
use gjp_sturm, only: gauss_jacobi_sturm, gauss_jacobi_sturm_caf
use gjp_glr, only: gauss_jacobi_glr, gauss_jacobi_glr_caf
use gjp_gst, only: gauss_jacobi_gst
use gjp_bogaert, only: gauss_jacobi_bogaert, gauss_jacobi_bogaert_caf, bogaert_min_n
use gjp_auto, only: auto_method, method_len
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
private
public :: run_method, resolve_method, serial_method, finite_status, method_len

! Shared with the C enum.
integer, parameter, public :: GJP_ERR_METHOD = 4
integer, parameter, public :: GJP_ERR_BOGAERT_AB = 5
integer, parameter, public :: GJP_ERR_BOGAERT_N = 6

contains

!> Name of the method to run: a blank name and "auto" ask the policy.
pure function resolve_method(method, npts, alpha, beta) result(name)
    character(len=*), intent(in) :: method
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    character(len=method_len) :: name
    name = short_name(method)
    if (name == "" .or. name == "auto") name = auto_method(npts, alpha, beta)
end function resolve_method

!> The name without the suffix that divides a rule between images.
pure function serial_method(method) result(name)
    character(len=*), intent(in) :: method
    character(len=method_len) :: name
    integer :: n
    name = short_name(method)
    n = len_trim(name)
    if (n > 4) then
        if (name(n - 3:n) == "_caf") name(n - 3:n) = ""
    end if
end function serial_method

!> The name in method_len characters. A name that does not fit is no method and
!> becomes "?".
pure function short_name(method) result(name)
    character(len=*), intent(in) :: method
    character(len=method_len) :: name
    name = method
    if (len_trim(method) > method_len) name = "?"
end function short_name

!> Nodes and weights by the kernel of that name; blank and "auto" are resolved.
!>
!> The caller has checked npts, alpha and beta.
!>
!> @param[in] method Name of the method.
!> @param[in] npts Number of nodes. Must be positive.
!> @param[in] alpha Exponent of 1-x, above -1.
!> @param[in] beta Exponent of 1+x, above -1.
!> @param[out] x Nodes, ascending.
!> @param[out] wts Weights.
!> @param[out] ierr 0 on success, 4 for an unknown name, 5 for bogaert with a
!>             parameter that is not zero, 6 for bogaert below 21 nodes, 7 when the
!>             kernel fails. The arrays are undefined unless it is 0. A weight that
!>             overflows is +Inf and no failure here; see finite_status.
subroutine run_method(method, npts, alpha, beta, x, wts, ierr)
    character(len=*), intent(in) :: method
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out) :: ierr
    character(len=method_len) :: name

    name = resolve_method(method, npts, alpha, beta)
    ierr = 0
    select case (name)
    case ("rec")
        call gauss_jacobi_rec(npts, alpha, beta, x, wts, ierr)
    case ("rec_caf")
        call gauss_jacobi_rec_caf(npts, alpha, beta, x, wts, ierr)
    case ("gw", "gw_caf")
        call gauss_jacobi_gw(npts, alpha, beta, x, wts, ierr)
    case ("algo665", "algo665_caf")
        call gauss_jacobi_algo665(npts, alpha, beta, x, wts, ierr)
    case ("algo665_dc")
        call gauss_jacobi_algo665_dc(npts, alpha, beta, x, wts, use_caf=.false., ierr=ierr)
    case ("algo665_dc_caf")
        call gauss_jacobi_algo665_dc(npts, alpha, beta, x, wts, use_caf=.true., ierr=ierr)
    case ("sturm")
        call gauss_jacobi_sturm(npts, alpha, beta, x, wts, ierr)
    case ("sturm_caf")
        call gauss_jacobi_sturm_caf(npts, alpha, beta, x, wts, ierr)
    case ("glr")
        call gauss_jacobi_glr(npts, alpha, beta, x, wts, ierr)
    case ("glr_caf")
        call gauss_jacobi_glr_caf(npts, alpha, beta, x, wts, ierr)
    case ("gst")
        call gauss_jacobi_gst(npts, alpha, beta, x, wts, ierr)
    case ("bogaert", "bogaert_caf")
        if (abs(alpha) > 0.0_dp .or. abs(beta) > 0.0_dp) then
            ierr = GJP_ERR_BOGAERT_AB
        else if (npts < bogaert_min_n) then
            ierr = GJP_ERR_BOGAERT_N
        else if (name == "bogaert") then
            call gauss_jacobi_bogaert(npts, alpha, beta, x, wts)
        else
            call gauss_jacobi_bogaert_caf(npts, alpha, beta, x, wts)
        end if
    case default
        ierr = GJP_ERR_METHOD
    end select
end subroutine run_method

!> 0 when every node and weight is finite, else 7.
pure integer function finite_status(x, wts) result(status)
    real(dp), intent(in) :: x(:), wts(:)
    status = merge(0, int(GJP_ERR_BOUNDS), all(ieee_is_finite(x)) .and. all(ieee_is_finite(wts)))
end function finite_status

end module gjp_methods
