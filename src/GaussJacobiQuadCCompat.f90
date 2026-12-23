! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> C-compatible bindings around the single-image method set.
!>
!> Primary entry: =gauss_jacobi_rule_c= (status codes; empty/"auto" → policy).
!> Status: 0 ok; 1 bad npts; 2 bad alpha; 3 bad beta; 4 unknown method;
!>         5 bogaert non-Legendre; 6 not used; 7 failed method or
!>         non-finite result; 8 bad ends.
!> Does not =error stop= on policy failures so C/Python can handle them.
module GaussJacobiQuadCCompat
use iso_c_binding, only: c_double, c_int, c_char, c_null_char
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use gjp_rec, only: gauss_jacobi_rec
use gjp_gw, only: gauss_jacobi_gw
use gjp_algo665, only: gauss_jacobi_algo665
use gjp_methods, only: run_method, resolve_method, serial_method, finite_status, method_len
use gjp_lobatto, only: gauss_lobatto_rule
use gjp_ends, only: gauss_jacobi_ends
use gjp_types, only: dp, GJP_ERR_BOUNDS
implicit none

private
public :: gauss_jacobi_rule_c
public :: gjp_lobatto_f, gjp_ends_f
public :: gauss_jacobi_rec_c, gauss_jacobi_gw_c, gauss_jacobi_algo665_c
public :: GJP_ERR_BOUNDS

integer(c_int), parameter, public :: GJP_OK = 0_c_int
integer(c_int), parameter, public :: GJP_ERR_NPTS = 1_c_int
integer(c_int), parameter, public :: GJP_ERR_ALPHA = 2_c_int
integer(c_int), parameter, public :: GJP_ERR_BETA = 3_c_int
integer(c_int), parameter, public :: GJP_ERR_METHOD = 4_c_int
integer(c_int), parameter, public :: GJP_ERR_BOGAERT_AB = 5_c_int
integer(c_int), parameter, public :: GJP_ERR_BOGAERT_N = 6_c_int ! not used

contains

!> Single C entry. =method_c= is a NUL-terminated C string; empty or "auto" selects policy.
!>
!> A C caller has one image, so the *_caf names are unknown here.
!>
!> @param npts Number of nodes. Non-positive values return GJP_ERR_NPTS.
!> @param alpha Jacobi parameter. Non-finite or <= -1 returns GJP_ERR_ALPHA.
!> @param beta Jacobi parameter. Non-finite or <= -1 returns GJP_ERR_BETA.
!> @param x Nodes, length npts.
!> @param wts Weights, length npts.
!> @param method_c NUL-terminated method. Empty or "auto" selects the policy.
!> @return GJP_OK or a GJP_ERR_* status. Does not stop the program.
function gauss_jacobi_rule_c(npts, alpha, beta, x, wts, method_c) result(status) &
    bind(C, name="gjp_rule_f")
    integer(c_int), intent(in), value :: npts
    real(c_double), intent(in), value :: alpha, beta
    real(c_double), intent(out) :: x(npts), wts(npts)
    character(kind=c_char), intent(in) :: method_c(*)
    integer(c_int) :: status
    character(len=method_len) :: m
    integer :: st

    if (npts <= 0) then
        status = GJP_ERR_NPTS
        return
    end if
    if (.not. ieee_is_finite(alpha) .or. alpha <= -1.0_c_double) then
        status = GJP_ERR_ALPHA
        return
    end if
    if (.not. ieee_is_finite(beta) .or. beta <= -1.0_c_double) then
        status = GJP_ERR_BETA
        return
    end if

    m = name_from_c(method_c)
    if (serial_method(m) /= m) then
        status = GJP_ERR_METHOD
        return
    end if
    m = serial_method(resolve_method(m, int(npts), real(alpha, dp), real(beta, dp)))
    call run_method(m, int(npts), real(alpha, dp), real(beta, dp), x, wts, st)
    if (st == 0) st = finite_status(x, wts)
    status = int(st, c_int)
end function gauss_jacobi_rule_c

!> Gauss-Lobatto-Legendre C ABI. method_code is a NUL-terminated method name.
!>
!> @param npts Number of nodes. Values below 2 return GJP_ERR_NPTS.
!> @param method_code NUL-terminated method. Empty or "auto" selects the policy.
!> @param x Nodes, length npts.
!> @param wts Weights, length npts.
!> @return GJP_OK, GJP_ERR_NPTS, GJP_ERR_METHOD, or a Jacobi status code.
function gjp_lobatto_f(npts, method_code, x, wts) result(status) &
    bind(C, name="gjp_lobatto_f")
    integer(c_int), intent(in), value :: npts
    character(kind=c_char), intent(in) :: method_code(*)
    real(c_double), intent(out) :: x(npts), wts(npts)
    integer(c_int) :: status
    integer :: st

    if (npts < 2_c_int) then
        status = GJP_ERR_NPTS
        return
    end if
    call gauss_lobatto_rule(int(npts), x, wts, method=name_from_c(method_code), ierr=st)
    status = int(st, c_int)
end function gjp_lobatto_f

!> Method name from a NUL-terminated string, of which at most 64 characters are
!> read. A name that does not fit is no method and becomes "?".
pure function name_from_c(text) result(name)
    character(kind=c_char), intent(in) :: text(*)
    character(len=method_len) :: name
    integer :: i
    name = ""
    do i = 1, 64
        if (text(i) == c_null_char) exit
        if (i <= method_len) then
            name(i:i) = text(i)
        else if (text(i) /= " ") then
            name = "?"
            exit
        end if
    end do
end function name_from_c

!> Rule with chosen fixed ends. An array the C caller passes as NULL is absent
!> and is not computed. Arguments and status are those of gauss_jacobi_ends.
function gjp_ends_f(npts, alpha, beta, ends, x, wts, one_minus_x, one_plus_x, log_wts, &
                    bary_wts) result(status) bind(C, name="gjp_ends_f")
    integer(c_int), intent(in), value :: npts, ends
    real(c_double), intent(in), value :: alpha, beta
    real(c_double), intent(out), optional :: x(npts), wts(npts)
    real(c_double), intent(out), optional :: one_minus_x(npts), one_plus_x(npts)
    real(c_double), intent(out), optional :: log_wts(npts), bary_wts(npts)
    integer(c_int) :: status
    integer :: st

    call gauss_jacobi_ends(int(npts), real(alpha, dp), real(beta, dp), int(ends), st, x, wts, &
                           one_minus_x, one_plus_x, log_wts, bary_wts)
    status = int(st, c_int)
end function gjp_ends_f

subroutine gauss_jacobi_rec_c(npts, alpha, beta, x, wts) bind(C, name="gauss_jacobi_rec_c")
    integer(c_int), intent(in) :: npts
    real(c_double), intent(in) :: alpha, beta
    real(c_double), intent(out) :: x(npts), wts(npts)
    call gauss_jacobi_rec(int(npts), real(alpha, dp), real(beta, dp), x, wts)
end subroutine gauss_jacobi_rec_c

subroutine gauss_jacobi_gw_c(npts, alpha, beta, x, wts) bind(C, name="gauss_jacobi_gw_c")
    integer(c_int), intent(in) :: npts
    real(c_double), intent(in) :: alpha, beta
    real(c_double), intent(out) :: x(npts), wts(npts)
    call gauss_jacobi_gw(int(npts), real(alpha, dp), real(beta, dp), x, wts)
end subroutine gauss_jacobi_gw_c

subroutine gauss_jacobi_algo665_c(npts, alpha, beta, x, wts) bind(C, name="gauss_jacobi_algo665_c")
    integer(c_int), intent(in) :: npts
    real(c_double), intent(in) :: alpha, beta
    real(c_double), intent(out) :: x(npts), wts(npts)
    call gauss_jacobi_algo665(int(npts), real(alpha, dp), real(beta, dp), x, wts)
end subroutine gauss_jacobi_algo665_c

end module GaussJacobiQuadCCompat
