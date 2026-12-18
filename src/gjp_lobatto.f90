! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Gauss-Lobatto-Legendre nodes and weights on [-1, 1].
!>
!> Exact for polynomials of degree <= 2*npts - 3. Interior nodes are the
!> Gauss-Jacobi rule with alpha = beta = 1, using the same method dispatch
!> as gauss_jacobi_rule. This module is a dependency of that facade, so the
!> kernels are called directly.
module gjp_lobatto
use gjp_types, only: dp
use gjp_rec, only: gauss_jacobi_rec, gauss_jacobi_rec_caf
use gjp_gw, only: gauss_jacobi_gw
use gjp_algo665, only: gauss_jacobi_algo665, gauss_jacobi_algo665_dc
use gjp_sturm, only: gauss_jacobi_sturm, gauss_jacobi_sturm_caf
use gjp_glr, only: gauss_jacobi_glr, gauss_jacobi_glr_caf
use gjp_auto, only: select_method_auto
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
private
public :: gauss_lobatto_rule, gauss_lobatto

integer, parameter :: GJP_OK = 0
integer, parameter :: GJP_ERR_NPTS = 1
integer, parameter :: GJP_ERR_METHOD = 4
integer, parameter :: GJP_ERR_BOGAERT_AB = 5
integer, parameter :: GJP_ERR_BOUNDS = 7

contains

!> n-point Gauss-Lobatto-Legendre rule on [-1, 1].
!>
!> @param npts Number of nodes. Must be >= 2.
!> @param x Nodes in ascending order, length npts. Endpoints are -1 and 1.
!> @param wts Weights, length npts. Their sum is 2.
!> @param method Optional. Absent, blank, or "auto" selects the interior policy.
!>        Names match gauss_jacobi_rule, including *_caf. Bogaert is rejected
!>        because the interior rule has alpha = beta = 1.
!> @param ierr Optional status. 0 on success, 1 (GJP_ERR_NPTS) when npts < 2,
!>        4 (GJP_ERR_METHOD) for an unknown method, 5 (GJP_ERR_BOGAERT_AB) for
!>        bogaert, 7 (GJP_ERR_BOUNDS) for a non-finite node or weight.
!>        If absent, a failure stops the program.
subroutine gauss_lobatto_rule(npts, x, wts, method, ierr)
    integer, intent(in) :: npts
    real(dp), intent(out) :: x(npts), wts(npts)
    character(len=*), intent(in), optional :: method
    integer, intent(out), optional :: ierr
    character(len=:), allocatable :: m
    real(dp), allocatable :: x_int(:), w_gj(:)
    real(dp) :: wend, halfspan, wavg
    integer :: st, k, nint, m_half

    if (npts < 2) then
        call lobatto_status(GJP_ERR_NPTS, ierr)
        return
    end if

    st = lobatto_resolve(npts, method, m)
    if (st /= GJP_OK) then
        call lobatto_status(st, ierr)
        return
    end if

    if (npts == 2) then
        x(1) = -1.0_dp
        x(2) = 1.0_dp
        wts(1) = 1.0_dp
        wts(2) = 1.0_dp
        call lobatto_status(GJP_OK, ierr)
        return
    end if

    nint = npts - 2
    allocate (x_int(nint), w_gj(nint))
    st = lobatto_jacobi(nint, x_int, w_gj, m)
    if (st /= GJP_OK) then
        call lobatto_status(st, ierr)
        return
    end if

    x(1) = -1.0_dp
    x(npts) = 1.0_dp
    wend = 2.0_dp / (real(npts, dp) * real(npts - 1, dp))
    wts(1) = wend
    wts(npts) = wend
    do k = 1, nint
        x(k + 1) = x_int(k)
        wts(k + 1) = w_gj(k) / ((1.0_dp - x_int(k)) * (1.0_dp + x_int(k)))
    end do

    m_half = npts / 2
    do k = 2, m_half
        halfspan = 0.5_dp * (x(npts + 1 - k) - x(k))
        wavg = 0.5_dp * (wts(k) + wts(npts + 1 - k))
        x(k) = -halfspan
        x(npts + 1 - k) = halfspan
        wts(k) = wavg
        wts(npts + 1 - k) = wavg
    end do
    if (mod(npts, 2) == 1) x(m_half + 1) = 0.0_dp

    if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(wts))) then
        call lobatto_status(GJP_ERR_BOUNDS, ierr)
        return
    end if
    call lobatto_status(GJP_OK, ierr)
end subroutine gauss_lobatto_rule

!> Convenience wrapper. Stops the program on failure unless ierr is present.
!>
!> @param npts Number of nodes. Must be >= 2.
!> @param x Nodes in ascending order, length npts.
!> @param wts Weights, length npts.
!> @param method Optional. Absent, blank, or "auto" selects the interior policy.
!> @param ierr Optional status. Same codes as gauss_lobatto_rule. If absent,
!>        a failure stops the program.
subroutine gauss_lobatto(npts, x, wts, method, ierr)
    integer, intent(in) :: npts
    real(dp), intent(out) :: x(npts), wts(npts)
    character(len=*), intent(in), optional :: method
    integer, intent(out), optional :: ierr
    integer :: st

    if (present(method)) then
        call gauss_lobatto_rule(npts, x, wts, method=method, ierr=st)
    else
        call gauss_lobatto_rule(npts, x, wts, ierr=st)
    end if
    if (present(ierr)) then
        ierr = st
    else if (st /= GJP_OK) then
        call lobatto_status(st)
    end if
end subroutine gauss_lobatto

integer function lobatto_resolve(npts, method, m) result(st)
    integer, intent(in) :: npts
    character(len=*), intent(in), optional :: method
    character(len=:), allocatable, intent(out) :: m

    st = GJP_OK
    if (present(method)) then
        if (len_trim(method) == 0 .or. trim(method) == "auto") then
            if (npts >= 3) then
                m = select_method_auto(npts - 2, 1.0_dp, 1.0_dp)
            else
                m = "auto"
            end if
        else
            m = trim(method)
            st = lobatto_method_code(m)
        end if
    else if (npts >= 3) then
        m = select_method_auto(npts - 2, 1.0_dp, 1.0_dp)
    else
        m = "auto"
    end if
end function lobatto_resolve

pure integer function lobatto_method_code(method) result(st)
    character(len=*), intent(in) :: method

    select case (trim(method))
    case ("rec", "rec_caf", "gw", "gw_caf", "algo665", "algo665_caf", &
          "algo665_dc", "algo665_dc_caf", "sturm", "sturm_caf", "glr", "glr_caf")
        st = GJP_OK
    case ("bogaert", "bogaert_caf")
        st = GJP_ERR_BOGAERT_AB
    case default
        st = GJP_ERR_METHOD
    end select
end function lobatto_method_code

!> Gauss-Jacobi (alpha = 1, beta = 1) via the facade's method names.
integer function lobatto_jacobi(npts, x, wts, method) result(st)
    integer, intent(in) :: npts
    real(dp), intent(out) :: x(npts), wts(npts)
    character(len=*), intent(in) :: method

    st = GJP_OK
    select case (trim(method))
    case ("rec")
        call gauss_jacobi_rec(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("rec_caf")
        call gauss_jacobi_rec_caf(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("gw", "gw_caf")
        call gauss_jacobi_gw(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("algo665", "algo665_caf")
        call gauss_jacobi_algo665(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("algo665_dc")
        call gauss_jacobi_algo665_dc(npts, 1.0_dp, 1.0_dp, x, wts, use_caf=.false.)
    case ("algo665_dc_caf")
        call gauss_jacobi_algo665_dc(npts, 1.0_dp, 1.0_dp, x, wts, use_caf=.true.)
    case ("sturm")
        call gauss_jacobi_sturm(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("sturm_caf")
        call gauss_jacobi_sturm_caf(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("glr")
        call gauss_jacobi_glr(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("glr_caf")
        call gauss_jacobi_glr_caf(npts, 1.0_dp, 1.0_dp, x, wts)
    case ("bogaert", "bogaert_caf")
        st = GJP_ERR_BOGAERT_AB
    case default
        st = GJP_ERR_METHOD
    end select
end function lobatto_jacobi

subroutine lobatto_status(st, ierr)
    integer, intent(in) :: st
    integer, intent(out), optional :: ierr

    if (present(ierr)) then
        ierr = st
        return
    end if
    if (st == GJP_OK) return
    select case (st)
    case (GJP_ERR_NPTS)
        error stop "Number of Lobatto points must be at least 2"
    case (GJP_ERR_METHOD)
        error stop "Unknown Lobatto method"
    case (GJP_ERR_BOGAERT_AB)
        error stop "bogaert requires alpha=beta=0"
    case (GJP_ERR_BOUNDS)
        error stop "non-finite Lobatto node or weight"
    case default
        error stop "Lobatto rule failed"
    end select
end subroutine lobatto_status

end module gjp_lobatto
