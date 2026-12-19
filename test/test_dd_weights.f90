! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Double-double Jacobi weights against each other and Golub-Welsch.
!>
!> rec, glr, and auto must agree with each other to 5e-14 in the max
!> absolute node and weight error, and match gw within max(5e-14, 2e-15*n)
!> (LAPACK DSTEQR has O(n*eps) eigenvector error near negative-beta endpoints).
!> sum(w) must match the zeroth moment to 5e-14 relative.
!> n = 257 and n = 600 compare glr and auto to rec only (no O(n^2) gw).
program test_dd_weights
use GaussJacobiQuad, only: gauss_jacobi_rule
use gjp_types, only: dp
use gjp_common, only: jacobi_zeroeth_moment
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none

real(dp), parameter :: abs_tol = 5.0e-14_dp
real(dp), parameter :: uranium = -0.5179307705283113_dp
real(dp), parameter :: beta_hi = 5.8865_dp
logical :: ok

ok = .true.
call check_case(64, 0.0_dp, uranium, "uranium n=64")
call check_case(256, 0.0_dp, uranium, "uranium n=256")
call check_case(64, 0.0_dp, beta_hi, "beta=5.8865 n=64")
call check_case(64, 0.0_dp, 0.0_dp, "Legendre n=64")
call check_case(256, 0.0_dp, 0.0_dp, "Legendre n=256")
call check_case(1, 0.0_dp, 0.0_dp, "Legendre n=1")
call check_case(2, 0.0_dp, 0.0_dp, "Legendre n=2")
call check_case(3, 0.0_dp, 0.0_dp, "Legendre n=3")
call check_large_n_case(257, 0.0_dp, uranium, "uranium n=257")
call check_large_n_case(600, 0.0_dp, uranium, "uranium n=600")

if (.not. ok) error stop "test_dd_weights FAILED"
print *, "test_dd_weights PASSED"

contains

subroutine check_case(n, alpha, beta, label)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    character(len=*), intent(in) :: label
    character(len=8), parameter :: others(3) = [character(len=8) :: "rec", "glr", "auto"]
    real(dp), allocatable :: xgw(:), wgw(:), xref(:), wref(:), x(:), w(:)
    real(dp) :: max_dx, max_dw, gw_tol
    integer :: k

    gw_tol = max(abs_tol, 2.0e-15_dp * real(n, dp))
    allocate (xgw(n), wgw(n), xref(n), wref(n), x(n), w(n))
    call gauss_jacobi_rule(n, alpha, beta, xgw, wgw, "gw")
    call sort_pair(n, xgw, wgw)
    call check_rule(n, xgw, wgw, alpha, beta, label, "gw")

    do k = 1, size(others)
        call gauss_jacobi_rule(n, alpha, beta, x, w, trim(others(k)))
        call sort_pair(n, x, w)
        if (k == 1) then
            xref = x
            wref = w
        else
            max_dx = maxval(abs(x - xref))
            max_dw = maxval(abs(w - wref))
            if (max_dx >= abs_tol .or. max_dw >= abs_tol) then
                print '(A,1X,A,1X,A,1X,A,ES12.4,A,ES12.4)', "FAIL", trim(label), &
                    trim(others(k)) // "-vs-rec", "max|dx|=", max_dx, " max|dw|=", max_dw
                ok = .false.
            end if
        end if
        max_dx = maxval(abs(x - xgw))
        max_dw = maxval(abs(w - wgw))
        if (max_dx >= gw_tol .or. max_dw >= gw_tol) then
            print '(A,1X,A,1X,A,1X,A,ES12.4,A,ES12.4)', "FAIL", trim(label), &
                trim(others(k)), "max|dx|=", max_dx, " max|dw|=", max_dw
            ok = .false.
        end if
        call check_rule(n, x, w, alpha, beta, label, trim(others(k)))
    end do
    deallocate (xgw, wgw, xref, wref, x, w)
end subroutine check_case

subroutine check_large_n_case(n, alpha, beta, label)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    character(len=*), intent(in) :: label
    character(len=8), parameter :: others(2) = [character(len=8) :: "glr", "auto"]
    real(dp), allocatable :: xref(:), wref(:), x(:), w(:)
    real(dp) :: max_dx, max_dw
    integer :: k

    allocate (xref(n), wref(n), x(n), w(n))
    call gauss_jacobi_rule(n, alpha, beta, xref, wref, "rec")
    call check_rule(n, xref, wref, alpha, beta, label, "rec")

    do k = 1, size(others)
        call gauss_jacobi_rule(n, alpha, beta, x, w, trim(others(k)))
        max_dx = maxval(abs(x - xref))
        max_dw = maxval(abs(w - wref))
        if (max_dx >= abs_tol .or. max_dw >= abs_tol) then
            print '(A,1X,A,1X,A,1X,A,ES12.4,A,ES12.4)', "FAIL", trim(label), &
                trim(others(k)) // "-vs-rec", "max|dx|=", max_dx, " max|dw|=", max_dw
            ok = .false.
        end if
        call check_rule(n, x, w, alpha, beta, label, trim(others(k)))
    end do
    deallocate (xref, wref, x, w)
end subroutine check_large_n_case

subroutine check_rule(n, x, w, alpha, beta, label, method)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n), w(n), alpha, beta
    character(len=*), intent(in) :: label, method
    real(dp) :: mu0, rel, sum_tol

    if (.not. (all(ieee_is_finite(x)) .and. all(ieee_is_finite(w)))) then
        print '(A,1X,A,1X,A,A)', "FAIL", trim(label), trim(method), " non-finite"
        ok = .false.
        return
    end if
    if (any(w <= 0.0_dp)) then
        print '(A,1X,A,1X,A,A)', "FAIL", trim(label), trim(method), " non-positive weight"
        ok = .false.
    end if
    if (n > 1) then
        if (any(x(1:n - 1) >= x(2:n))) then
            print '(A,1X,A,1X,A,A)', "FAIL", trim(label), trim(method), " nodes not increasing"
            ok = .false.
        end if
    end if
    if (x(1) <= -1.0_dp .or. x(n) >= 1.0_dp) then
        print '(A,1X,A,1X,A,A)', "FAIL", trim(label), trim(method), " node outside (-1, 1)"
        ok = .false.
    end if
    mu0 = jacobi_zeroeth_moment(alpha, beta)
    rel = abs(sum(w) - mu0) / abs(mu0)
    ! O(n) GLR log|P'| marching accumulates ~n*eps relative drift across sum(w) for large n.
    sum_tol = max(abs_tol, 5.0e-16_dp * real(n, dp))
    if (rel >= sum_tol) then
        print '(A,1X,A,1X,A,1X,A,ES12.4)', "FAIL", trim(label), trim(method), &
            " |sum(w)-mu0|/|mu0|=", rel
        ok = .false.
    end if
end subroutine check_rule

subroutine sort_pair(n, xx, ww)
    integer, intent(in) :: n
    real(dp), intent(inout) :: xx(n), ww(n)
    integer :: i, j
    real(dp) :: tx, tw
    do i = 1, n - 1
        do j = i + 1, n
            if (xx(j) < xx(i)) then
                tx = xx(i)
                xx(i) = xx(j)
                xx(j) = tx
                tw = ww(i)
                ww(i) = ww(j)
                ww(j) = tw
            end if
        end do
    end do
end subroutine sort_pair

end program test_dd_weights
