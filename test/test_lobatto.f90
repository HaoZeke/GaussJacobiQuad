! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Unit tests for O(n) Gauss-Lobatto-Legendre quadrature (gauss_lobatto_rule).
program test_lobatto
  use gjp_types, only: dp
  use GaussJacobiQuad, only: gauss_lobatto_rule, gauss_lobatto
  implicit none

  integer, parameter :: GJP_OK = 0, GJP_ERR_NPTS = 1

  integer, parameter :: ns(7) = [2, 3, 4, 8, 32, 64, 128]
  integer :: idx, n, ierr, deg, k
  real(dp), allocatable :: x(:), w(:)
  real(dp) :: val, exact, err, max_sym_x, max_sym_w

  ! Error handling for n < 2
  allocate(x(1), w(1))
  call gauss_lobatto_rule(1, x, w, ierr=ierr)
  if (ierr /= GJP_ERR_NPTS) error stop "Expected GJP_ERR_NPTS for n=1"
  deallocate(x, w)

  do idx = 1, size(ns)
    n = ns(idx)
    allocate(x(n), w(n))
    call gauss_lobatto_rule(n, x, w, ierr=ierr)
    if (ierr /= GJP_OK) error stop "gauss_lobatto_rule failed"

    if (abs(x(1) + 1.0_dp) > 1.0e-15_dp .or. abs(x(n) - 1.0_dp) > 1.0e-15_dp) then
      error stop "Endpoints must be -1 and +1"
    end if
    if (abs(w(1) - 2.0_dp / (real(n, dp) * real(n - 1, dp))) > 1.0e-15_dp) then
      error stop "Endpoint weight mismatch"
    end if

    max_sym_x = 0.0_dp
    max_sym_w = 0.0_dp
    do k = 1, n / 2
      max_sym_x = max(max_sym_x, abs(x(k) + x(n + 1 - k)))
      max_sym_w = max(max_sym_w, abs(w(k) - w(n + 1 - k)))
    end do
    if (max_sym_x > 1.0e-15_dp .or. max_sym_w > 1.0e-15_dp) then
      error stop "Symmetry broken"
    end if

    ! Exact integration for even monomials x^(2*m) up to degree <= 2*n - 3 (capped at 16 for conditioning)
    do deg = 0, min(2 * n - 3, 16), 2
      val = sum(w * (x ** deg))
      exact = 2.0_dp / real(deg + 1, dp)
      err = abs(val - exact)
      if (err > 1.0e-13_dp) then
        print *, "n=", n, "deg=", deg, "err=", err
        error stop "Moment accuracy failed"
      end if
    end do

    deallocate(x, w)
  end do

  ! Verify convenience wrapper with explicit method
  allocate(x(16), w(16))
  call gauss_lobatto(16, x, w, method="rec", ierr=ierr)
  if (ierr /= GJP_OK) error stop "gauss_lobatto(method=rec) failed"
  if (abs(sum(w) - 2.0_dp) > 1.0e-14_dp) error stop "Weight sum mismatch"
  deallocate(x, w)

  print *, "test_lobatto PASSED"
end program test_lobatto
