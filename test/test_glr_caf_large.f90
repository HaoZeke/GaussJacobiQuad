! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> glr_caf against serial glr, including large parameters and unequal pairs.
program test_glr_caf_large
use GaussJacobiQuad, only: gauss_jacobi_rule
use gjp_types, only: dp
implicit none

integer :: me
logical :: ok
real(dp) :: ref3(3), ref4(4)

me = this_image()
ok = .true.
! Moderate parameters. One Newton correction on n=2 (2,1) and n=10 (1,2)
! leaves a node error above 1e-12, so a single-step polish fails these rows.
call check_pair(2, 2.0_dp, 1.0_dp, ok)
call check_pair(10, 1.0_dp, 2.0_dp, ok)
call check_pair(4, -0.5_dp, 0.3_dp, ok)
call check_pair(32, -0.5_dp, 0.3_dp, ok)
call check_pair(1000, 0.0_dp, 0.0_dp, ok)
call check_pair(1001, 0.0_dp, 0.0_dp, ok)
call check_pair(1000, 2.0_dp, 1.0_dp, ok)
call check_pair(1001, 2.0_dp, 1.0_dp, ok)
call check_pair(1000, 1.0_dp, 2.0_dp, ok)
call check_pair(1001, 1.0_dp, 2.0_dp, ok)
! Endpoint of the interval, where the cosine guess stays in the true basin.
call check_pair(2, -0.999_dp, -0.999_dp, ok)
call check_pair(4, -0.999_dp, -0.999_dp, ok)
! Large parameters. Serial glr is the reference on these rows.
call check_pair(2, 50.0_dp, 10.0_dp, ok)
call check_pair(32, 20.0_dp, 20.0_dp, ok)
call check_pair(64, 12.0_dp, 1.0_dp, ok)
call check_pair(1000, 20.0_dp, 0.5_dp, ok)
call check_pair(1000, 20.0_dp, 20.0_dp, ok)
call check_pair(16, -0.9_dp, 20.0_dp, ok)
! (50,50) at n=3 and n=4: serial glr is out of order. Compare with stored nodes.
ref3 = [-1.69030850945703359e-1_dp, 0.0_dp, 1.69030850945703359e-1_dp]
ref4 = [-2.25434110830599332e-1_dp, -7.24860540321877050e-2_dp, &
        7.24860540321877050e-2_dp, 2.25434110830599332e-1_dp]
call check_stored(3, 50.0_dp, 50.0_dp, ref3, ok)
call check_stored(4, 50.0_dp, 50.0_dp, ref4, ok)
if (.not. ok) error stop "test_glr_caf_large FAILED"
if (me == 1) print*,"test_glr_caf_large PASSED"
sync all

contains

subroutine check_pair(n, alpha, beta, ok)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    logical, intent(inout) :: ok
    real(dp), allocatable :: x(:), w(:), xref(:), wref(:)
    real(dp) :: max_dx, max_dw, wscale

    allocate (x(n), w(n), xref(n), wref(n))
    call gauss_jacobi_rule(n, alpha, beta, xref, wref, "glr")
    call gauss_jacobi_rule(n, alpha, beta, x, w, "glr_caf")
    max_dx = maxval(abs(x - xref))
    max_dw = maxval(abs(w - wref))
    wscale = max(1.0_dp, maxval(abs(w)))
    if (me == 1) print '(A,I6,A,F8.3,A,F8.3,A,ES12.5,A,ES12.5)', &
        "n=", n, " alpha=", alpha, " beta=", beta, &
        " max|dx|=", max_dx, " max|dw|=", max_dw
    ! A one-ulp node shift near the endpoint moves a large weight by more
    ! than an absolute 1e-10. Scale the weight gap by the peak weight.
    if (max_dx > 1.0e-12_dp .or. max_dw > 1.0e-9_dp * wscale) ok = .false.
    call check_shape(n, alpha, beta, x, w, ok)
    deallocate (x, w, xref, wref)
end subroutine check_pair

subroutine check_stored(n, alpha, beta, xref, ok)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: xref(n)
    logical, intent(inout) :: ok
    real(dp), allocatable :: x(:), w(:)
    real(dp) :: max_dx

    allocate (x(n), w(n))
    call gauss_jacobi_rule(n, alpha, beta, x, w, "glr_caf")
    max_dx = maxval(abs(x - xref))
    if (me == 1) print '(A,I6,A,F8.3,A,F8.3,A,ES12.5)', &
        "stored n=", n, " alpha=", alpha, " beta=", beta, " max|dx|=", max_dx
    if (max_dx > 1.0e-12_dp) ok = .false.
    call check_shape(n, alpha, beta, x, w, ok)
    deallocate (x, w)
end subroutine check_stored

subroutine check_shape(n, alpha, beta, x, w, ok)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(in) :: x(n), w(n)
    logical, intent(inout) :: ok
    real(dp) :: mu0, rel
    integer :: i

    if (n > 1) then
        if (any([(x(i) >= x(i + 1), i=1, n - 1)])) ok = .false.
    end if
    if (any(w <= 0.0_dp)) ok = .false.
    mu0 = exp((alpha + beta + 1.0_dp) * log(2.0_dp) + log_gamma(alpha + 1.0_dp) &
              + log_gamma(beta + 1.0_dp) - log_gamma(alpha + beta + 2.0_dp))
    rel = abs(sum(w) - mu0) / max(1.0_dp, abs(mu0))
    if (rel > 1.0e-6_dp) ok = .false.
end subroutine check_shape

end program test_glr_caf_large
