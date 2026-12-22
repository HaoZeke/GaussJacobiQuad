! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> The matrix methods against rounded 60-digit references.
!>
!> Arguments, all optional: the reference file, then the methods to check. The
!> methods that need n**2 operations or more stop at the order largest(method)
!> unless they are named there.
!>
!> The bounds, with eps = 2**-52:
!>
!> - gw, algo665, algo665_dc and sturm solve exactly a matrix within n eps norm(T)
!>   of the Jacobi matrix T, whose norm is the largest abs(x). A node moves by at
!>   most that. The first component q of its unit eigenvector moves by that over
!>   the distance to the nearest other node, and the weight is mu0 q**2.
program test_reference_rules
use GaussJacobiQuad, only: gauss_jacobi_rule
use gjp_common, only: jacobi_zeroeth_moment
use gjp_types, only: dp
use reference_data, only: sample_t, load_samples, last_of_rule
implicit none

real(dp), parameter :: eps = epsilon(1.0_dp)
type(sample_t), allocatable :: rows(:)
character(len=16), allocatable :: methods(:)
integer :: first, last, i, at, failed
logical :: named
real(dp) :: ratio, largest_ratio

call load_samples(rows)
named = command_argument_count() > 1
if (named) then
    allocate (methods(command_argument_count() - 1))
    do i = 1, size(methods)
        call get_command_argument(i + 1, methods(i))
    end do
else
    methods = [character(len=16) :: "sturm", "sturm_caf", "algo665", "algo665_dc", &
               "algo665_dc_caf", "gw"]
end if

failed = 0
do i = 1, size(methods)
    largest_ratio = -1.0_dp
    at = 1
    first = 1
    do while (first <= size(rows))
        last = last_of_rule(rows, first)
        if (applies(methods(i), rows(first))) then
            ratio = error_ratio(trim(methods(i)), rows(first:last))
            if (ratio > largest_ratio) then
                largest_ratio = ratio
                at = first
            end if
        end if
        first = last + 1
    end do
    if (this_image() == 1) print '(A15,A,F9.4,A,I6,2ES17.9)', methods(i), &
        " largest error / bound", largest_ratio, " at", rows(at)%n, rows(at)%alpha, rows(at)%beta
end do
if (failed > 0) then
    print '(I0,A)', failed, " samples are off"
    error stop "test_reference_rules FAILED"
end if
if (this_image() == 1) print '(A)', "test_reference_rules PASSED"

contains

logical function applies(method, ref)
    character(len=*), intent(in) :: method
    type(sample_t), intent(in) :: ref
    applies = ref%ends == "none" .and. (named .or. ref%n <= largest(method))
end function applies

pure integer function largest(method)
    character(len=*), intent(in) :: method
    largest = merge(600, 1200, method == "gw") ! n**3 and n**2 operations
end function largest

!> Largest error over its bound among the nodes and weights of one rule.
real(dp) function error_ratio(method, refs) result(worst)
    character(len=*), intent(in) :: method
    type(sample_t), intent(in) :: refs(:)
    real(dp), allocatable :: x(:), w(:)
    real(dp) :: dx, dw, tol_x, tol_w
    integer :: k, node

    allocate (x(refs(1)%n), w(refs(1)%n))
    call gauss_jacobi_rule(refs(1)%n, refs(1)%alpha, refs(1)%beta, x, w, method)
    worst = 0.0_dp
    do k = 1, size(refs)
        node = refs(k)%node
        call bounds(refs(k), x, tol_x, tol_w)
        dx = abs(x(node) - refs(k)%x)
        dw = abs(w(node) - refs(k)%weight)
        if (refs(k)%weight > huge(dw)) then ! the exact weight is above the range
            dw = merge(0.0_dp, huge(dw), w(node) > huge(dw))
            tol_w = 1.0_dp
        end if
        worst = max(worst, dx / tol_x, dw / tol_w)
        if (.not. (dx <= tol_x .and. dw <= tol_w)) then
            failed = failed + 1
            print '(A,A,I6,2ES18.10,A,I0,A,2ES9.1,A,2ES9.1)', "FAIL ", method, refs(k)%n, &
                refs(k)%alpha, refs(k)%beta, " node ", node, " errors", dx, dw, " bounds", tol_x, tol_w
        end if
    end do
end function error_ratio

subroutine bounds(ref, x, tol_x, tol_w)
    type(sample_t), intent(in) :: ref
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: tol_x, tol_w
    real(dp) :: mu0, backward, gap, dq

    backward = real(ref%n, dp) * eps * maxval(abs(x))
    gap = huge(gap)
    if (ref%node > 1) gap = min(gap, x(ref%node) - x(ref%node - 1))
    if (ref%node < ref%n) gap = min(gap, x(ref%node + 1) - x(ref%node))
    dq = backward / gap
    mu0 = jacobi_zeroeth_moment(ref%alpha, ref%beta)
    tol_x = backward + spacing(ref%x)
    tol_w = 2.0_dp * sqrt(mu0) * sqrt(ref%weight) * dq + mu0 * dq * dq &
            + real(ref%n, dp) * eps * ref%weight
end subroutine bounds

end program test_reference_rules
