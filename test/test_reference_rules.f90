! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Every method against rounded 60-digit references.
!>
!> Arguments, all optional: the reference file, then the methods to check. The
!> methods that need n**2 operations or more stop at the order largest(method)
!> unless they are named there.
!>
!> The bounds, with eps = 2**-52:
!>
!> - gst and rec round a double-double value whose error is far below an ulp, so
!>   they return one of the two neighbours of the exact value: one spacing.
!> - auto is gst, or bogaert for the Legendre weight from n = 21 on. Up to n = 47
!>   that is the reference itself, and then an expansion, which is a sum of a few
!>   binary64 terms: a relative error of 1e-15.
!> - glr is gst up to n = 256. Above, a step has an error of a few eps of its
!>   length and the steps sum to at most 1, so a node is within 4 eps. A weight
!>   takes one factor per step, each with an error of a few eps: 8 n eps.
!> - gw, algo665, algo665_dc and sturm solve exactly a matrix within n eps norm(T)
!>   of the Jacobi matrix T, whose norm is the largest abs(x). A node moves by at
!>   most that. The first component q of its unit eigenvector moves by that over
!>   the distance to the nearest other node, and the weight is mu0 q**2. sturm
!>   forms q from products, which move by that fraction of q itself, so that its
!>   bound is relative to the weight.
program test_reference_rules
use GaussJacobiQuad, only: gauss_jacobi_rule, select_method_auto
use gjp_common, only: jacobi_zeroeth_moment
use gjp_legendre_table, only: legendre_table_last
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
    methods = [character(len=16) :: "gst", "auto", "rec", "rec_caf", "glr", "glr_caf", "sturm", &
               "sturm_caf", "algo665", "algo665_dc", "algo665_dc_caf", "gw", "bogaert", &
               "bogaert_caf"]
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
    if (index(method, "bogaert") == 1) applies = applies .and. legendre_rule(ref)
end function applies

pure integer function largest(method)
    character(len=*), intent(in) :: method
    select case (method)
    case ("gst", "auto", "glr", "glr_caf", "bogaert", "bogaert_caf")
        largest = huge(largest)
    case ("gw") ! n**3
        largest = 600
    case default
        largest = 1200
    end select
end function largest

!> Rules that auto takes from bogaert.
logical function legendre_rule(ref)
    type(sample_t), intent(in) :: ref
    legendre_rule = index(select_method_auto(ref%n, ref%alpha, ref%beta), "bogaert") == 1
end function legendre_rule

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
        call bounds(method, refs(k), x, tol_x, tol_w)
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

subroutine bounds(method, ref, x, tol_x, tol_w)
    character(len=*), intent(in) :: method
    type(sample_t), intent(in) :: ref
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: tol_x, tol_w
    character(len=:), allocatable :: name
    real(dp) :: rn, mu0, backward, gap, dq

    rn = real(ref%n, dp)
    tol_x = spacing(ref%x)
    tol_w = spacing(ref%weight)
    name = method
    if (index(name, "_caf") > 0) name = name(:index(name, "_caf") - 1)
    select case (name)
    case ("gst", "rec")
        return
    case ("auto", "bogaert")
        if (legendre_rule(ref)) then
            tol_x = merge(tiny(tol_x), 1.0e-15_dp * abs(ref%x), ref%n <= legendre_table_last)
            tol_w = merge(tiny(tol_w), 1.0e-15_dp * ref%weight, ref%n <= legendre_table_last)
        end if
    case ("glr")
        if (ref%n > 256) then
            tol_x = 4.0_dp * eps
            tol_w = 8.0_dp * rn * eps * ref%weight + spacing(ref%weight)
        end if
    case default
        backward = rn * eps * maxval(abs(x))
        gap = huge(gap)
        if (ref%node > 1) gap = min(gap, x(ref%node) - x(ref%node - 1))
        if (ref%node < ref%n) gap = min(gap, x(ref%node + 1) - x(ref%node))
        dq = backward / gap
        mu0 = jacobi_zeroeth_moment(ref%alpha, ref%beta)
        tol_x = backward + spacing(ref%x)
        if (name == "sturm") then
            tol_w = (2.0_dp * dq + rn * eps) * ref%weight + spacing(ref%weight)
        else
            tol_w = 2.0_dp * sqrt(mu0) * sqrt(ref%weight) * dq + mu0 * dq * dq + rn * eps * ref%weight
        end if
    end select
end subroutine bounds

end program test_reference_rules
