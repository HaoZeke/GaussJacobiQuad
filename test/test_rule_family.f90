! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Gauss, Radau and Lobatto rules with all their outputs, and the status codes.
!>
!> The optional argument is the reference file.
program test_rule_family
use GaussJacobiQuad, only: gauss_jacobi_rule, gauss_lobatto_rule, gauss_jacobi_ends, &
                           gauss_radau_rule, gauss_jacobi_batch_caf, GJP_ENDS_NONE, &
                           GJP_ENDS_LEFT, GJP_ENDS_RIGHT, GJP_ENDS_BOTH
use gjp_bogaert, only: bogaert_min_n
use gjp_legendre_table, only: legendre_table_last
use gjp_types, only: dp
use reference_data, only: sample_t, load_samples, last_of_rule
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
implicit none

real(dp), parameter :: eps = epsilon(1.0_dp)
type(sample_t), allocatable :: rows(:)
integer :: first, last, failed

failed = 0
call load_samples(rows)
first = 1
do while (first <= size(rows))
    last = last_of_rule(rows, first)
    call check_references(rows(first:last))
    first = last + 1
end do
call check_middle_node()
call check_stored_rules()
call check_exactness()
call check_barycentric(2, 0.0_dp, 0.0_dp)
call check_barycentric(3, -0.5_dp, 4.0_dp)
call check_barycentric(8, 0.0_dp, 0.0_dp)
call check_barycentric(31, -1.0_dp + 1.0e-10_dp, 2.5_dp)
call check_barycentric(64, 20.0_dp, 0.3_dp)
call check_other_names()
call check_status()
call check_batch()

if (failed > 0) then
    print '(I0,A)', failed, " checks failed"
    error stop "test_rule_family FAILED"
end if
if (this_image() == 1) print '(A)', "test_rule_family PASSED"

contains

subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (ok) return
    print '(A,A)', "FAIL ", what
    failed = failed + 1
end subroutine expect

pure integer function code(ends)
    character(len=*), intent(in) :: ends
    select case (ends)
    case ("left")
        code = GJP_ENDS_LEFT
    case ("right")
        code = GJP_ENDS_RIGHT
    case ("both")
        code = GJP_ENDS_BOTH
    case default
        code = GJP_ENDS_NONE
    end select
end function code

!> Nodes, distances and weights within one spacing of the rounded reference. The
!> logarithm is a sum of two terms, each rounded at the size of the result or at
!> that of 1: two units.
subroutine check_references(refs)
    type(sample_t), intent(in) :: refs(:)
    real(dp), allocatable, dimension(:) :: x, w, q, r, lw
    character(len=80) :: what
    integer :: n, st, k, i
    logical :: ok

    n = refs(1)%n
    write (what, '(I0,2ES17.9,1X,A)') n, refs(1)%alpha, refs(1)%beta, refs(1)%ends
    allocate (x(n), w(n), q(n), r(n), lw(n))
    call gauss_jacobi_ends(n, refs(1)%alpha, refs(1)%beta, code(refs(1)%ends), st, x=x, &
                           one_minus_x=q, one_plus_x=r, log_wts=lw)
    call expect(st == 0, "status of "//what)
    if (st /= 0) return
    call gauss_jacobi_ends(n, refs(1)%alpha, refs(1)%beta, code(refs(1)%ends), st, wts=w)
    ! A weight above the range is reported, and its logarithm is still there.
    call expect(st == merge(7, 0, any(refs%weight > huge(1.0_dp))), "weight status of "//what)
    do k = 1, size(refs)
        i = refs(k)%node
        ok = abs(x(i) - refs(k)%x) <= spacing(refs(k)%x) .and. &
             abs(q(i) - refs(k)%one_minus_x) <= spacing(refs(k)%one_minus_x) .and. &
             abs(r(i) - refs(k)%one_plus_x) <= spacing(refs(k)%one_plus_x) .and. &
             abs(lw(i) - refs(k)%log_weight) <= 2.0_dp * eps * max(1.0_dp, abs(refs(k)%log_weight))
        if (st == 0) ok = ok .and. abs(w(i) - refs(k)%weight) <= spacing(refs(k)%weight)
        call expect(ok, "reference of "//what)
    end do
end subroutine check_references

!> The middle zero for exponents near 0. The derivative of the Jacobi polynomial
!> of degree 7 with respect to alpha is -8/35 at x = 0 for the Legendre weight,
!> and its slope there is -35/16, so the zero is -(128/1225) (alpha - beta).
subroutine check_middle_node()
    real(dp) :: x(7), ref
    integer :: st
    call gauss_jacobi_ends(7, 1.0e-100_dp, 1.0e-200_dp, GJP_ENDS_NONE, st, x=x)
    ref = -(128.0_dp * 1.0e-100_dp) / 1225.0_dp
    call expect(st == 0 .and. abs(x(4) - ref) <= 2.0_dp * spacing(ref), "middle node near 0")
end subroutine check_middle_node

!> Every stored Legendre rule against gst. Both return a neighbour of the exact
!> value.
subroutine check_stored_rules()
    real(dp), dimension(legendre_table_last) :: x, w, xref, wref
    integer :: n, st, st_ref
    do n = bogaert_min_n, legendre_table_last
        call gauss_jacobi_rule(n, 0.0_dp, 0.0_dp, x(:n), w(:n), "bogaert", st)
        call gauss_jacobi_rule(n, 0.0_dp, 0.0_dp, xref(:n), wref(:n), "gst", st_ref)
        call expect(st == 0 .and. st_ref == 0 .and. &
                    all(abs(x(:n) - xref(:n)) <= spacing(xref(:n))) .and. &
                    all(abs(w(:n) - wref(:n)) <= spacing(wref(:n))), "stored Legendre rule")
    end do
end subroutine check_stored_rules

!> Moments of the Legendre weight up to the degree of each kind of rule. The sum
!> of n rounded terms of total 2 has an error of at most n eps, and so has x**k.
subroutine check_exactness()
    integer, parameter :: n = 9
    real(dp) :: x(n), w(n), exact
    integer :: ends, k, st, degree
    do ends = GJP_ENDS_NONE, GJP_ENDS_BOTH
        call gauss_jacobi_ends(n, 0.0_dp, 0.0_dp, ends, st, x=x, wts=w)
        degree = 2 * n - 1 - merge(0, merge(2, 1, ends == GJP_ENDS_BOTH), ends == GJP_ENDS_NONE)
        do k = 0, degree
            exact = merge(2.0_dp / real(k + 1, dp), 0.0_dp, modulo(k, 2) == 0)
            call expect(st == 0 .and. abs(sum(w * x**k) - exact) <= 2.0_dp * n * eps, "exact degree")
        end do
    end do
end subroutine check_exactness

!> Barycentric weights against 1 / product (x(i) - x(j)). A rounded node is off by
!> at most eps/2, which changes the factor of a pair by eps over its distance.
subroutine check_barycentric(n, alpha, beta)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    real(dp) :: x(n), u(n), v(n), tol(n), top
    integer :: ends, st, i, j
    character(len=60) :: what
    do ends = GJP_ENDS_NONE, GJP_ENDS_BOTH
        write (what, '(A,I0,2ES11.3,A,I0)') "barycentric ", n, alpha, beta, " ends ", ends
        call gauss_jacobi_ends(n, alpha, beta, ends, st, x=x, bary_wts=u)
        call expect(st == 0, what)
        v = 1.0_dp
        tol = 2.0_dp * n * eps
        do i = 1, n
            do j = 1, n
                if (j == i) cycle
                v(i) = v(i) / (2.0_dp * (x(i) - x(j)))
                tol(i) = tol(i) + eps / abs(x(i) - x(j))
            end do
        end do
        top = maxval(abs(v))
        i = maxloc(abs(v), 1)
        call expect(all(abs(u - v / top) <= (tol + tol(i)) * abs(u)), what)
        call expect(abs(maxval(abs(u)) - 1.0_dp) <= 0.0_dp .and. u(n) > 0.0_dp, what)
    end do
end subroutine check_barycentric

!> Radau and Lobatto entry points against gauss_jacobi_ends.
subroutine check_other_names()
    integer, parameter :: n = 16
    character(len=10) :: methods(7)
    real(dp) :: x(n), w(n), xref(n), wref(n), tol
    integer :: st, i

    call gauss_jacobi_ends(n, -0.3_dp, 2.0_dp, GJP_ENDS_LEFT, st, x=xref, wts=wref)
    call gauss_radau_rule(n, -0.3_dp, 2.0_dp, -1, x, w, st)
    call expect(st == 0 .and. same(x, xref) .and. same(w, wref), "Radau rule with -1")
    call gauss_jacobi_ends(n, -0.3_dp, 2.0_dp, GJP_ENDS_RIGHT, st, x=xref, wts=wref)
    call gauss_radau_rule(n, -0.3_dp, 2.0_dp, 1, x, w, st)
    call expect(st == 0 .and. same(x, xref) .and. same(w, wref), "Radau rule with +1")

    call gauss_jacobi_ends(n, -0.3_dp, 2.0_dp, GJP_ENDS_BOTH, st, x=xref, wts=wref)
    call gauss_lobatto_rule(n, x, w, ierr=st, alpha=-0.3_dp, beta=2.0_dp)
    call expect(st == 0 .and. same(x, xref) .and. same(w, wref), "Lobatto rule")
    ! A node of the matrix methods is within n eps. Its distance to an end is above
    ! 3/n**2 and divides the weight.
    tol = real(n, dp)**3 * eps
    methods = [character(len=10) :: "rec", "glr", "sturm", "gw", "algo665", "algo665_dc", "rec_caf"]
    do i = 1, size(methods)
        call gauss_lobatto_rule(n, x, w, trim(methods(i)), st, -0.3_dp, 2.0_dp)
        call expect(st == 0 .and. all(abs(x - xref) <= n * eps) .and. &
                    all(abs(w - wref) <= tol * wref), "Lobatto rule by "//methods(i))
    end do
end subroutine check_other_names

pure logical function same(u, v)
    real(dp), intent(in) :: u(:), v(:)
    same = all(abs(u - v) <= 0.0_dp)
end function same

subroutine check_status()
    real(dp) :: x(2), w(2), lw(2), nan, inf
    real(dp) :: xb(3, 2), wb(3, 2)
    integer :: st

    nan = ieee_value(nan, ieee_quiet_nan)
    inf = ieee_value(inf, ieee_positive_inf)
    call expect(ends_status(2, 0.0_dp, 0.0_dp, -1) == 8, "ends below the list")
    call expect(ends_status(2, 0.0_dp, 0.0_dp, 4) == 8, "ends above the list")
    call expect(ends_status(0, 0.0_dp, 0.0_dp, GJP_ENDS_NONE) == 1, "no node")
    call expect(ends_status(1, 0.0_dp, 0.0_dp, GJP_ENDS_BOTH) == 1, "one node for two ends")
    call expect(ends_status(2, -1.0_dp, 0.0_dp, GJP_ENDS_NONE) == 2, "alpha = -1")
    call expect(ends_status(2, nan, 0.0_dp, GJP_ENDS_LEFT) == 2, "alpha NaN")
    call expect(ends_status(2, 0.0_dp, -1.5_dp, GJP_ENDS_RIGHT) == 3, "beta < -1")
    call expect(ends_status(2, 0.0_dp, inf, GJP_ENDS_BOTH) == 3, "beta infinite")
    call expect(ends_status(2, 2.0e60_dp, 0.0_dp, GJP_ENDS_NONE) == 7, "alpha above the limit")
    ! 2**(1e9) is no binary64 number, its logarithm is.
    call gauss_jacobi_ends(2, 1.0e9_dp, 0.0_dp, GJP_ENDS_NONE, st, wts=w)
    call expect(st == 7, "overflow of a weight")
    call gauss_jacobi_ends(2, 1.0e9_dp, 0.0_dp, GJP_ENDS_NONE, st, log_wts=lw)
    call expect(st == 0 .and. abs(log(sum(exp(lw - lw(1)))) + lw(1) - &
                                  ((1.0e9_dp + 1.0_dp) * log(2.0_dp) - log(1.0e9_dp + 1.0_dp))) &
                <= 4.0_dp * eps * lw(1), "logarithm of a large weight")

    call gauss_radau_rule(2, 0.0_dp, 0.0_dp, 0, x, w, st)
    call expect(st == 8, "Radau rule without an end")

    call expect(rule_status(0, 0.0_dp, 0.0_dp, "gst") == 1, "rule: no node")
    call expect(rule_status(2, -1.0_dp, 0.0_dp, "rec") == 2, "rule: alpha")
    call expect(rule_status(2, 0.0_dp, nan, "auto") == 3, "rule: beta")
    call expect(rule_status(2, 0.0_dp, 0.0_dp, "newton") == 4, "rule: unknown method")
    call expect(rule_status(30, 0.5_dp, 0.0_dp, "bogaert") == 5, "rule: bogaert with alpha")
    call expect(rule_status(20, 0.0_dp, 0.0_dp, "bogaert") == 6, "rule: bogaert below 21")
    call expect(rule_status(2, 0.0_dp, 1.0e9_dp, "gst") == 7, "rule: overflow")
    call expect(rule_status(2, 0.0_dp, 0.0_dp, "") == 0, "rule: blank method")
    call expect(rule_status(2, 0.0_dp, 0.0_dp, "gst                 ") == 0, "rule: padded name")
    call expect(rule_status(2, 0.0_dp, 0.0_dp, "gst                 x") == 4, "rule: long name")

    call gauss_lobatto_rule(1, x(:1), w(:1), ierr=st)
    call expect(st == 1, "Lobatto: one node")
    call gauss_lobatto_rule(2, x, w, "algo665", st, alpha=-2.0_dp)
    call expect(st == 2, "Lobatto: alpha")
    call gauss_lobatto_rule(2, x, w, "algo665", st, beta=nan)
    call expect(st == 3, "Lobatto: beta")
    call gauss_lobatto_rule(2, x, w, "newton", st)
    call expect(st == 4, "Lobatto: unknown method")
    call gauss_lobatto_rule(2, x, w, "bogaert", st)
    call expect(st == 5, "Lobatto: bogaert")

    call gauss_jacobi_batch_caf(3, 2, [0.0_dp, 0.5_dp], [0.0_dp, 0.5_dp], xb, wb, "newton", st)
    call expect(st == 4, "batch: unknown method")
end subroutine check_status

integer function ends_status(n, alpha, beta, ends) result(st)
    integer, intent(in) :: n, ends
    real(dp), intent(in) :: alpha, beta
    real(dp) :: x(n), w(n)
    call gauss_jacobi_ends(n, alpha, beta, ends, st, x=x, wts=w)
end function ends_status

integer function rule_status(n, alpha, beta, method) result(st)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta
    character(len=*), intent(in) :: method
    real(dp) :: x(n), w(n)
    call gauss_jacobi_rule(n, alpha, beta, x, w, method, st)
end function rule_status

!> A batch is the single rules side by side.
subroutine check_batch()
    integer, parameter :: n = 12
    real(dp), parameter :: alphas(3) = [0.0_dp, -0.9_dp, 30.0_dp], betas(3) = [0.0_dp, 4.0_dp, 0.5_dp]
    real(dp) :: xs(n, 3), ws(n, 3), x(n), w(n)
    integer :: i, st
    call gauss_jacobi_batch_caf(n, 3, alphas, betas, xs, ws, "auto", st)
    call expect(st == 0, "batch status")
    do i = 1, 3
        call gauss_jacobi_rule(n, alphas(i), betas(i), x, w)
        call expect(same(xs(:, i), x) .and. same(ws(:, i), w), "batch rule")
    end do
end subroutine check_batch

end program test_rule_family
