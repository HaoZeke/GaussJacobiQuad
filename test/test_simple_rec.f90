! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
program test_simple_rec
use GaussJacobiQuad
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
implicit none
integer, parameter :: n = 5
real(dp), parameter :: a = 0.0_dp, b = 12.0_dp
real(dp), dimension(n) :: x, w
integer :: i
character(len=:), allocatable :: method
method = "rec"
open (unit=10, file='gauss_jacobi_output.txt', status='unknown')

call gauss_jacobi(n, a, b, x, w, method)

do i = 1, n
    write (10, *) 'Root: ', x(i), ' Weight: ', w(i)
    print '(1X, A, 1P, E24.17, 2X, A, 1P, E23.17)', 'Root: ', x(i), 'Weight: ', w(i)
end do

close (10)

! The overflow node is the dps=30 root
! from scripts/jacobi_analytic_dps30.py.
! Its bound is 8 ulps of spacing(x),
! and the underflowing weight is stored as zero.
call check_row(1000, -0.9504_dp, 500.0_dp, -0.91524684767662390_dp)
call check_row(1000, -0.9504_dp, 500.0_dp, -0.91524684767662390_dp, "rec_caf")
call check_ordered(1200, -0.37_dp, 400.0_dp)
! The reference is the dps=30 weight
! from scripts/jacobi_analytic_dps30.py.
call check_one_weight(500, 0.0_dp, 1400.0_dp, 1, 2.0432609261285385e-221_dp)
call check_one_weight(500, 0.0_dp, 1400.0_dp, 4, 2.2581320955564203e-192_dp)
! Underflow slot. The node allowance is 16 spacings.
! The weight allowance is 1e-10 relative to the dps=30 value.
! Slot 906 stores the same weight as develop.
call check_class_slot(1000, 1000.0_dp, -0.9989_dp, 906, &
                       0.5075402308824403678_dp, 3.796424064502589812e-311_dp)
call check_class_slot(1000, 1000.0_dp, -0.9989_dp, 909, &
                       0.5148526611590482856_dp, 1.204154825205550973e-317_dp)
! Slot 906 stores this weight from gjp_jacobi_weights.
call check_evidenced_slot(1000, 1000.0_dp, -0.9989_dp, 906, &
                          3.79642406450346466e-311_dp)
! Regression guard. (129)_512 / 512! is 10**137.68, under 1e142,
! which sits under exponent 1024, so the unscaled sum at n=512 and
! parameters 128 is finite. The row checks that these bits stay put.
call check_box_corner()
! Interior abscissae at large parameters, where an envelope-based scale
! underflowed. The node is a 200-bit Newton root; mu0 is the closed form.
call check_interior_row(512, 2000.0_dp, 2000.0_dp, 358, &
                        0.21093842926873632160_dp, 0.039625843672087636_dp)

contains

    subroutine check_row(npts, alpha, beta, analytic_x, meth)
        integer, intent(in) :: npts
        real(dp), intent(in) :: alpha, beta, analytic_x
        character(len=*), intent(in), optional :: meth
        real(dp), allocatable :: xx(:), ww(:)
        character(len=:), allocatable :: method
        integer :: alloc_stat
        method = "rec"
        if (present(meth)) method = meth
        allocate (xx(npts), ww(npts), stat=alloc_stat)
        if (alloc_stat /= 0) then
            print '(A, I0)', 'allocate failed ', alloc_stat
            error stop 'allocate failed'
        end if
        call gauss_jacobi(npts, alpha, beta, xx, ww, method)
        call require_ordered(npts, xx, ww)
        if (abs(xx(1) - analytic_x) > 8.0_dp * spacing(analytic_x)) then
            print '(A, 1P, 2E24.16)', 'overflow node ', xx(1), analytic_x
            error stop 'overflow node missed the analytic root'
        end if
        if (.not. (abs(ww(1)) <= 0.0_dp)) error stop 'underflowing end weight was not stored as zero'
    end subroutine check_row

    subroutine check_ordered(npts, alpha, beta)
        integer, intent(in) :: npts
        real(dp), intent(in) :: alpha, beta
        real(dp), allocatable :: xx(:), ww(:)
        character(len=:), allocatable :: method
        integer :: alloc_stat
        method = "rec"
        allocate (xx(npts), ww(npts), stat=alloc_stat)
        if (alloc_stat /= 0) then
            print '(A, I0)', 'allocate failed ', alloc_stat
            error stop 'allocate failed'
        end if
        call gauss_jacobi(npts, alpha, beta, xx, ww, method)
        call require_ordered(npts, xx, ww)
    end subroutine check_ordered

    subroutine require_ordered(npts, xx, ww)
        integer, intent(in) :: npts
        real(dp), intent(in) :: xx(:), ww(:)
        integer :: k
        if (.not. ieee_is_finite(xx(1)) .or. .not. ieee_is_finite(ww(1))) &
            error stop 'slot is not finite'
        if (xx(1) <= -1.0_dp .or. ww(1) < 0.0_dp) error stop 'endpoint is outside the interval'
        do k = 2, npts
            if (.not. ieee_is_finite(xx(k)) .or. .not. ieee_is_finite(ww(k))) &
                error stop 'slot is not finite'
            if (ww(k) < 0.0_dp) error stop 'weight is negative'
            ! Underflowing weights are zero in binary64
            ! and their nodes may tie.
            if (ww(k) > tiny(1.0_dp) .and. ww(k - 1) > tiny(1.0_dp)) then
                if (xx(k) <= xx(k - 1)) error stop 'nodes are not ordered'
            end if
        end do
        if (xx(npts) >= 1.0_dp) error stop 'endpoint is outside the interval'
    end subroutine require_ordered

    subroutine check_one_weight(npts, alpha, beta, slot, w_ref)
        integer, intent(in) :: npts, slot
        real(dp), intent(in) :: alpha, beta, w_ref
        real(dp), allocatable :: xx(:), ww(:)
        character(len=:), allocatable :: method
        integer :: alloc_stat
        method = "rec"
        allocate (xx(npts), ww(npts), stat=alloc_stat)
        if (alloc_stat /= 0) then
            print '(A, I0)', 'allocate failed ', alloc_stat
            error stop 'allocate failed'
        end if
        call gauss_jacobi(npts, alpha, beta, xx, ww, method)
        if (.not. ieee_is_finite(ww(slot))) error stop 'scaled weight was not finite'
        if (abs(ww(slot) - w_ref) > 1.0e-10_dp * abs(w_ref)) then
            print '(A, I4, 1P, 2E24.16)', 'scaled weight ', slot, ww(slot), w_ref
            error stop 'scaled weight missed the analytic value'
        end if
    end subroutine check_one_weight

    subroutine check_class_slot(npts, alpha, beta, slot, x_ref, w_ref)
        integer, intent(in) :: npts, slot
        real(dp), intent(in) :: alpha, beta, x_ref, w_ref
        real(dp), allocatable :: xx(:), ww(:)
        real(dp) :: node_tol, weight_tol
        character(len=:), allocatable :: method
        integer :: alloc_stat
        method = "rec"
        allocate (xx(npts), ww(npts), stat=alloc_stat)
        if (alloc_stat /= 0) then
            print '(A, I0)', 'allocate failed ', alloc_stat
            error stop 'allocate failed'
        end if
        call gauss_jacobi(npts, alpha, beta, xx, ww, method)
        if (.not. ieee_is_finite(xx(slot)) .or. .not. ieee_is_finite(ww(slot))) then
            error stop 'class slot was not finite'
        end if
        if (abs(w_ref) < 1.0e-280_dp) then
            node_tol = 16.0_dp * spacing(x_ref)
            weight_tol = 1.0e-10_dp * abs(w_ref)
            if (weight_tol < 8.0_dp * tiny(1.0_dp) * epsilon(1.0_dp)) then
                weight_tol = 8.0_dp * tiny(1.0_dp) * epsilon(1.0_dp)
            end if
        else
            node_tol = 8.0_dp * spacing(x_ref)
            weight_tol = 1.0e-15_dp * abs(w_ref)
        end if
        if (abs(xx(slot) - x_ref) > node_tol) then
            print '(A, I4, 1P, 2E24.16)', 'class node ', slot, xx(slot), x_ref
            error stop 'class node missed the analytic root'
        end if
        if (abs(ww(slot) - w_ref) > weight_tol) then
            print '(A, I4, 1P, 2E24.16)', 'class weight ', slot, ww(slot), w_ref
            error stop 'class weight missed the analytic value'
        end if
    end subroutine check_class_slot

    subroutine check_evidenced_slot(npts, alpha, beta, slot, w_pin)
        integer, intent(in) :: npts, slot
        real(dp), intent(in) :: alpha, beta, w_pin
        real(dp), allocatable :: xx(:), ww(:)
        character(len=:), allocatable :: method
        integer :: alloc_stat
        method = "rec"
        allocate (xx(npts), ww(npts), stat=alloc_stat)
        if (alloc_stat /= 0) then
            print '(A, I0)', 'allocate failed ', alloc_stat
            error stop 'allocate failed'
        end if
        call gauss_jacobi(npts, alpha, beta, xx, ww, method)
        if (ww(slot) /= w_pin) then
            print '(A, I4, 1P, 2E24.16)', 'evidenced weight ', slot, ww(slot), w_pin
            error stop 'evidenced weight moved'
        end if
    end subroutine check_evidenced_slot

    subroutine check_box_corner()
        integer, parameter :: npts = 512
        real(dp), parameter :: alpha = 128.0_dp, beta = 128.0_dp
        real(dp), parameter :: x_end = 0.97671494088907074_dp
        real(dp), parameter :: w_end = 2.1069579894850076e-174_dp
        real(dp), allocatable :: xx(:), ww(:)
        character(len=:), allocatable :: method
        integer :: alloc_stat
        method = "rec"
        allocate (xx(npts), ww(npts), stat=alloc_stat)
        if (alloc_stat /= 0) then
            print '(A, I0)', 'allocate failed ', alloc_stat
            error stop 'allocate failed'
        end if
        call gauss_jacobi(npts, alpha, beta, xx, ww, method)
        call require_ordered(npts, xx, ww)
        if (abs(xx(1) + x_end) > 0.0_dp .or. abs(xx(npts) - x_end) > 0.0_dp) then
            print '(A, 1P, 2E24.16)', 'box corner node ', xx(1), xx(npts)
            error stop 'box corner node moved'
        end if
        if (abs(ww(1) - w_end) > 0.0_dp .or. abs(ww(npts) - w_end) > 0.0_dp) then
            print '(A, 1P, 2E24.16)', 'box corner weight ', ww(1), ww(npts)
            error stop 'box corner weight moved'
        end if
    end subroutine check_box_corner

    subroutine check_interior_row(npts, alpha, beta, slot, x_ref, mu0)
        integer, intent(in) :: npts, slot
        real(dp), intent(in) :: alpha, beta, x_ref, mu0
        real(dp), allocatable :: xx(:), ww(:)
        character(len=:), allocatable :: method
        integer :: alloc_stat
        method = "rec"
        allocate (xx(npts), ww(npts), stat=alloc_stat)
        if (alloc_stat /= 0) then
            print '(A, I0)', 'allocate failed ', alloc_stat
            error stop 'allocate failed'
        end if
        call gauss_jacobi(npts, alpha, beta, xx, ww, method)
        call require_ordered(npts, xx, ww)
        if (abs(xx(slot) - x_ref) > 1.0e-15_dp * (1.0_dp + abs(x_ref))) then
            print '(A, I4, 1P, 2E24.16)', 'interior node ', slot, xx(slot), x_ref
            error stop 'interior node missed the reference root'
        end if
        if (abs(sum(ww) - mu0) > 1.0e-10_dp * mu0) then
            print '(A, 1P, 2E24.16)', 'interior weight sum ', sum(ww), mu0
            error stop 'interior weights do not sum to mu0'
        end if
    end subroutine check_interior_row

end program test_simple_rec
