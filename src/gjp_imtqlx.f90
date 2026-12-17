! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
module gjp_imtqlx
use gjp_types, only: dp
implicit none

contains

!> @brief Implicitly-shifted Modified QL factorization algorithm for symmetric tridiagonal matrices.
!>
!> Diagonalizes a real, symmetric, tridiagonal matrix and updates a single row vector `sol_vec`
!> of the eigenvector matrix Q (typically row 1 for Golub-Welsch weights).
subroutine imtqlx(mat_size, diag, off_diag, sol_vec)
    implicit none

    integer, intent(in) :: mat_size
    real(dp), intent(inout) :: diag(mat_size)
    real(dp), intent(inout) :: off_diag(mat_size)
    real(dp), intent(inout) :: sol_vec(mat_size)

    real(dp) :: precision, pivot_val, g_val, rot_val, scale_val, f_val, b_val, cos_val
    integer :: lower_bound, upper_bound, inner_i, i, iter_count
    integer, parameter :: max_iter = 30

    precision = epsilon(precision)
    off_diag(mat_size) = 0.0_dp

    do lower_bound = 1, mat_size
        iter_count = 0

        do while (iter_count < max_iter)
            do upper_bound = lower_bound, mat_size
                if (upper_bound == mat_size) exit
                if (abs(off_diag(upper_bound)) <= precision * (abs(diag(upper_bound)) + abs(diag(upper_bound + 1)))) exit
            end do

            pivot_val = diag(lower_bound)
            if (upper_bound == lower_bound) exit

            if (iter_count > max_iter) then
                print*," "
                print*,"IMTQLX - Fatal error."
                print*,"Iteration limit exceeded."
                stop "Terminating due to iteration limit exceeded."
            end if

            iter_count = iter_count + 1

            g_val = (diag(lower_bound + 1) - pivot_val) / (2.0_dp * off_diag(lower_bound))
            if (abs(g_val) > 1.0e150_dp) then
                rot_val = abs(g_val)
            else
                rot_val = sqrt(g_val * g_val + 1.0_dp)
            end if
            g_val = diag(upper_bound) - pivot_val + off_diag(lower_bound) / (g_val + sign(rot_val, g_val))

            scale_val = 1.0_dp
            cos_val = 1.0_dp
            pivot_val = 0.0_dp

            do inner_i = 1, upper_bound - lower_bound
                i = upper_bound - inner_i
                f_val = scale_val * off_diag(i)
                b_val = cos_val * off_diag(i)

                if (abs(g_val) <= abs(f_val)) then
                    cos_val = g_val / f_val
                    rot_val = sqrt(cos_val * cos_val + 1.0_dp)
                    off_diag(i + 1) = f_val * rot_val
                    scale_val = 1.0_dp / rot_val
                    cos_val = cos_val * scale_val
                else
                    scale_val = f_val / g_val
                    rot_val = sqrt(scale_val * scale_val + 1.0_dp)
                    off_diag(i + 1) = g_val * rot_val
                    cos_val = 1.0_dp / rot_val
                    scale_val = scale_val * cos_val
                end if

                g_val = diag(i + 1) - pivot_val
                rot_val = (diag(i) - g_val) * scale_val + 2.0_dp * cos_val * b_val
                pivot_val = scale_val * rot_val
                diag(i + 1) = g_val + pivot_val
                g_val = cos_val * rot_val - b_val

                f_val = sol_vec(i + 1)
                sol_vec(i + 1) = scale_val * sol_vec(i) + cos_val * f_val
                sol_vec(i) = cos_val * sol_vec(i) - scale_val * f_val
            end do

            diag(lower_bound) = diag(lower_bound) - pivot_val
            off_diag(lower_bound) = g_val
            off_diag(upper_bound) = 0.0_dp
        end do
    end do

    call dsort2a(mat_size, diag, sol_vec)
end subroutine imtqlx

!> Implicitly-shifted QL tracking ONLY row 1 (q_top) and row mat_size (q_bot)
!> of the orthogonal eigenvector matrix Q. O(n^2) time, O(n) memory leaf solver
!> for O(n^2) Cuppen-Gu-Eisenstat divide-and-conquer.
subroutine imtqlx_two_rows(mat_size, diag, off_diag, q_top, q_bot)
    integer, intent(in) :: mat_size
    real(dp), intent(inout) :: diag(mat_size)
    real(dp), intent(inout) :: off_diag(mat_size)
    real(dp), intent(out) :: q_top(mat_size), q_bot(mat_size)

    real(dp) :: precision, pivot_val, g_val, rot_val, scale_val, f_val, b_val, cos_val
    real(dp) :: qt, qb
    integer :: lower_bound, upper_bound, inner_i, i, iter_count
    integer, parameter :: max_iter = 30

    q_top = 0.0_dp
    q_bot = 0.0_dp
    if (mat_size <= 0) return
    q_top(1) = 1.0_dp
    q_bot(mat_size) = 1.0_dp
    if (mat_size == 1) return

    precision = epsilon(precision)
    off_diag(mat_size) = 0.0_dp

    do lower_bound = 1, mat_size
        iter_count = 0

        do while (iter_count < max_iter)
            do upper_bound = lower_bound, mat_size
                if (upper_bound == mat_size) exit
                if (abs(off_diag(upper_bound)) <= precision * (abs(diag(upper_bound)) + abs(diag(upper_bound + 1)))) exit
            end do

            pivot_val = diag(lower_bound)
            if (upper_bound == lower_bound) exit

            if (iter_count >= max_iter) then
                error stop "imtqlx_two_rows: iteration limit exceeded"
            end if

            iter_count = iter_count + 1

            g_val = (diag(lower_bound + 1) - pivot_val) / (2.0_dp * off_diag(lower_bound))
            if (abs(g_val) > 1.0e150_dp) then
                rot_val = abs(g_val)
            else
                rot_val = sqrt(g_val * g_val + 1.0_dp)
            end if
            g_val = diag(upper_bound) - pivot_val + off_diag(lower_bound) / (g_val + sign(rot_val, g_val))

            scale_val = 1.0_dp
            cos_val = 1.0_dp
            pivot_val = 0.0_dp

            do inner_i = 1, upper_bound - lower_bound
                i = upper_bound - inner_i
                f_val = scale_val * off_diag(i)
                b_val = cos_val * off_diag(i)

                if (abs(g_val) <= abs(f_val)) then
                    cos_val = g_val / f_val
                    rot_val = sqrt(cos_val * cos_val + 1.0_dp)
                    off_diag(i + 1) = f_val * rot_val
                    scale_val = 1.0_dp / rot_val
                    cos_val = cos_val * scale_val
                else
                    scale_val = f_val / g_val
                    rot_val = sqrt(scale_val * scale_val + 1.0_dp)
                    off_diag(i + 1) = g_val * rot_val
                    cos_val = 1.0_dp / rot_val
                    scale_val = scale_val * cos_val
                end if

                g_val = diag(i + 1) - pivot_val
                rot_val = (diag(i) - g_val) * scale_val + 2.0_dp * cos_val * b_val
                pivot_val = scale_val * rot_val
                diag(i + 1) = g_val + pivot_val
                g_val = cos_val * rot_val - b_val

                qt = q_top(i + 1)
                q_top(i + 1) = scale_val * q_top(i) + cos_val * qt
                q_top(i) = cos_val * q_top(i) - scale_val * qt

                qb = q_bot(i + 1)
                q_bot(i + 1) = scale_val * q_bot(i) + cos_val * qb
                q_bot(i) = cos_val * q_bot(i) - scale_val * qb
            end do

            diag(lower_bound) = diag(lower_bound) - pivot_val
            off_diag(lower_bound) = g_val
            off_diag(upper_bound) = 0.0_dp
        end do
    end do

    call dsort3a(mat_size, diag, q_top, q_bot)
end subroutine imtqlx_two_rows

!> O(n log n) in-place heapsort of x ascending, applying the same swaps to y.
subroutine dsort2a(n, x, y)
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n), y(n)
    integer :: start, end_idx, root, child
    real(dp) :: tx, ty

    if (n <= 1) return

    ! Build max-heap
    do start = n / 2, 1, -1
        root = start
        do
            child = 2 * root
            if (child > n) exit
            if (child + 1 <= n) then
                if (x(child + 1) > x(child)) child = child + 1
            end if
            if (x(root) < x(child)) then
                tx = x(root); x(root) = x(child); x(child) = tx
                ty = y(root); y(root) = y(child); y(child) = ty
                root = child
            else
                exit
            end if
        end do
    end do

    ! Extract elements in descending order to the end
    do end_idx = n, 2, -1
        tx = x(1); x(1) = x(end_idx); x(end_idx) = tx
        ty = y(1); y(1) = y(end_idx); y(end_idx) = ty
        root = 1
        do
            child = 2 * root
            if (child > end_idx - 1) exit
            if (child + 1 <= end_idx - 1) then
                if (x(child + 1) > x(child)) child = child + 1
            end if
            if (x(root) < x(child)) then
                tx = x(root); x(root) = x(child); x(child) = tx
                ty = y(root); y(root) = y(child); y(child) = ty
                root = child
            else
                exit
            end if
        end do
    end do
end subroutine dsort2a

!> O(n log n) in-place heapsort of x ascending, permuting y and z identically.
subroutine dsort3a(n, x, y, z)
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n), y(n), z(n)
    integer :: start, end_idx, root, child
    real(dp) :: tx, ty, tz

    if (n <= 1) return

    do start = n / 2, 1, -1
        root = start
        do
            child = 2 * root
            if (child > n) exit
            if (child + 1 <= n) then
                if (x(child + 1) > x(child)) child = child + 1
            end if
            if (x(root) < x(child)) then
                tx = x(root); x(root) = x(child); x(child) = tx
                ty = y(root); y(root) = y(child); y(child) = ty
                tz = z(root); z(root) = z(child); z(child) = tz
                root = child
            else
                exit
            end if
        end do
    end do

    do end_idx = n, 2, -1
        tx = x(1); x(1) = x(end_idx); x(end_idx) = tx
        ty = y(1); y(1) = y(end_idx); y(end_idx) = ty
        tz = z(1); z(1) = z(end_idx); z(end_idx) = tz
        root = 1
        do
            child = 2 * root
            if (child > end_idx - 1) exit
            if (child + 1 <= end_idx - 1) then
                if (x(child + 1) > x(child)) child = child + 1
            end if
            if (x(root) < x(child)) then
                tx = x(root); x(root) = x(child); x(child) = tx
                ty = y(root); y(root) = y(child); y(child) = ty
                tz = z(root); z(root) = z(child); z(child) = tz
                root = child
            else
                exit
            end if
        end do
    end do
end subroutine dsort3a

!> Same QL as imtqlx, but accumulates full orthogonal Q (starts as identity).
subroutine imtqlx_full(mat_size, diag, off_diag, qmat)
    integer, intent(in) :: mat_size
    real(dp), intent(inout) :: diag(mat_size)
    real(dp), intent(inout) :: off_diag(mat_size)
    real(dp), intent(inout) :: qmat(mat_size, mat_size)

    real(dp) :: precision, pivot_val, g_val, rot_val, scale_val, f_val, b_val, cos_val
    real(dp) :: qi, qip1
    integer :: lower_bound, upper_bound, inner_i, i, iter_count, col
    integer, parameter :: max_iter = 30

    precision = epsilon(precision)
    off_diag(mat_size) = 0.0_dp

    do lower_bound = 1, mat_size
        iter_count = 0
        do while (iter_count < max_iter)
            do upper_bound = lower_bound, mat_size
                if (upper_bound == mat_size) exit
                if (abs(off_diag(upper_bound)) <= precision * (abs(diag(upper_bound)) + abs(diag(upper_bound + 1)))) exit
            end do

            pivot_val = diag(lower_bound)
            if (upper_bound == lower_bound) exit

            if (iter_count > max_iter) then
                error stop "imtqlx_full: iteration limit exceeded"
            end if
            iter_count = iter_count + 1

            g_val = (diag(lower_bound + 1) - pivot_val) / (2.0_dp * off_diag(lower_bound))
            if (abs(g_val) > 1.0e150_dp) then
                rot_val = abs(g_val)
            else
                rot_val = sqrt(g_val * g_val + 1.0_dp)
            end if
            g_val = diag(upper_bound) - pivot_val + off_diag(lower_bound) / (g_val + sign(rot_val, g_val))
            scale_val = 1.0_dp
            cos_val = 1.0_dp
            pivot_val = 0.0_dp

            do inner_i = 1, upper_bound - lower_bound
                i = upper_bound - inner_i
                f_val = scale_val * off_diag(i)
                b_val = cos_val * off_diag(i)

                if (abs(g_val) <= abs(f_val)) then
                    cos_val = g_val / f_val
                    rot_val = sqrt(cos_val * cos_val + 1.0_dp)
                    off_diag(i + 1) = f_val * rot_val
                    scale_val = 1.0_dp / rot_val
                    cos_val = cos_val * scale_val
                else
                    scale_val = f_val / g_val
                    rot_val = sqrt(scale_val * scale_val + 1.0_dp)
                    off_diag(i + 1) = g_val * rot_val
                    cos_val = 1.0_dp / rot_val
                    scale_val = scale_val * cos_val
                end if

                g_val = diag(i + 1) - pivot_val
                rot_val = (diag(i) - g_val) * scale_val + 2.0_dp * cos_val * b_val
                pivot_val = scale_val * rot_val
                diag(i + 1) = g_val + pivot_val
                g_val = cos_val * rot_val - b_val

                do col = 1, mat_size
                    qi = qmat(col, i)
                    qip1 = qmat(col, i + 1)
                    qmat(col, i + 1) = scale_val * qi + cos_val * qip1
                    qmat(col, i) = cos_val * qi - scale_val * qip1
                end do
            end do

            diag(lower_bound) = diag(lower_bound) - pivot_val
            off_diag(lower_bound) = g_val
            off_diag(upper_bound) = 0.0_dp
        end do
    end do

    call dsort2a_q(mat_size, diag, qmat)
end subroutine imtqlx_full

!> Sort eigenvalues and permute columns of Q the same way.
subroutine dsort2a_q(n, x, qmat)
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n)
    real(dp), intent(inout) :: qmat(n, n)
    integer :: i, j, min_idx, row
    real(dp) :: temp

    do i = 1, n - 1
        min_idx = i
        do j = i + 1, n
            if (x(j) < x(min_idx)) min_idx = j
        end do
        if (min_idx /= i) then
            temp = x(i)
            x(i) = x(min_idx)
            x(min_idx) = temp
            do row = 1, n
                temp = qmat(row, i)
                qmat(row, i) = qmat(row, min_idx)
                qmat(row, min_idx) = temp
            end do
        end if
    end do
end subroutine dsort2a_q

end module gjp_imtqlx
