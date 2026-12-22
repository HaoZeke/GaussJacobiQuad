! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief Implicitly shifted QL iteration for symmetric tridiagonal matrices.
module gjp_imtqlx
use gjp_types, only: dp
implicit none
private
public :: imtqlx

contains

!> @brief Implicitly-shifted Modified QL factorization algorithm for symmetric tridiagonal matrices.
!>
!> Diagonalizes a real, symmetric, tridiagonal matrix and updates chosen rows of
!> the eigenvector matrix Q. A rotation acts on two columns of Q, so every row is
!> updated on its own: Golub-Welsch weights need the first one, the leaves of the
!> divide and conquer the first and the last. O(n**2) time, O(n) memory.
!>
!> @param[in] mat_size Order of the matrix
!> @param[inout] diag Diagonal on entry, ascending eigenvalues on return
!> @param[inout] off_diag Subdiagonal in 1 .. mat_size-1. It is destroyed, and the
!>               last element is work space.
!> @param[inout] rows rows(:, j) belongs to column j of Q. On entry the wanted
!>               rows of the identity matrix.
!> @param[out] ok false when an eigenvalue needs more than 30 sweeps
subroutine imtqlx(mat_size, diag, off_diag, rows, ok)
    integer, intent(in) :: mat_size
    real(dp), intent(inout) :: diag(mat_size)
    real(dp), intent(inout) :: off_diag(mat_size)
    real(dp), intent(inout), contiguous :: rows(:, :)
    logical, intent(out) :: ok

    real(dp) :: precision, pivot_val, g_val, rot_val, scale_val, f_val, b_val, cos_val
    integer :: lower_bound, upper_bound, inner_i, i, iter_count, row
    integer, parameter :: max_iter = 30

    ok = .true.
    if (mat_size <= 1) return
    precision = epsilon(precision)
    off_diag(mat_size) = 0.0_dp

    do lower_bound = 1, mat_size
        iter_count = 0
        do
            do upper_bound = lower_bound, mat_size - 1
                if (abs(off_diag(upper_bound)) <= precision * (abs(diag(upper_bound)) + abs(diag(upper_bound + 1)))) exit
            end do
            if (upper_bound == lower_bound) exit

            iter_count = iter_count + 1
            if (iter_count > max_iter) then
                ok = .false.
                return
            end if

            pivot_val = diag(lower_bound)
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

                do row = 1, size(rows, 1)
                    f_val = rows(row, i + 1)
                    rows(row, i + 1) = scale_val * rows(row, i) + cos_val * f_val
                    rows(row, i) = cos_val * rows(row, i) - scale_val * f_val
                end do
            end do

            diag(lower_bound) = diag(lower_bound) - pivot_val
            off_diag(lower_bound) = g_val
            off_diag(upper_bound) = 0.0_dp
        end do
    end do

    call sort_columns(mat_size, diag, rows)
end subroutine imtqlx

!> Heapsort of x into ascending order. The columns of rows follow.
subroutine sort_columns(n, x, rows)
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n)
    real(dp), intent(inout), contiguous :: rows(:, :)
    integer :: start, last
    do start = n / 2, 1, -1
        call sift_down(start, n)
    end do
    do last = n, 2, -1
        call swap(1, last)
        call sift_down(1, last - 1)
    end do

contains

    subroutine sift_down(first, heap_size)
        integer, intent(in) :: first, heap_size
        integer :: root, child
        root = first
        do
            child = 2 * root
            if (child > heap_size) exit
            if (child < heap_size) then
                if (x(child + 1) > x(child)) child = child + 1
            end if
            if (.not. x(root) < x(child)) exit
            call swap(root, child)
            root = child
        end do
    end subroutine sift_down

    subroutine swap(i, j)
        integer, intent(in) :: i, j
        real(dp) :: temp
        integer :: row
        temp = x(i)
        x(i) = x(j)
        x(j) = temp
        do row = 1, size(rows, 1)
            temp = rows(row, i)
            rows(row, i) = rows(row, j)
            rows(row, j) = temp
        end do
    end subroutine swap

end subroutine sort_columns

end module gjp_imtqlx
