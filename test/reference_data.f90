! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Stored 60-digit references for the test programs.
!>
!> test/data/reference_rules.csv comes from scripts/make_reference_rules.py. Every
!> value is the 60-digit one rounded once to binary64.
module reference_data
use gjp_types, only: dp
implicit none
private
public :: sample_t, load_samples, last_of_rule

!> One node of one rule.
type :: sample_t
    integer :: n, node
    real(dp) :: alpha, beta
    character(len=5) :: ends ! none, left, right or both
    real(dp) :: x, one_minus_x, one_plus_x, weight, log_weight
end type sample_t

contains

!> Rows of the file named by the first argument, by default the path from the
!> root of the repository, where fpm runs the tests.
subroutine load_samples(rows)
    type(sample_t), allocatable, intent(out) :: rows(:)
    character(len=1024) :: path
    character(len=16) :: skip
    integer :: unit, ios, count, i

    path = "test/data/reference_rules.csv"
    if (command_argument_count() > 0) call get_command_argument(1, path)
    open (newunit=unit, file=trim(path), status="old", action="read")
    count = -1 ! the header
    do
        read (unit, '(A)', iostat=ios) skip
        if (ios /= 0) exit
        count = count + 1
    end do
    if (count < 1) error stop "no reference rows"
    allocate (rows(count))
    rewind (unit)
    read (unit, '(A)') skip
    do i = 1, count
        read (unit, *) rows(i)%n, rows(i)%alpha, rows(i)%beta, rows(i)%ends, rows(i)%node, &
            rows(i)%x, rows(i)%one_minus_x, rows(i)%one_plus_x, rows(i)%weight, &
            rows(i)%log_weight
    end do
    close (unit)
end subroutine load_samples

!> Index of the last row of the rule that starts at row first.
pure integer function last_of_rule(rows, first) result(last)
    type(sample_t), intent(in) :: rows(:)
    integer, intent(in) :: first
    last = first
    do while (last < size(rows))
        if (rows(last + 1)%n /= rows(first)%n .or. rows(last + 1)%ends /= rows(first)%ends .or. &
            abs(rows(last + 1)%alpha - rows(first)%alpha) > 0.0_dp .or. &
            abs(rows(last + 1)%beta - rows(first)%beta) > 0.0_dp) exit
        last = last + 1
    end do
end function last_of_rule

end module reference_data
