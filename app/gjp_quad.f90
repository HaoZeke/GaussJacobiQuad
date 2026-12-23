! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
program gjp_quad

use GaussJacobiQuad, only: gauss_jacobi
use gjp_types, only: dp
implicit none

integer :: n_points
real(dp) :: alpha, beta
real(dp), dimension(:), allocatable :: x, w
character(len=128) :: arg
character(len=:), allocatable :: method
integer :: idx

if (command_argument_count() /= 4) then
    print*,"Usage: ./gjp_quad <n_points> <alpha> <beta> <method>"
    print*,"  n_points: Number of quadrature points (integer)"
    print*,"  alpha: Parameter alpha for Gauss-Jacobi quadrature (must be > -1)"
    print*,"  beta: Parameter beta for Gauss-Jacobi quadrature (must be > -1)"
    print*,"  method: auto|gst|rec|glr|bogaert|gw|algo665|algo665_dc|sturm"
    print*," "
    print*,"The weight function is (1-x)^alpha*(1+x)^beta on [-1, 1]."
    print*,"rec_caf, glr_caf, bogaert_caf, algo665_dc_caf and sturm_caf divide the rule"
    print*,"between the images of a program built with a multi-image coarray library."
    error stop "Must supply 4 arguments"
end if
call get_command_argument(1, arg)
read (arg, *) n_points
allocate (x(n_points), w(n_points))

call get_command_argument(2, arg)
if (index(arg, '.') == 0) then
    print*,"alpha must include a decimal point"
    error stop
end if
read (arg, *) alpha

call get_command_argument(3, arg)
if (index(arg, '.') == 0) then
    print*,"beta must include a decimal point"
    error stop
end if
read (arg, *) beta

call get_command_argument(4, arg)
method = trim(arg)

call gauss_jacobi(n_points, alpha, beta, x, w, method)

! Multi-image: only image 1 prints to avoid duplicated lines
if (this_image() == 1) then
    do idx = 1, n_points
        print '(1X, A, 1P, E24.17, 2X, A, 1P, E23.17)', 'Root: ', x(idx), 'Weight: ', w(idx)
    end do
end if

deallocate (x, w)

end program gjp_quad
