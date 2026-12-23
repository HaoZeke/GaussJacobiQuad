! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Method auto-selection policy for GaussJacobiQuad.
!>
!>  1. alpha = beta = 0         -> bogaert; bogaert_caf on several images if
!>                                 the rule is not a stored one
!>  2. alpha or beta above 1e60 -> algo665
!>  3. everything else          -> gst
!>
!> gst rounds every node and weight from double-double values at O(n) cost, for
!> any parameters up to its limit, so no table of crossover points between less
!> accurate kernels is needed. bogaert has no iteration and costs less than a
!> tenth of that (Bogaert, SIAM J. Sci. Comput. 36, 2014, A1008,
!> doi:10.1137/140954969). Its relative errors are at most 7e-16. Past the limit
!> of the double-double recurrence only the matrix methods are left.
module gjp_auto
use gjp_types, only: dp
use gjp_dd, only: jacobi_max_parameter
use gjp_legendre_table, only: legendre_table_last
implicit none

private
public :: select_method_auto, auto_method

!> Room for every method name. Names of this length need no allocation, which
!> would show in the cost of a stored or a small rule.
integer, parameter, public :: method_len = 16

contains

!> Name of the method the policy takes for a rule.
function select_method_auto(npts, alpha, beta) result(method)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    character(len=:), allocatable :: method
    method = trim(auto_method(npts, alpha, beta))
end function select_method_auto

!> The same name, padded with blanks to method_len characters.
pure function auto_method(npts, alpha, beta) result(method)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    character(len=method_len) :: method

    if (max(abs(alpha), abs(beta)) <= 0.0_dp) then
        method = "bogaert"
        if (npts > legendre_table_last .and. num_images() > 1) method = "bogaert_caf"
    else if (max(alpha, beta) > jacobi_max_parameter) then
        method = "algo665"
    else
        method = "gst"
    end if
end function auto_method

end module gjp_auto
