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
!>  1. alpha = beta = 0 and n >= 48       -> bogaert, bogaert_caf on several images
!>  2. alpha or beta above 1e60           -> algo665
!>  3. everything else                    -> gst
!>
!> gst rounds every node and weight from double-double values at O(n) cost, for
!> any parameters up to its limit, so no table of crossover points between less
!> accurate kernels is needed. bogaert has no iteration and costs less than a
!> tenth of that (Bogaert, SIAM J. Sci. Comput. 36, 2014, A1008,
!> doi:10.1137/140954969). The remainder of its expansion shows in the weights
!> up to n = 41. From 42 on only rounding is left, a relative error of at most
!> 7e-16, and 48 keeps a margin. Past the limit of the double-double recurrence
!> only the matrix methods are left.
module gjp_auto
use gjp_types, only: dp
use gjp_dd, only: jacobi_max_parameter
implicit none

private
public :: select_method_auto

!> Orders from this one on go to the expansion of Bogaert when alpha = beta = 0.
integer, parameter :: legendre_expansion_n = 48

contains

!> Name of the method the policy takes for a rule.
function select_method_auto(npts, alpha, beta) result(method)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    character(len=:), allocatable :: method

    if (max(abs(alpha), abs(beta)) <= 0.0_dp .and. npts >= legendre_expansion_n) then
        method = "bogaert"
        if (num_images() > 1) method = "bogaert_caf"
    else if (max(alpha, beta) > jacobi_max_parameter) then
        method = "algo665"
    else
        method = "gst"
    end if
end function select_method_auto

end module gjp_auto
