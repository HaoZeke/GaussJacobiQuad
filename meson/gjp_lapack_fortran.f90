! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief Fortran-ABI LAPACK Interface for Gauss Jacobi Polynomials
!> @details Selected by Meson when the chosen BLAS/LAPACK backend exports the
!> native Fortran DSTEQR routine without LAPACKE (e.g. FlexiBLAS built without
!> LAPACKE), avoiding a secondary liblapacke -> libblas/libopenblas dependency.
subroutine gjp_lapack_dsteqr_f77(compz, n, d, e, z, ldz, work, info)
implicit none

integer, parameter :: dp = kind(0.d0)
character(len=1), intent(in) :: compz
integer, intent(in) :: n, ldz
integer, intent(out) :: info
real(dp), intent(inout) :: d(*), e(*), z(ldz, *), work(*)

interface
    subroutine dsteqr(compz_f, n_f, d_f, e_f, z_f, ldz_f, work_f, info_f)
        implicit none
        integer, parameter :: dp = kind(0.d0)
        character(len=1), intent(in) :: compz_f
        integer, intent(in) :: n_f, ldz_f
        integer, intent(out) :: info_f
        real(dp), intent(inout) :: d_f(*), e_f(*), z_f(ldz_f, *), work_f(*)
    end subroutine dsteqr
end interface

call dsteqr(compz, n, d, e, z, ldz, work, info)
end subroutine gjp_lapack_dsteqr_f77

module gjp_lapack
implicit none

integer, parameter :: dp = kind(0.d0)

interface
    subroutine gjp_lapack_dsteqr_f77(compz, n, d, e, z, ldz, work, info)
        import :: dp
        character(len=1), intent(in) :: compz
        integer, intent(in) :: n, ldz
        integer, intent(out) :: info
        real(dp), intent(inout) :: d(*), e(*), z(ldz, *), work(*)
    end subroutine gjp_lapack_dsteqr_f77
end interface

contains

!> Fortran-shaped wrapper matching the historical DSTEQR call site in gjp_gw.
subroutine DSTEQR(COMPZ, N, D, E, Z, LDZ, WORK, INFO)
    character(len=1), intent(in) :: COMPZ
    integer, intent(in) :: N, LDZ
    integer, intent(out) :: INFO
    real(dp), intent(inout) :: D(*), E(*), Z(LDZ, *), WORK(*)

    call gjp_lapack_dsteqr_f77(COMPZ, N, D, E, Z, LDZ, WORK, INFO)
end subroutine DSTEQR

end module gjp_lapack
