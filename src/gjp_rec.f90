! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> @brief Recurrence-based Gauss-Jacobi quadrature (Hale-Townsend 2013).
!!
!! @details Computes Gauss-Jacobi nodes and weights using precomputed
!! three-term Jacobi recurrence coefficients, DLMF 18.9.15 derivative
!! identity, safeguarded Jacobi ODE Halley cubic iteration, cache-blocked
!! SIMD tiling, symmetry short-circuiting for alpha == beta, and
!! double-double derivative weights (gjp_jacobi_weights).
!! A non-finite three-term sum is recomputed with a power-of-two scale.
!!
!! DOI: 10.1137/120889873; docs/refs.bib key haleFastAccurateComputation2013
!!
!! Coarray Fortran: `gauss_jacobi_rec_caf` partitions independent Halley node
!! indices across images (`this_image` / `num_images`), then gathers via coarrays.
module gjp_rec
use gjp_types, only: dp
use gjp_constants, only: pi
use gjp_common, only: gjp_jacobi_weights
use rgsafemath, only: sincospi_certified_slice
implicit none

private
public :: gauss_jacobi_rec, gauss_jacobi_rec_caf
public :: caf_root_owner, caf_owns_index, gjp_mu0_times_qsq

integer, parameter :: rec_tile = 64
real(dp), parameter :: ln2_dp = 0.693147180559945309417232121458176568_dp
! Binary64 maxexponent. A sum of two products stays finite
! two binades under this top, which is the exp_top - 2 bound.
integer, parameter :: exp_top = maxexponent(1.0_dp)
! scale_guard sits above the envelope floor. The floor falls by
! at most one per degree, since 0.5*log2((k+1)/k) <= 0.5.
! The three-term step is a sum of two products and needs one
! more binade. scale_guard = 1 + 1.
integer, parameter :: scale_guard = 1 + 1
! The evaluator is the procedure argument.
! A call passes one tile of abscissae and writes P and Pp.
abstract interface
    pure subroutine rec_node_eval(x, npts, alpha, beta, c_b, c_c, c_d, p, pp)
        import :: dp
        implicit none
        real(dp), intent(in) :: x(:), alpha, beta
        integer, intent(in) :: npts
        real(dp), intent(in) :: c_b(*), c_c(*), c_d(*)
        real(dp), intent(out) :: p(:), pp(:)
    end subroutine rec_node_eval
end interface

contains

!> Returns ascending Gauss-Jacobi nodes and weights on [-1, 1] (serial).
subroutine gauss_jacobi_rec(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer :: n1, n2, idx
    real(dp), allocatable :: x1(:), ders1(:), x2(:), ders2(:), ders(:)
    real(dp), allocatable :: x_keep(:), d_keep(:)
    real(dp) :: s_abs
    logical :: conv1, conv2

    if (npts == 1) then
        x(1) = (beta - alpha) / ((1.0_dp + alpha) + (1.0_dp + beta))
        wts(1) = gjp_mu0_times_qsq(alpha, beta, 1.0_dp)
        return
    end if

    n1 = (npts + 1) / 2
    n2 = npts / 2
    allocate (x1(n1), ders1(n1), ders(npts))

    call recurrence(npts, n1, alpha, beta, x1, ders1, conv1)
    conv2 = .true.

    if (alpha == beta) then
        ! Symmetric Jacobi weight: mirror the right half onto the left half.
        if (mod(npts, 2) == 1) x1(1) = 0.0_dp
        do idx = 1, n2
            x(idx) = -x1(n1 - idx + 1)
            ders(idx) = ders1(n1 - idx + 1)
        end do
        do idx = 1, n1
            x(n2 + idx) = x1(idx)
            ders(n2 + idx) = ders1(idx)
        end do
    else
        allocate (x2(n2), ders2(n2))
        call recurrence(npts, n2, beta, alpha, x2, ders2, conv2)
        do idx = 1, n2
            x(idx) = -x2(n2 - idx + 1)
            ders(idx) = ders2(n2 - idx + 1)
        end do
        do idx = 1, n1
            x(n2 + idx) = x1(idx)
            ders(n2 + idx) = ders1(idx)
        end do
        deallocate (x2, ders2)
    end if

    deallocate (x1, ders1)

    ! A non-finite sum takes one scaled repair through the finder.
    s_abs = 0.0_dp
    do idx = 1, npts
        s_abs = s_abs + abs(x(idx)) + abs(ders(idx))
    end do
    if (.not. (s_abs <= huge(1.0_dp))) then
        call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &
                                          eval_jacobi_scaled_tile, x_keep, d_keep)
    else
        call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &
                                          eval_jacobi_scalar_precomp, x_keep, d_keep)
        s_abs = 0.0_dp
        do idx = 1, npts
            s_abs = s_abs + abs(x(idx)) + abs(ders(idx))
        end do
        if (.not. (s_abs <= huge(1.0_dp))) then
            ! The copies were saved before the scalar finder wrote.
            x = x_keep
            ders = d_keep
            call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &
                                              eval_jacobi_scaled_tile, x_keep, d_keep)
        end if
    end if

    call gjp_jacobi_weights(npts, alpha, beta, x, wts)
    deallocate (ders)
end subroutine gauss_jacobi_rec

!> Coarray-parallel recurrence path. Partition independent half-interval Halley
!> roots across images, gather with coarrays, then form nodes/weights.
subroutine gauss_jacobi_rec_caf(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer :: n1, n2, idx
    real(dp), allocatable :: x1(:), ders1(:), x2(:), ders2(:), ders(:)
    real(dp), allocatable :: x_keep(:), d_keep(:)
    logical :: conv1, conv2

    if (npts == 1) then
        x(1) = (beta - alpha) / ((1.0_dp + alpha) + (1.0_dp + beta))
        wts(1) = gjp_mu0_times_qsq(alpha, beta, 1.0_dp)
        return
    end if

    n1 = (npts + 1) / 2
    n2 = npts / 2
    allocate (x1(n1), ders1(n1), ders(npts))

    call recurrence_caf(npts, n1, alpha, beta, x1, ders1, conv1)
    conv2 = .true.

    if (alpha == beta) then
        if (mod(npts, 2) == 1) x1(1) = 0.0_dp
        do idx = 1, n2
            x(idx) = -x1(n1 - idx + 1)
            ders(idx) = ders1(n1 - idx + 1)
        end do
        do idx = 1, n1
            x(n2 + idx) = x1(idx)
            ders(n2 + idx) = ders1(idx)
        end do
    else
        allocate (x2(n2), ders2(n2))
        call recurrence_caf(npts, n2, beta, alpha, x2, ders2, conv2)
        do idx = 1, n2
            x(idx) = -x2(n2 - idx + 1)
            ders(idx) = ders2(n2 - idx + 1)
        end do
        do idx = 1, n1
            x(n2 + idx) = x1(idx)
            ders(n2 + idx) = ders1(idx)
        end do
        deallocate (x2, ders2)
    end if

    call verify_and_repair_rec_roots(npts, alpha, beta, x, ders, conv1 .and. conv2, &
                                      eval_jacobi_scalar_precomp, x_keep, d_keep)

    call gjp_jacobi_weights(npts, alpha, beta, x, wts)
    deallocate (x1, ders1, ders)
end subroutine gauss_jacobi_rec_caf

!> Image that owns 1-based index `i` under round-robin striding (1..nimg).
pure integer function caf_root_owner(i, nimg) result(owner)
    integer, intent(in) :: i, nimg
    if (nimg <= 1) then
        owner = 1
    else
        owner = mod(i - 1, nimg) + 1
    end if
end function caf_root_owner

!> True if image `me` owns index `i`.
pure logical function caf_owns_index(i, me, nimg) result(owns)
    integer, intent(in) :: i, me, nimg
    owns = (caf_root_owner(i, nimg) == me)
end function caf_owns_index

!> Precompute three-term Jacobi recurrence coefficients once for k = 1..npts-1:
!>   P_{k+1}(x) = (c_b(k) + c_c(k)*x) * P_k(x) - c_d(k) * P_{k-1}(x)
pure subroutine precompute_jacobi_coeffs(npts, alpha, beta, c_b, c_c, c_d)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: c_b(max(1, npts - 1)), c_c(max(1, npts - 1)), c_d(max(1, npts - 1))
    integer :: k
    real(dp) :: ab, abp2, a2mb2, rk, twok_ab, kapb1, inv_a

    ab = alpha + beta
    abp2 = (1.0_dp + alpha) + (1.0_dp + beta)
    a2mb2 = (alpha - beta) * ab
    do k = 1, npts - 1
        rk = real(k, dp)
        twok_ab = abp2 + 2.0_dp * (rk - 1.0_dp)
        kapb1 = abp2 + (rk - 1.0_dp)
        inv_a = 1.0_dp / (2.0_dp * (rk + 1.0_dp) * kapb1 * twok_ab)
        c_b(k) = (twok_ab + 1.0_dp) * a2mb2 * inv_a
        c_c(k) = twok_ab * (twok_ab + 1.0_dp) * (twok_ab + 2.0_dp) * inv_a
        c_d(k) = 2.0_dp * (rk + alpha) * (rk + beta) * (twok_ab + 2.0_dp) * inv_a
    end do
end subroutine precompute_jacobi_coeffs

!> Evaluate P_n(x) and P_n'(x) on a cache-friendly tile using precomputed
!> coefficients and the zero-cost DLMF 18.9.15 derivative identity.
pure subroutine eval_jacobi_tile(nt, x, npts, alpha, beta, c_b, c_c, c_d, P, Pp)
    integer, intent(in) :: nt, npts
    real(dp), intent(in) :: x(nt), alpha, beta
    real(dp), intent(in) :: c_b(*), c_c(*), c_d(*)
    real(dp), intent(out) :: P(nt), Pp(nt)
    real(dp) :: Pm1(nt), Pa1(nt)
    real(dp) :: rn, ab, amb, two_n_ab, na_nb2, cb, cc, cd, c0, c1
    integer :: k, j

    if (npts == 0) then
        P = 1.0_dp
        Pp = 0.0_dp
        return
    end if

    ab = alpha + beta
    amb = alpha - beta
    c0 = 0.5_dp * amb
    c1 = 0.5_dp * ((1.0_dp + alpha) + (1.0_dp + beta))

    do j = 1, nt
        Pm1(j) = 1.0_dp
        P(j) = c0 + c1 * x(j)
    end do

    if (npts == 1) then
        Pp = c1
        return
    end if

    do k = 1, npts - 1
        cb = c_b(k)
        cc = c_c(k)
        cd = c_d(k)
        do j = 1, nt
            Pa1(j) = (cb + cc * x(j)) * P(j) - cd * Pm1(j)
            Pm1(j) = P(j)
            P(j) = Pa1(j)
        end do
    end do

    ! DLMF 18.9.15: exact P_n'(x) from (P_n(x), P_{n-1}(x)) without a Pp loop.
    ! Factored (1 - x)*(1 + x) avoids Sterbenz-preventable cancellation near |x| -> 1.
    rn = real(npts, dp)
    two_n_ab = 2.0_dp * rn + ab
    na_nb2 = 2.0_dp * (rn + alpha) * (rn + beta)
    do j = 1, nt
        Pp(j) = (rn * (amb - two_n_ab * x(j)) * P(j) + na_nb2 * Pm1(j)) / &
                (((1.0_dp - x(j)) * (1.0_dp + x(j))) * two_n_ab)
    end do
end subroutine eval_jacobi_tile

!> Scalar evaluation using precomputed coefficients and DLMF 18.9.15.
pure subroutine eval_jacobi_scalar_precomp(x, npts, alpha, beta, c_b, c_c, c_d, P, Pp)
    real(dp), intent(in) :: x(:), alpha, beta
    integer, intent(in) :: npts
    real(dp), intent(in) :: c_b(*), c_c(*), c_d(*)
    real(dp), intent(out) :: P(:), Pp(:)
    real(dp) :: Pm1, Pa1, rn, ab, amb, two_n_ab, na_nb2, xj, Pj
    integer :: nt, k, j

    nt = size(x)
    if (nt < 1) return
    if (npts == 0) then
        P(1:nt) = 1.0_dp
        Pp(1:nt) = 0.0_dp
        return
    end if
    ab = alpha + beta
    amb = alpha - beta
    if (npts == 1) then
        do j = 1, nt
            P(j) = 0.5_dp * (amb + ((1.0_dp + alpha) + (1.0_dp + beta)) * x(j))
            Pp(j) = 0.5_dp * ((1.0_dp + alpha) + (1.0_dp + beta))
        end do
        return
    end if
    rn = real(npts, dp)
    two_n_ab = 2.0_dp * rn + ab
    na_nb2 = 2.0_dp * (rn + alpha) * (rn + beta)
    do j = 1, nt
        xj = x(j)
        Pm1 = 1.0_dp
        Pj = 0.5_dp * (amb + ((1.0_dp + alpha) + (1.0_dp + beta)) * xj)
        do k = 1, npts - 1
            Pa1 = (c_b(k) + c_c(k) * xj) * Pj - c_d(k) * Pm1
            Pm1 = Pj
            Pj = Pa1
        end do
        P(j) = Pj
        Pp(j) = (rn * (amb - two_n_ab * xj) * Pj + na_nb2 * Pm1) / &
                (((1.0_dp - xj) * (1.0_dp + xj)) * two_n_ab)
    end do
end subroutine eval_jacobi_scalar_precomp


!> Fast Airy/Chebyshev approximation to first positive zero j_{nu,1} of J_nu
!> for boundary root starters when alpha or beta is large.
pure real(dp) function rec_bessel_j1(nu) result(j1)
    real(dp), intent(in) :: nu
    real(dp) :: cbrt, inv, inv3, inv5
    if (nu <= 2.0_dp) then
        j1 = sqrt(max(1.0e-12_dp, nu + 1.0_dp)) * (2.4048255576957728_dp + 0.42_dp * nu)
    else
        cbrt = nu**(1.0_dp / 3.0_dp)
        inv = 1.0_dp / cbrt
        inv3 = inv * inv * inv
        inv5 = inv3 * inv * inv
        j1 = nu + 1.8557570814892385_dp * cbrt + 1.0331503036492368_dp * inv &
             - 0.0039740570689507454_dp * inv3 - 0.090762742004126111_dp * inv5
    end if
end function rec_bessel_j1

subroutine recurrence(npts, n2, alpha, beta, x, PP, converged)
    integer, intent(in) :: npts, n2
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(n2), PP(n2)
    logical, intent(out) :: converged
    real(dp), allocatable :: c_b(:), c_c(:), c_d(:)
    real(dp), allocatable :: frac_t(:), sin_t(:), cos_t(:)
    real(dp) :: xt(rec_tile), Pt(rec_tile), PPt(rec_tile), dxt(rec_tile)
    real(dp) :: inv_denom, inv_d2, ca, cb, C_ang, T_ang, delta_T, half_c, tn
    real(dp) :: nscale, jnu, one_mx2, rel_dx, max_rel_dx
    real(dp) :: r_val, ode_c, denom_h, dx_val, max_dx, lam, amb, ab2, x_new
    integer :: i, j, j0, j1, nt, r_i, it
    real(dp), parameter :: tol = 1.0e-14_dp

    converged = .true.
    if (n2 <= 0) return

    allocate (c_b(max(1, npts - 1)), c_c(max(1, npts - 1)), c_d(max(1, npts - 1)))
    call precompute_jacobi_coeffs(npts, alpha, beta, c_b, c_c, c_d)

    allocate (frac_t(n2), sin_t(n2), cos_t(n2))
    inv_denom = 1.0_dp / (2.0_dp * real(npts, dp) + alpha + beta + 1.0_dp)
    inv_d2 = inv_denom * inv_denom
    nscale = real(npts, dp) + 0.5_dp * (alpha + beta + 1.0_dp)
    ca = 0.25_dp - alpha * alpha
    cb = 0.25_dp - beta * beta
    do i = 1, n2
        r_i = n2 - i + 1
        C_ang = (2.0_dp * real(r_i, dp) + alpha - 0.5_dp) * pi * inv_denom
        half_c = 0.5_dp * C_ang
        tn = tan(half_c)
        delta_T = inv_d2 * (ca / tn - cb * tn)
        T_ang = C_ang + delta_T
        ! Guard Gatteschi-Pittai perturbation when alpha or beta is large near r_i = 1.
        if (abs(delta_T) > 0.4_dp * C_ang .or. T_ang <= 0.05_dp * C_ang .or. &
            T_ang >= pi - 0.05_dp * (pi - C_ang)) then
            if (r_i <= 4 .and. alpha > 1.0_dp) then
                jnu = rec_bessel_j1(alpha) + real(r_i - 1, dp) * pi
                T_ang = min(pi - 1.0e-6_dp, max(1.0e-6_dp, jnu / nscale))
            else
                T_ang = min(pi - 1.0e-6_dp, max(1.0e-6_dp, C_ang))
            end if
        end if
        frac_t(i) = T_ang / pi
    end do
    call sincospi_certified_slice(frac_t, sin_t, cos_t)
    do i = 1, n2
        x(i) = min(1.0_dp - 1.0e-15_dp, max(-1.0_dp + 1.0e-15_dp, cos_t(i)))
    end do
    deallocate (frac_t, sin_t, cos_t)

    amb = alpha - beta
    ab2 = alpha + beta + 2.0_dp
    lam = real(npts, dp) * (real(npts, dp) + alpha + beta + 1.0_dp)

    ! Cache-blocked SIMD tiling: keep active tile in L1/registers while streaming
    ! the precomputed recurrence arrays once per Halley iteration.
    do j0 = 1, n2, rec_tile
        j1 = min(n2, j0 + rec_tile - 1)
        nt = j1 - j0 + 1
        xt(1:nt) = x(j0:j1)
        max_dx = 1.0_dp
        max_rel_dx = 1.0_dp
        do it = 1, 10
            call eval_jacobi_tile(nt, xt(1:nt), npts, alpha, beta, c_b, c_c, c_d, Pt(1:nt), PPt(1:nt))
            max_dx = 0.0_dp
            max_rel_dx = 0.0_dp
            do j = 1, nt
                one_mx2 = (1.0_dp - xt(j)) * (1.0_dp + xt(j))
                r_val = Pt(j) / PPt(j)
                ode_c = (amb + ab2 * xt(j)) / one_mx2
                denom_h = 1.0_dp - 0.5_dp * r_val * ode_c
                if (denom_h > 0.25_dp .and. denom_h < 4.0_dp) then
                    dx_val = -r_val / denom_h
                else
                    dx_val = -r_val
                end if
                if (abs(dx_val) > 0.25_dp) dx_val = sign(0.25_dp, dx_val)
                x_new = xt(j) + dx_val
                if (x_new <= -1.0_dp + 1.0e-15_dp) x_new = 0.5_dp * (xt(j) - 1.0_dp)
                if (x_new >= 1.0_dp - 1.0e-15_dp) x_new = 0.5_dp * (xt(j) + 1.0_dp)
                dxt(j) = x_new - xt(j)
                xt(j) = x_new
                if (abs(dxt(j)) > max_dx) max_dx = abs(dxt(j))
                rel_dx = abs(dxt(j)) / max(1.0e-15_dp, 1.0_dp - abs(xt(j)))
                if (rel_dx > max_rel_dx) max_rel_dx = rel_dx
            end do
            if (max_dx <= tol) exit
        end do
        if (max_dx > tol) converged = .false.

        if (max_rel_dx <= 1.0e-9_dp) then
            ! Exact first-order ODE derivative update: O((dx/(1-|x|))^2) <= 1e-18.
            do j = 1, nt
                one_mx2 = (1.0_dp - xt(j)) * (1.0_dp + xt(j))
                ode_c = (amb + ab2 * xt(j)) / one_mx2
                PPt(j) = PPt(j) + dxt(j) * (ode_c * PPt(j) - lam * Pt(j) / one_mx2)
            end do
        else
            call eval_jacobi_tile(nt, xt(1:nt), npts, alpha, beta, c_b, c_c, c_d, Pt(1:nt), PPt(1:nt))
        end if
        x(j0:j1) = xt(1:nt)
        PP(j0:j1) = PPt(1:nt)
    end do

    deallocate (c_b, c_c, c_d)
end subroutine recurrence

!> Partition Halley roots across images; gather with coarrays after sync.
subroutine recurrence_caf(npts, n2, alpha, beta, x, PP, converged)
    integer, intent(in) :: npts, n2
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(n2), PP(n2)
    logical, intent(out) :: converged
    real(dp), allocatable :: x_caf(:) [:], PP_caf(:) [:]
    logical, allocatable :: conv_caf[:]
    real(dp), allocatable :: c_b(:), c_c(:), c_d(:)
    integer :: me, nimg, i, img, r_i, l
    real(dp) :: inv_denom, inv_d2, ca, cb, C_ang, T_ang, delta_T, tn, nscale, jnu, one_mx2
    real(dp) :: dx, x_i, P_val, PP_val, r_val, ode_c, denom_h, x_new, amb, ab2, lam
    real(dp) :: xv(1), pv(1), ppv(1)
    real(dp), parameter :: tol = 1.0e-14_dp

    converged = .true.
    if (n2 <= 0) return

    me = this_image()
    nimg = num_images()

    allocate (c_b(max(1, npts - 1)), c_c(max(1, npts - 1)), c_d(max(1, npts - 1)))
    call precompute_jacobi_coeffs(npts, alpha, beta, c_b, c_c, c_d)

    allocate (x_caf(n2) [*], PP_caf(n2) [*], conv_caf[*])
    x_caf = 0.0_dp
    PP_caf = 0.0_dp
    conv_caf = .true.

    inv_denom = 1.0_dp / (2.0_dp * real(npts, dp) + alpha + beta + 1.0_dp)
    inv_d2 = inv_denom * inv_denom
    nscale = real(npts, dp) + 0.5_dp * (alpha + beta + 1.0_dp)
    ca = 0.25_dp - alpha * alpha
    cb = 0.25_dp - beta * beta
    amb = alpha - beta
    ab2 = alpha + beta + 2.0_dp
    lam = real(npts, dp) * (real(npts, dp) + alpha + beta + 1.0_dp)

    do i = 1, n2
        if (.not. caf_owns_index(i, me, nimg)) cycle

        r_i = n2 - i + 1
        C_ang = (2.0_dp * real(r_i, dp) + alpha - 0.5_dp) * pi * inv_denom
        tn = tan(0.5_dp * C_ang)
        delta_T = inv_d2 * (ca / tn - cb * tn)
        T_ang = C_ang + delta_T
        if (abs(delta_T) > 0.4_dp * C_ang .or. T_ang <= 0.05_dp * C_ang .or. &
            T_ang >= pi - 0.05_dp * (pi - C_ang)) then
            if (r_i <= 4 .and. alpha > 1.0_dp) then
                jnu = rec_bessel_j1(alpha) + real(r_i - 1, dp) * pi
                T_ang = min(pi - 1.0e-6_dp, max(1.0e-6_dp, jnu / nscale))
            else
                T_ang = min(pi - 1.0e-6_dp, max(1.0e-6_dp, C_ang))
            end if
        end if
        x_i = min(1.0_dp - 1.0e-15_dp, max(-1.0_dp + 1.0e-15_dp, cos(T_ang)))

        dx = 1.0_dp
        do l = 1, 10
            xv(1) = x_i
            call eval_jacobi_scalar_precomp(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)
            P_val = pv(1)
            PP_val = ppv(1)
            one_mx2 = (1.0_dp - x_i) * (1.0_dp + x_i)
            r_val = P_val / PP_val
            ode_c = (amb + ab2 * x_i) / one_mx2
            denom_h = 1.0_dp - 0.5_dp * r_val * ode_c
            if (denom_h > 0.25_dp .and. denom_h < 4.0_dp) then
                dx = -r_val / denom_h
            else
                dx = -r_val
            end if
            if (abs(dx) > 0.25_dp) dx = sign(0.25_dp, dx)
            x_new = x_i + dx
            if (x_new <= -1.0_dp + 1.0e-15_dp) x_new = 0.5_dp * (x_i - 1.0_dp)
            if (x_new >= 1.0_dp - 1.0e-15_dp) x_new = 0.5_dp * (x_i + 1.0_dp)
            dx = x_new - x_i
            x_i = x_new
            if (abs(dx) <= tol) exit
        end do
        if (abs(dx) > tol) converged = .false.
        if (abs(dx) / max(1.0e-15_dp, 1.0_dp - abs(x_i)) <= 1.0e-9_dp) then
            one_mx2 = (1.0_dp - x_i) * (1.0_dp + x_i)
            ode_c = (amb + ab2 * x_i) / one_mx2
            PP_val = PP_val + dx * (ode_c * PP_val - lam * P_val / one_mx2)
        else
            xv(1) = x_i
            call eval_jacobi_scalar_precomp(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)
            P_val = pv(1)
            PP_val = ppv(1)
        end if
        x_caf(i) = x_i
        PP_caf(i) = PP_val
    end do

    conv_caf = converged
    sync all

    if (me == 1) then
        do img = 1, nimg
            if (.not. conv_caf[img]) converged = .false.
        end do
        conv_caf = converged
        do i = 1, n2
            img = caf_root_owner(i, nimg)
            if (img == 1) then
                x(i) = x_caf(i)
                PP(i) = PP_caf(i)
            else
                x(i) = x_caf(i) [img]
                PP(i) = PP_caf(i) [img]
            end if
        end do
        x_caf = x
        PP_caf = PP
    end if
    sync all
    x = x_caf(:) [1]
    PP = PP_caf(:) [1]
    converged = conv_caf[1]

    sync all
    deallocate (x_caf, PP_caf, conv_caf, c_b, c_c, c_d)
end subroutine recurrence_caf

!> O(n) monotonicity, convergence & endpoint Sturm check; repairs any collided
!> or unconverged root (e.g. for extreme alpha/beta where asymptotic starters
!> land in the wrong basin) using exact orthogonal-polynomial Sturm bisection +
!> bracketed Halley polish.
subroutine verify_and_repair_rec_roots(npts, alpha, beta, x, ders, all_converged, eval, x_keep, d_keep)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(inout) :: x(npts), ders(npts)
    logical, intent(in) :: all_converged
    procedure(rec_node_eval) :: eval
    real(dp), allocatable, intent(out) :: x_keep(:)
    real(dp), allocatable, intent(out) :: d_keep(:)
    real(dp), allocatable :: c_b(:), c_c(:), c_d(:), work(:)
    integer, allocatable :: iwork(:), ks(:)
    real(dp) :: p_chk, pp_chk, xv(1), pv(1), ppv(1)
    real(dp) :: xt(rec_tile), pt(rec_tile), ppt(rec_tile)
    integer :: k, above, target_above, n_bad, alloc_stat
    integer :: b0, nb, kk
    logical :: ok, good

    ok = all_converged .and. (x(1) > -1.0_dp .and. x(npts) < 1.0_dp .and. abs(ders(1)) > tiny(1.0_dp))
    if (ok) then
        do k = 2, npts
            if (.not. (x(k) > x(k - 1) + 1.0e-14_dp) .or. abs(ders(k)) <= tiny(1.0_dp)) then
                ok = .false.
                exit
            end if
        end do
    end if
    ! For large alpha or beta, verify endpoints via O(n) Sturm count too so
    ! wrong-basin shifted roots cannot slip past monotonicity.
    if (ok .and. max(abs(alpha), abs(beta)) < 10.0_dp) return

    allocate (c_b(max(1, npts - 1)), c_c(max(1, npts - 1)), c_d(max(1, npts - 1)))
    call precompute_jacobi_coeffs(npts, alpha, beta, c_b, c_c, c_d)

    if (ok) then
        xv(1) = x(1)
        call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)
        p_chk = pv(1)
        pp_chk = ppv(1)
        if (abs(pp_chk) <= tiny(1.0_dp) .or. abs(p_chk) > 1.0e-12_dp * abs(pp_chk) .or. &
            rec_sturm_above(x(1), npts, alpha, beta, c_b, c_c, c_d, .false.) /= npts - 1) ok = .false.
    end if
    if (ok) then
        xv(1) = x(npts)
        call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)
        p_chk = pv(1)
        pp_chk = ppv(1)
        if (abs(pp_chk) <= tiny(1.0_dp) .or. abs(p_chk) > 1.0e-12_dp * abs(pp_chk) .or. &
            rec_sturm_above(x(npts), npts, alpha, beta, c_b, c_c, c_d, .false.) /= 0) ok = .false.
    end if
    if (ok) then
        deallocate (c_b, c_c, c_d)
        return
    end if

    ! Save the nodes before the finder writes them. A later non-finite
    ! sum restores this copy and runs the finder again.
    allocate (x_keep(npts), stat=alloc_stat)
    if (alloc_stat /= 0) error stop "rec workspace"
    x_keep = x
    allocate (d_keep(npts), stat=alloc_stat)
    if (alloc_stat /= 0) error stop "rec workspace"
    d_keep = ders

    allocate (ks(npts), stat=alloc_stat)
    if (alloc_stat /= 0) error stop "rec workspace"
    n_bad = 0
    b0 = 1
    do while (b0 <= npts)
        nb = min(rec_tile, npts - b0 + 1)
        do kk = 1, nb
            xt(kk) = x(b0 + kk - 1)
        end do
        call eval(xt(1:nb), npts, alpha, beta, c_b, c_c, c_d, pt(1:nb), ppt(1:nb))
        do kk = 1, nb
            k = b0 + kk - 1
            good = .false.
            if (x(k) > -1.0_dp .and. x(k) < 1.0_dp) then
                target_above = npts - k
                if (abs(ppt(kk)) > tiny(1.0_dp) .and. abs(pt(kk)) <= 1.0e-12_dp * abs(ppt(kk))) then
                    above = rec_sturm_above(x(k), npts, alpha, beta, c_b, c_c, c_d, .false.)
                    if (above == target_above) then
                        ders(k) = ppt(kk)
                        good = .true.
                    end if
                end if
            end if
            if (.not. good) then
                n_bad = n_bad + 1
                ks(n_bad) = k
            end if
        end do
        b0 = b0 + nb
    end do

    if (n_bad > 0) then
        allocate (work(7*n_bad), stat=alloc_stat)
        if (alloc_stat /= 0) error stop "rec workspace"
        allocate (iwork(2*n_bad), stat=alloc_stat)
        if (alloc_stat /= 0) error stop "rec workspace"
        call rec_find_kth_bracketed(npts, alpha, beta, c_b, c_c, c_d, ks(1:n_bad), x, ders, eval, &
                                    work, iwork)
        deallocate (work, iwork)
    end if
    deallocate (ks)
    deallocate (c_b, c_c, c_d)
end subroutine verify_and_repair_rec_roots


pure integer function rec_sturm_above(x, npts, alpha, beta, c_b, c_c, c_d, include_pn) result(changes)
    real(dp), intent(in) :: x, alpha, beta, c_b(*), c_c(*), c_d(*)
    integer, intent(in) :: npts
    logical, intent(in) :: include_pn
    real(dp) :: pm1, p, pa1, last_nz, scale_f
    integer :: k, k_end

    changes = 0
    pm1 = 1.0_dp
    last_nz = 1.0_dp
    if (npts <= 0) return
    if (.not. include_pn .and. npts == 1) return

    p = 0.5_dp * ((alpha - beta) + ((1.0_dp + alpha) + (1.0_dp + beta)) * x)
    if (p /= 0.0_dp) then
        if ((p > 0.0_dp) .neqv. (last_nz > 0.0_dp)) changes = changes + 1
        last_nz = p
    end if
    k_end = merge(npts - 1, npts - 2, include_pn)
    do k = 1, k_end
        pa1 = (c_b(k) + c_c(k) * x) * p - c_d(k) * pm1
        if (abs(pa1) > 1.0e150_dp .or. (abs(pa1) > 0.0_dp .and. abs(pa1) < 1.0e-150_dp)) then
            scale_f = 1.0_dp / abs(pa1)
            pa1 = pa1 * scale_f
            p = p * scale_f
        end if
        if (pa1 /= 0.0_dp) then
            if ((pa1 > 0.0_dp) .neqv. (last_nz > 0.0_dp)) changes = changes + 1
            last_nz = pa1
        end if
        pm1 = p
        p = pa1
    end do
end function rec_sturm_above

pure subroutine rec_find_kth_bracketed(npts, alpha, beta, c_b, c_c, c_d, ks, x, ders, eval, &
                                       work, iwork)
    integer, intent(in) :: npts
    integer, intent(in) :: ks(:)
    real(dp), intent(in) :: alpha, beta, c_b(*), c_c(*), c_d(*)
    real(dp), intent(inout) :: x(npts), ders(npts)
    procedure(rec_node_eval) :: eval
    real(dp), intent(inout), contiguous :: work(:)
    integer, intent(inout), contiguous :: iwork(:)
    real(dp) :: lo_i, hi_i, mid, p, pp, r_val, ode_c, denom_h, dx, x_try, amb, ab2, one_mx2
    integer :: nk, i, ia, n_act, n_next, it, above, target_above, c_lo_i, c_hi_i

    nk = size(ks)
    if (nk < 1) return

    associate (lo => work(1:nk), hi => work(nk + 1:2*nk), xk => work(2*nk + 1:3*nk), &
               p_lo => work(3*nk + 1:4*nk), xv => work(4*nk + 1:5*nk), &
               pv => work(5*nk + 1:6*nk), ppv => work(6*nk + 1:7*nk), &
               active => iwork(1:nk), nexta => iwork(nk + 1:2*nk))
    do i = 1, nk
        target_above = npts - ks(i)
        lo_i = -1.0_dp + 1.0e-13_dp
        hi_i = 1.0_dp - 1.0e-13_dp
        c_lo_i = npts
        c_hi_i = 0
        do it = 1, 60
            mid = 0.5_dp * (lo_i + hi_i)
            if (hi_i - lo_i <= 4.0_dp * epsilon(1.0_dp) * (1.0_dp + abs(mid))) exit
            if (c_lo_i == target_above + 1 .and. c_hi_i == target_above .and. &
                hi_i - lo_i <= 1.0e-3_dp * (1.0_dp + abs(mid))) exit
            above = rec_sturm_above(mid, npts, alpha, beta, c_b, c_c, c_d, .true.)
            if (above > target_above) then
                lo_i = mid
                c_lo_i = above
            else
                hi_i = mid
                c_hi_i = above
            end if
        end do
        lo(i) = lo_i
        hi(i) = hi_i
        xv(i) = lo_i
    end do

    call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)
    p_lo = pv
    amb = alpha - beta
    ab2 = alpha + beta + 2.0_dp
    do i = 1, nk
        xk(i) = 0.5_dp * (lo(i) + hi(i))
        active(i) = i
    end do
    n_act = nk

    do it = 1, 50
        if (n_act < 1) exit
        do ia = 1, n_act
            xv(ia) = xk(active(ia))
        end do
        call eval(xv(1:n_act), npts, alpha, beta, c_b, c_c, c_d, pv(1:n_act), ppv(1:n_act))
        n_next = 0
        do ia = 1, n_act
            i = active(ia)
            p = pv(ia)
            pp = ppv(ia)
            if (p == 0.0_dp) cycle
            if ((p > 0.0_dp) .eqv. (p_lo(i) > 0.0_dp)) then
                lo(i) = xk(i)
                p_lo(i) = p
            else
                hi(i) = xk(i)
            end if
            if (hi(i) - lo(i) <= 2.0_dp * epsilon(1.0_dp) * (1.0_dp + abs(xk(i)))) cycle
            if (abs(pp) > tiny(1.0_dp)) then
                one_mx2 = (1.0_dp - xk(i)) * (1.0_dp + xk(i))
                r_val = p / pp
                ode_c = (amb + ab2 * xk(i)) / one_mx2
                denom_h = 1.0_dp - 0.5_dp * r_val * ode_c
                if (denom_h > 0.25_dp .and. denom_h < 4.0_dp) then
                    dx = -r_val / denom_h
                else
                    dx = -r_val
                end if
                x_try = xk(i) + dx
                if (x_try > lo(i) .and. x_try < hi(i)) then
                    xk(i) = x_try
                else
                    xk(i) = 0.5_dp * (lo(i) + hi(i))
                    dx = hi(i) - lo(i)
                end if
            else
                xk(i) = 0.5_dp * (lo(i) + hi(i))
                dx = hi(i) - lo(i)
            end if
            if (abs(dx) <= 1.0e-15_dp * (1.0_dp + abs(xk(i))) .and. &
                hi(i) - lo(i) <= 1.0e-12_dp) cycle
            n_next = n_next + 1
            nexta(n_next) = i
        end do
        n_act = n_next
        do ia = 1, n_act
            active(ia) = nexta(ia)
        end do
    end do

    do i = 1, nk
        xv(i) = xk(i)
    end do
    call eval(xv, npts, alpha, beta, c_b, c_c, c_d, pv, ppv)
    do i = 1, nk
        x(ks(i)) = xk(i)
        ders(ks(i)) = ppv(i)
    end do
    end associate
end subroutine rec_find_kth_bracketed


pure real(dp) function rec_env_off(x, alpha, beta) result(off)
    real(dp), intent(in) :: x, alpha, beta
    real(dp) :: half, arg_a, arg_b

    half = 0.5_dp
    arg_a = abs(1.0_dp - x) * half
    arg_b = abs(1.0_dp + x) * half
    off = -(alpha + half) * half * log(arg_a) / ln2_dp
    off = off - (beta + half) * half * log(arg_b) / ln2_dp
end function rec_env_off

!> Floor of the envelope exponent at this degree.
pure integer function rec_env_from_off(log2_degree, off) result(sc)
    real(dp), intent(in) :: log2_degree, off
    real(dp) :: env

    env = off - 0.5_dp * log2_degree
    ! A positive envelope is the only value passed to int().
    if (env > 0.0_dp) then
        sc = int(env)
    else
        sc = 0
    end if
end function rec_env_from_off

!> Floor of the accumulated log2 of the endpoint binomial.
pure integer function rec_bin_scale(acc) result(sc)
    real(dp), intent(in) :: acc

    if (acc > 0.0_dp) then
        sc = int(acc)
    else
        sc = 0
    end if
end function rec_bin_scale

!> Extra powers of two so a coefficient product
!> stays under 2**(exp_top-2).
pure integer function rec_coeff_extra(cb, cc, cd) result(extra)
    real(dp), intent(in) :: cb, cc, cd
    integer :: e

    ! exponent(P) is at most 1 + scale_guard after the running scale.
    ! The sum of two products adds exponent(coeff) to that.
    ! extra is the excess over exp_top - 2.
    e = max(exponent(abs(cb) + abs(cc)), exponent(abs(cd)))
    extra = e + (1 + scale_guard) - (exp_top - 2)
    if (extra < 0) extra = 0
end function rec_coeff_extra

!> Extra powers of two so each derivative quotient
!> stays under 2**(exp_top-2).
pure integer function rec_deriv_extra(npts, x, alpha, beta) result(extra)
    integer, intent(in) :: npts
    real(dp), intent(in) :: x, alpha, beta
    real(dp) :: rn, amb, two_n_ab, coef_b, na_b, den, bound
    integer :: e

    rn = real(npts, dp)
    amb = abs(alpha - beta)
    two_n_ab = abs(2.0_dp * rn + alpha + beta)
    coef_b = rn * (amb + two_n_ab)
    na_b = abs(2.0_dp * (rn + alpha) * (rn + beta))
    den = abs((1.0_dp - x) * (1.0_dp + x)) * two_n_ab
    bound = (coef_b + na_b) / den
    ! A NaN abscissa fails bound > 0.
    ! The row n=1000, alpha=-0.9504, beta=500 reaches that arm.
    ! The repair replaces the node after that comparison.
    if (bound > 0.0_dp) then
        e = exponent(bound)
    else
        e = 0
    end if
    ! The numerator adds two terms, so the exponent gains one.
    ! extra is the excess of that exponent over exp_top - 2.
    extra = e + 1 - (exp_top - 2)
    if (extra < 0) extra = 0
end function rec_deriv_extra

!> Scaled P and Pp.
!> Each coefficient product stays under 2**(exp_top-2)
!> after division by 2**min(floor(log2(binom(k+gamma,k))),
!> floor(envelope)+scale_guard) and the coefficient headroom.
pure subroutine eval_jacobi_scaled_tile(x, npts, alpha, beta, c_b, c_c, c_d, P, Pp)
    real(dp), intent(in) :: x(:), alpha, beta
    integer, intent(in) :: npts
    real(dp), intent(in) :: c_b(*), c_c(*), c_d(*)
    real(dp), intent(out) :: P(:), Pp(:)
    real(dp) :: Pm1c(rec_tile), Pc(rec_tile), Pa(rec_tile), off(rec_tile)
    real(dp) :: acc, gamma, log2_degree
    real(dp) :: rn, ab, amb, two_n_ab, na_nb2, cb, cc, cd, c0, c1, xj, den, coef
    integer :: scv(rec_tile), env_now(rec_tile)
    integer :: nt, j0, nloc, jj, j, k, bin_sc, extra, extra_now, base, delta, dextra, dex

    nt = size(x)
    if (nt < 1) return
    ab = alpha + beta
    amb = alpha - beta
    c0 = 0.5_dp * amb
    c1 = 0.5_dp * ((1.0_dp + alpha) + (1.0_dp + beta))

    gamma = max(alpha, beta, 0.0_dp)
    rn = real(npts, dp)
    two_n_ab = 2.0_dp * rn + ab
    na_nb2 = 2.0_dp * (rn + alpha) * (rn + beta)
    do j0 = 1, nt, rec_tile
        nloc = min(rec_tile, nt - j0 + 1)
        acc = 0.0_dp
        extra_now = 0
        if (gamma > 0.0_dp) acc = log((1.0_dp + gamma) / 1.0_dp) / ln2_dp
        bin_sc = rec_bin_scale(acc)
        do jj = 1, nloc
            j = j0 + jj - 1
            off(jj) = rec_env_off(x(j), alpha, beta)
            env_now(jj) = rec_env_from_off(0.0_dp, off(jj))
            scv(jj) = min(bin_sc, env_now(jj) + scale_guard)
            Pm1c(jj) = scale(1.0_dp, -scv(jj))
            Pc(jj) = scale(c0 + c1 * x(j), -scv(jj))
        end do
        do k = 1, npts - 1
            if (gamma > 0.0_dp) then
                acc = acc + log((real(k + 1, dp) + gamma) / real(k + 1, dp)) / ln2_dp
            end if
            bin_sc = rec_bin_scale(acc)
            cb = c_b(k)
            cc = c_c(k)
            cd = c_d(k)
            extra = rec_coeff_extra(cb, cc, cd)
            log2_degree = log(real(k + 1, dp)) / ln2_dp
            ! The shared headroom is one power of two.
            ! scale() applies that power when the exponent changes.
            dex = extra - extra_now
            if (dex /= 0) then
                do jj = 1, nloc
                    Pm1c(jj) = scale(Pm1c(jj), -dex)
                    Pc(jj) = scale(Pc(jj), -dex)
                    scv(jj) = scv(jj) + dex
                end do
                extra_now = extra
            end if
            do jj = 1, nloc
                ! The degree loop passes a positive envelope to int().
                env_now(jj) = rec_env_from_off(log2_degree, off(jj))
                base = min(bin_sc, env_now(jj) + scale_guard)
                delta = base + extra - scv(jj)
                if (delta /= 0) then
                    Pm1c(jj) = scale(Pm1c(jj), -delta)
                    Pc(jj) = scale(Pc(jj), -delta)
                    scv(jj) = base + extra
                end if
            end do
            do jj = 1, nloc
                j = j0 + jj - 1
                Pa(jj) = (cb + cc * x(j)) * Pc(jj) - cd * Pm1c(jj)
            end do
            do jj = 1, nloc
                Pm1c(jj) = Pc(jj)
                Pc(jj) = Pa(jj)
            end do
        end do
        do jj = 1, nloc
            j = j0 + jj - 1
            xj = x(j)
            dextra = rec_deriv_extra(npts, xj, alpha, beta)
            if (dextra /= 0) then
                Pm1c(jj) = scale(Pm1c(jj), -dextra)
                Pc(jj) = scale(Pc(jj), -dextra)
            end if
            den = ((1.0_dp - xj) * (1.0_dp + xj)) * two_n_ab
            coef = rn * (amb - two_n_ab * xj)
            P(j) = Pc(jj)
            Pp(j) = (coef * Pc(jj)) / den + (na_nb2 * Pm1c(jj)) / den
        end do
    end do
end subroutine eval_jacobi_scaled_tile


!> mu0*q1^2, mu0 = 2^(alpha+beta+1)*Gamma(alpha+1)*Gamma(beta+1)/Gamma(alpha+beta+2).
!> For alpha+beta+2 >= 80 the log-gamma difference is replaced by a Stirling
!> series after any argument below 32 is lifted with the beta recurrence, so
!> 2^(alpha+beta+1) cannot overflow a finite moment. q1 <= 0 yields 0.
pure real(dp) function gjp_mu0_times_qsq(alpha, beta, q1) result(w)
    real(dp), intent(in) :: alpha, beta, q1

    if (q1 > 0.0_dp) then
        w = exp(gjp_log_mu0(alpha, beta) + 2.0_dp * log(q1))
    else
        w = 0.0_dp
    end if
end function gjp_mu0_times_qsq

pure real(dp) function gjp_loggamma_stirling_tail(z) result(s)
    real(dp), intent(in) :: z
    real(dp) :: inv, inv2, p

    inv = 1.0_dp / z
    inv2 = inv * inv
    p = inv
    s = (1.0_dp / 12.0_dp) * p
    p = p * inv2
    s = s - (1.0_dp / 360.0_dp) * p
    p = p * inv2
    s = s + (1.0_dp / 1260.0_dp) * p
    p = p * inv2
    s = s - (1.0_dp / 1680.0_dp) * p
    p = p * inv2
    s = s + (1.0_dp / 1188.0_dp) * p
    p = p * inv2
    s = s - (691.0_dp / 360360.0_dp) * p
    p = p * inv2
    s = s + (1.0_dp / 156.0_dp) * p
end function gjp_loggamma_stirling_tail

!> log(1 + x) for x > -1, including |x| << 1.
pure real(dp) function gjp_log1p(x) result(y)
    real(dp), intent(in) :: x
    real(dp) :: u

    if (abs(x) <= epsilon(1.0_dp)) then
        y = x
    else
        u = 1.0_dp + x
        y = log(u) * (x / (u - 1.0_dp))
    end if
end function gjp_log1p

pure real(dp) function gjp_log_mu0(alpha, beta) result(lm)
    real(dp), intent(in) :: alpha, beta
    real(dp) :: ap1, bp1, abi, extra, aval, bval, s
    integer :: guard

    ap1 = 1.0_dp + alpha
    bp1 = 1.0_dp + beta
    abi = ap1 + bp1
    if (abi < 80.0_dp) then
        lm = (abi - 1.0_dp) * log(2.0_dp) + log_gamma(ap1) &
             + log_gamma(bp1) - log_gamma(abi)
        return
    end if
    aval = ap1
    bval = bp1
    extra = 0.0_dp
    guard = 0
    do while ((aval < 32.0_dp .or. bval < 32.0_dp) .and. guard < 10000)
        if (aval < 32.0_dp .and. (aval <= bval .or. bval >= 32.0_dp)) then
            extra = extra + log(aval + bval) - log(aval) - log(2.0_dp)
            aval = aval + 1.0_dp
        else
            extra = extra + log(aval + bval) - log(bval) - log(2.0_dp)
            bval = bval + 1.0_dp
        end if
        guard = guard + 1
    end do
    ! log(2*a/(a+b)) = log1p((a-b)/(a+b)), stable when a is near b.
    s = aval + bval
    lm = (aval - 0.5_dp) * gjp_log1p((aval - bval) / s) &
         + (bval - 0.5_dp) * gjp_log1p((bval - aval) / s) &
         - 0.5_dp * log(s) + 0.5_dp * log(2.0_dp * pi) &
         + gjp_loggamma_stirling_tail(aval) + gjp_loggamma_stirling_tail(bval) &
         - gjp_loggamma_stirling_tail(aval + bval) + extra
end function gjp_log_mu0

end module gjp_rec
