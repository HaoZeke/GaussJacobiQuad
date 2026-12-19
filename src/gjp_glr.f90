! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Glaser-Liu-Rokhlin (GLR) O(n) root finding via Jacobi ODE Taylor marching
!> + Halley polish and Sturm sign-variation safeguarding.
!>
!> Structure (Glaser, Liu, Rokhlin, SIAM J. Sci. Comput. 2007):
!>   - Start from the center root (maximal convergence disk 1 - x^2 ~ 1).
!>   - March outward right and left in O(M) FLOPs per root (M = 30 Taylor terms)
!>     using the exact 3-term Jacobi ODE Taylor recurrence seeded by a short
!>     RK2 Prufer phase step, tracking log|P_n'(x_k)| cumulatively.
!>   - Self-check the Taylor tail and fall back to a single O(n) precomputed
!>     Halley polish + orthogonal-polynomial Sturm index verification near
!>     endpoints or for extreme (alpha, beta).
!>   - Short-circuit by symmetry when alpha == beta.
!>   - Weights come from gjp_jacobi_weights (double-double P'), not from the
!>     marched log|P'|. The binary64 recurrence cancels near the endpoints.
!>
!> Multi-image =glr_caf=: independent k-th root starters with orthogonal
!> polynomial Sturm-verified Halley polish across images, falling back to
!> bracketed Sturm bisection when large or asymmetric parameters shift the
!> starter outside the owned root basin.
!> DOI: 10.1137/06067016x (Glaser-Liu-Rokhlin 2007);
!> see docs/refs.bib key glaserFastAlgorithmCalculation2007
module gjp_glr
use gjp_types, only: dp
use gjp_constants, only: pi
use gjp_common, only: gjp_log_gamma_jacobi_ratio, gjp_jacobi_weights, &
                      gjp_jacobi_weights_subset, gjp_jacobi_dd_log_der_one
use gjp_rec, only: caf_root_owner, caf_owns_index, gjp_mu0_times_qsq
use rgsafemath, only: exp_certified_slice
implicit none

private
public :: gauss_jacobi_glr, gauss_jacobi_glr_caf

integer, parameter :: taylor_ord = 30
integer, parameter :: halley_max_it = 14
integer, parameter :: glr_dd_full_max_n = 256
! Nodes at each end refreshed in double-double once n exceeds glr_dd_full_max_n.
! Sixteen per side (32 total) covers the negative-beta cancellation layer at
! n = 257 and n = 600; the subset stays O(1).
integer, parameter :: glr_dd_edge_count = 16
real(dp), parameter :: x_eps = 1.0e-14_dp
real(dp), parameter :: ln2_dp = 0.693147180559945309417232121458176568_dp

integer :: glr_m_idx
real(dp), parameter :: inv_m12(0:taylor_ord - 2) = &
                       [(1.0_dp / real((glr_m_idx + 2) * (glr_m_idx + 1), dp), glr_m_idx=0, taylor_ord - 2)]
real(dp), parameter :: rm_tab(1:taylor_ord) = &
                       [(real(glr_m_idx, dp), glr_m_idx=1, taylor_ord)]
real(dp), parameter :: rmm1_tab(2:taylor_ord) = &
                       [(real(glr_m_idx * (glr_m_idx - 1), dp), glr_m_idx=2, taylor_ord)]

! Verified degree-10 Chebyshev expansion of j_{nu,1} / sqrt(nu + 1) on nu in (-1, 2]
! (t = (2*nu - 1)/3, max |err| = 3.17e-7 across (-1, 2]).
real(dp), parameter :: jnu_cheb(0:10) = [ &
                       2.5254976963399245_dp, &
                       0.47465511865934473_dp, &
                       -0.041172386033539343_dp, &
                       0.0074143028431146174_dp, &
                       -0.0016754603122697276_dp, &
                       0.00042241284733457451_dp, &
                       -0.00011341507729267786_dp, &
                       3.1695729370562198e-05_dp, &
                       -9.1032988822625782e-06_dp, &
                       2.6664068470960700e-06_dp, &
                       -7.9258199185694433e-07_dp]

contains

subroutine gauss_jacobi_glr(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    real(dp), allocatable :: c_b(:), c_c(:), c_d(:), log_der(:), w_arg(:)
    integer :: edge_idx(2 * glr_dd_edge_count)
    real(dp) :: log_C, xk
    integer :: k, m_edge

    if (npts <= 0) error stop "glr: npts must be positive"
    if (alpha <= -1.0_dp .or. beta <= -1.0_dp) error stop "glr: alpha,beta > -1"

    if (npts == 1) then
        x(1) = (beta - alpha) / ((1.0_dp + alpha) + (1.0_dp + beta))
        wts(1) = gjp_mu0_times_qsq(alpha, beta, 1.0_dp)
        return
    end if

    allocate (c_b(npts - 1), c_c(npts - 1), c_d(npts - 1))
    call precomp_glr_coeffs(npts, alpha, beta, c_b, c_c, c_d)

    if (npts > 24) then
        allocate (log_der(npts))
        call glr_taylor_march_nodes(npts, alpha, beta, c_b, c_c, c_d, x, log_der)
        if (npts <= glr_dd_full_max_n) then
            call gjp_jacobi_weights(npts, alpha, beta, x, wts)
        else
            ! Strictly O(n) large-n path: marched interior weights from a
            ! double-double center seed + double-double polish on the O(1)
            ! outermost endpoint nodes where binary64 recurrence cancels.
            log_C = (alpha + beta + 1.0_dp) * ln2_dp + gjp_log_gamma_jacobi_ratio(npts, alpha, beta)
            allocate (w_arg(npts))
            do k = 1, npts
                w_arg(k) = log_C - log((1.0_dp - x(k)) * (1.0_dp + x(k))) - 2.0_dp * log_der(k)
            end do
            call exp_certified_slice(w_arg, wts)
            deallocate (w_arg)
            m_edge = 0
            do k = 1, min(glr_dd_edge_count, npts)
                m_edge = m_edge + 1
                edge_idx(m_edge) = k
            end do
            do k = max(glr_dd_edge_count + 1, npts - glr_dd_edge_count + 1), npts
                m_edge = m_edge + 1
                edge_idx(m_edge) = k
            end do
            call gjp_jacobi_weights_subset(npts, alpha, beta, x, edge_idx, m_edge, wts)
        end if
        deallocate (log_der)
    else
        ! Small n: precomputed Halley + Sturm-verified index + double-double weights.
        if (alpha == beta) then
            do k = (npts + 1) / 2, npts
                if (mod(npts, 2) == 1 .and. k == (npts + 1) / 2) then
                    xk = 0.0_dp
                else
                    call find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k, xk)
                end if
                x(k) = xk
                if (k /= npts + 1 - k) x(npts + 1 - k) = -xk
            end do
        else
            do k = 1, npts
                call find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k, xk)
                x(k) = xk
            end do
        end if
        call gjp_jacobi_weights(npts, alpha, beta, x, wts)
    end if

    deallocate (c_b, c_c, c_d)
end subroutine gauss_jacobi_glr

!> CAF: partition root indices across images using precomputed recurrence +
!> Sturm-verified Halley polish, handling large/asymmetric (alpha, beta) safely.
subroutine gauss_jacobi_glr_caf(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    real(dp), allocatable :: x_c(:) [:], ld_c(:) [:]
    real(dp), allocatable :: c_b(:), c_c(:), c_d(:), w_arg(:)
    integer :: edge_idx(2 * glr_dd_edge_count)
    real(dp) :: xk, ldk, log_C
    integer :: me, nimg, k, img, m_edge

    if (npts <= 0) error stop "glr_caf: npts must be positive"
    if (alpha <= -1.0_dp .or. beta <= -1.0_dp) error stop "glr_caf: alpha,beta > -1"

    if (npts == 1) then
        x(1) = (beta - alpha) / ((1.0_dp + alpha) + (1.0_dp + beta))
        wts(1) = gjp_mu0_times_qsq(alpha, beta, 1.0_dp)
        return
    end if

    me = this_image()
    nimg = num_images()
    allocate (c_b(npts - 1), c_c(npts - 1), c_d(npts - 1))
    call precomp_glr_coeffs(npts, alpha, beta, c_b, c_c, c_d)

    allocate (x_c(npts) [*], ld_c(npts) [*])
    x_c = 0.0_dp
    ld_c = 0.0_dp

    do k = 1, npts
        if (.not. caf_owns_index(k, me, nimg)) cycle
        call find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k, xk, ldk)
        x_c(k) = xk
        ld_c(k) = ldk
    end do
    sync all

    if (me == 1) then
        do k = 1, npts
            img = caf_root_owner(k, nimg)
            if (img == 1) then
                x(k) = x_c(k)
                wts(k) = ld_c(k)
            else
                x(k) = x_c(k) [img]
                wts(k) = ld_c(k) [img]
            end if
        end do
        x_c = x
        ld_c = wts
    end if
    sync all
    x = x_c(:) [1]
    wts = ld_c(:) [1]
    sync all

    if (npts <= glr_dd_full_max_n) then
        call gjp_jacobi_weights(npts, alpha, beta, x, wts)
    else
        log_C = (alpha + beta + 1.0_dp) * ln2_dp + gjp_log_gamma_jacobi_ratio(npts, alpha, beta)
        allocate (w_arg(npts))
        do k = 1, npts
            w_arg(k) = log_C - log((1.0_dp - x(k)) * (1.0_dp + x(k))) - 2.0_dp * wts(k)
        end do
        call exp_certified_slice(w_arg, wts)
        deallocate (w_arg)
        m_edge = 0
        do k = 1, min(glr_dd_edge_count, npts)
            m_edge = m_edge + 1
            edge_idx(m_edge) = k
        end do
        do k = max(glr_dd_edge_count + 1, npts - glr_dd_edge_count + 1), npts
            m_edge = m_edge + 1
            edge_idx(m_edge) = k
        end do
        call gjp_jacobi_weights_subset(npts, alpha, beta, x, edge_idx, m_edge, wts)
    end if
    deallocate (x_c, ld_c, c_b, c_c, c_d)
end subroutine gauss_jacobi_glr_caf

!> Center-outward O(n) GLR Taylor marching along the Jacobi ODE.
subroutine glr_taylor_march_nodes(npts, alpha, beta, c_b, c_c, c_d, x, log_der)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta, c_b(*), c_c(*), c_d(*)
    real(dp), intent(out) :: x(npts), log_der(npts)
    integer :: k0, k, k_found, eshift
    real(dp) :: x0, ld0, d0, p_chk, x_next, ld_next
    logical :: ok

    k0 = (npts + 1) / 2
    if (alpha == beta .and. mod(npts, 2) == 1) then
        x0 = 0.0_dp
        call eval_jacobi_log_der(x0, npts, alpha, beta, c_b, c_c, c_d, ld0)
    else
        call kth_root_starter(npts, alpha, beta, k0, x0)
        call halley_polish(npts, alpha, beta, c_b, c_c, c_d, x0, ld0)
        call eval_jacobi_p_pp_scaled(x0, npts, alpha, beta, c_b, c_c, c_d, p_chk, d0, eshift)
        if (abs(d0) > tiny(1.0_dp) .and. abs(p_chk) <= 1.0e-12_dp * abs(d0)) then
            k_found = npts - jacobi_sturm_above(x0, npts, alpha, beta, c_b, c_c, c_d, .false.)
            ld0 = log(abs(d0)) + real(eshift, dp) * ln2_dp
        else
            k_found = 0
        end if
        if (k_found >= 1 .and. k_found <= npts) then
            k0 = k_found
        else
            call find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k0, x0, ld0)
        end if
    end if

    x(k0) = x0
    if (npts > glr_dd_full_max_n) then
        call gjp_jacobi_dd_log_der_one(x0, npts, alpha, beta, ld0)
    end if
    log_der(k0) = ld0

    ! March right: k = k0 + 1 .. npts
    do k = k0 + 1, npts
        call glr_taylor_step(npts, alpha, beta, x(k - 1), log_der(k - 1), 1, x_next, ld_next, ok)
        if (.not. ok) then
            call find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k, x_next, ld_next)
        end if
        x(k) = x_next
        log_der(k) = ld_next
    end do

    if (alpha == beta .and. k0 == (npts + 1) / 2) then
        ! Symmetric Jacobi: mirror right half directly onto left half.
        do k = 1, npts / 2
            x(k) = -x(npts + 1 - k)
            log_der(k) = log_der(npts + 1 - k)
        end do
    else
        ! March left: k = k0 - 1 .. 1
        do k = k0 - 1, 1, -1
            call glr_taylor_step(npts, alpha, beta, x(k + 1), log_der(k + 1), -1, x_next, ld_next, ok)
            if (.not. ok) then
                call find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k, x_next, ld_next)
            end if
            x(k) = x_next
            log_der(k) = ld_next
        end do
    end if

    ! O(n) global endpoint Sturm certification: if x(1) < ... < x(n) are n distinct
    ! roots of degree-n P_n with Sturm(x(1)) == n-1 and Sturm(x(n)) == 0, no root
    ! could possibly have been skipped or duplicated during Taylor marching.
    ok = (x(1) > -1.0_dp .and. x(npts) < 1.0_dp)
    if (ok) then
        do k = 2, npts
            if (.not. (x(k) > x(k - 1) + 1.0e-14_dp)) then
                ok = .false.
                exit
            end if
        end do
    end if
    if (ok) then
        if (jacobi_sturm_above(x(npts), npts, alpha, beta, c_b, c_c, c_d, .false.) /= 0 .or. &
            jacobi_sturm_above(x(1), npts, alpha, beta, c_b, c_c, c_d, .false.) /= npts - 1) then
            ok = .false.
        end if
    end if
    if (.not. ok) then
        do k = 1, npts
            call find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k, x_next, ld_next)
            x(k) = x_next
            log_der(k) = ld_next
        end do
    end if
end subroutine glr_taylor_march_nodes

!> Advance one zero along the Jacobi ODE via M-term Taylor expansion in O(M) FLOPs.
subroutine glr_taylor_step(npts, alpha, beta, x0, ld0, dir, x_next, ld_next, ok)
    integer, intent(in) :: npts, dir
    real(dp), intent(in) :: alpha, beta, x0, ld0
    real(dp), intent(out) :: x_next, ld_next
    logical, intent(out) :: ok

    real(dp) :: c(0:taylor_ord)
    real(dp) :: h, h_rk2, dist, inv_1mx2, ab, amb, lam, u_val, u_abs, up_val, upp_val
    real(dp) :: r_val, dh, tail, x_cand, scale_up, ah, ah2, ah4, ah8, ah16, ah29, ah30
    real(dp) :: rm, rm1, c_m1_lin, c_m_quad
    integer :: m, it

    ok = .false.
    x_next = x0
    ld_next = ld0

    ! Initial step estimate via 4-step RK2 Prufer phase advance through Delta_theta = dir*pi.
    h_rk2 = rk2_phase_step(npts, alpha, beta, x0, dir)
    h = h_rk2
    dist = min(1.0_dp - x0, 1.0_dp + x0)
    if (abs(h) > 0.55_dp * dist .or. h * real(dir, dp) <= 0.0_dp) return

    ab = alpha + beta
    amb = alpha - beta
    lam = real(npts, dp) * (real(npts, dp) + ab + 1.0_dp)
    inv_1mx2 = 1.0_dp / ((1.0_dp - x0) * (1.0_dp + x0))

    ! Normalized solution u(x) = P_n(x) / P_n'(x0) -> u(x0) = 0, u'(x0) = 1.
    c(0) = 0.0_dp
    c(1) = 1.0_dp
    c_m1_lin = (ab + 2.0_dp) * x0 + amb
    do m = 0, taylor_ord - 2
        rm = real(m, dp)
        rm1 = rm + 1.0_dp
        c_m_quad = rm * (rm + ab + 1.0_dp) - lam
        c(m + 2) = (inv_1mx2 * inv_m12(m)) * (rm1 * c_m1_lin * c(m + 1) + c_m_quad * c(m))
        c_m1_lin = c_m1_lin + 2.0_dp * x0
    end do

    ! Polish h with Halley/Newton on the Horner evaluation of u(h), u'(h), u''(h).
    do it = 1, 8
        u_val = c(taylor_ord)
        up_val = rm_tab(taylor_ord) * c(taylor_ord)
        upp_val = rmm1_tab(taylor_ord) * c(taylor_ord)
        do m = taylor_ord - 1, 2, -1
            u_val = u_val * h + c(m)
            up_val = up_val * h + rm_tab(m) * c(m)
            upp_val = upp_val * h + rmm1_tab(m) * c(m)
        end do
        u_val = (u_val * h + c(1)) * h
        up_val = up_val * h + c(1)

        if (abs(up_val) < 1.0e-30_dp) return
        r_val = u_val / up_val
        if (abs(1.0_dp - 0.5_dp * r_val * (upp_val / up_val)) > 0.25_dp) then
            dh = -r_val / (1.0_dp - 0.5_dp * r_val * (upp_val / up_val))
        else
            dh = -r_val
        end if
        h = h + dh
        if (abs(h) > 0.65_dp * dist .or. abs(h) > 1.8_dp * abs(h_rk2) .or. &
            h * real(dir, dp) <= 0.0_dp) return
        if (abs(dh) <= 1.0e-15_dp * max(abs(x0 + h), 1.0e-12_dp)) exit
    end do

    ! Re-evaluate final u, u' and Horner condition number u_abs; verify tail & zero-crossing.
    ah = abs(h)
    u_val = c(taylor_ord)
    u_abs = abs(c(taylor_ord))
    up_val = rm_tab(taylor_ord) * c(taylor_ord)
    do m = taylor_ord - 1, 1, -1
        u_val = u_val * h + c(m)
        u_abs = u_abs * ah + abs(c(m))
        up_val = up_val * h + rm_tab(m) * c(m)
    end do
    u_val = u_val * h
    u_abs = u_abs * ah

    ! Adjacent simple roots of P_n MUST have opposite sign of P_n' (so u'(h) < 0).
    if (up_val >= -1.0e-30_dp) return
    scale_up = abs(up_val)
    ah2 = ah * ah
    ah4 = ah2 * ah2
    ah8 = ah4 * ah4
    ah16 = ah8 * ah8
    ah29 = ah16 * ah8 * ah4 * ah
    ah30 = ah29 * ah
    tail = abs(c(taylor_ord)) * ah30 + abs(c(taylor_ord - 1)) * ah29
    x_cand = x0 + h
    if (x_cand <= -1.0_dp + 10.0_dp * x_eps .or. x_cand >= 1.0_dp - 10.0_dp * x_eps) return
    ! Reject zero-crossing cancellation (at most 1 root per rule) or ill-conditioned Horner sum.
    if (abs(x_cand) < 0.5_dp * ah) return
    if (u_abs > 100.0_dp * scale_up * max(abs(x_cand), 1.0e-6_dp)) return
    if (tail > 1.0e-15_dp * scale_up) return
    if (abs(u_val) > 1.0e-14_dp * scale_up) return

    x_next = x_cand
    ld_next = ld0 + log(abs(up_val))
    ok = .true.
end subroutine glr_taylor_step

!> Fast 4-step RK2 Prufer phase step through Delta_theta = dir * pi.
pure real(dp) function rk2_phase_step(npts, alpha, beta, x0, dir) result(h_tot)
    integer, intent(in) :: npts, dir
    real(dp), intent(in) :: alpha, beta, x0
    real(dp) :: xx, dth, k1, k2, r1, r2
    integer :: s

    dth = real(dir, dp) * (pi * 0.25_dp)
    xx = x0
    do s = 1, 4
        r1 = rho_jacobi(npts, alpha, beta, xx)
        k1 = 1.0_dp / r1
        r2 = rho_jacobi(npts, alpha, beta, clamp_x(xx + 0.5_dp * dth * k1))
        k2 = 1.0_dp / r2
        xx = clamp_x(xx + dth * k2)
    end do
    h_tot = xx - x0
end function rk2_phase_step

!> Smooth first positive zero of J_nu for all nu > -1:
!>   - (-1, 2]: degree-10 Chebyshev fit of j_{nu,1} / sqrt(nu + 1) (max err 3.17e-7)
!>   - nu > 2:  4-term DLMF 10.21.40 Airy expansion
pure real(dp) function bessel_j_first_zero(nu) result(j)
    real(dp), intent(in) :: nu
    real(dp) :: t, b0, b1, b2, cbrt, inv, inv3, inv5
    integer :: m

    if (nu <= -1.0_dp) then
        j = 0.0_dp
        return
    end if
    if (nu <= 2.0_dp) then
        t = (2.0_dp * nu - 1.0_dp) / 3.0_dp
        b1 = 0.0_dp
        b2 = 0.0_dp
        do m = 10, 1, -1
            b0 = 2.0_dp * t * b1 - b2 + jnu_cheb(m)
            b2 = b1
            b1 = b0
        end do
        j = (t * b1 - b2 + jnu_cheb(0)) * sqrt(nu + 1.0_dp)
        return
    end if
    cbrt = nu**(1.0_dp / 3.0_dp)
    inv = 1.0_dp / cbrt
    inv3 = inv * inv * inv
    inv5 = inv3 * inv * inv
    j = nu + 1.8557570814892385_dp * cbrt &
        + 1.0331503036492368_dp * inv &
        - 0.0039740570689507454_dp * inv3 &
        - 0.090762742004126111_dp * inv5
end function bessel_j_first_zero

!> Independent starter for the k-th root (k = 1 leftmost .. k = n rightmost).
pure subroutine kth_root_starter(npts, alpha, beta, k, x0)
    integer, intent(in) :: npts, k
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x0
    real(dp) :: nn, ab, Nscale, theta, jnu, frac

    nn = real(npts, dp)
    ab = alpha + beta
    Nscale = nn + 0.5_dp * (ab + 1.0_dp)
    frac = real(k, dp) / max(1.0_dp, nn)

    if (frac < 0.15_dp .or. (k == 1 .and. max(abs(alpha), abs(beta)) > 1.0_dp)) then
        jnu = bessel_j_first_zero(beta)
        if (k > 1) jnu = jnu + real(k - 1, dp) * pi
        x0 = -1.0_dp + (jnu * jnu) / (2.0_dp * Nscale * Nscale)
    else if (frac > 0.85_dp) then
        jnu = bessel_j_first_zero(alpha)
        if (k < npts) jnu = jnu + real(npts - k, dp) * pi
        x0 = 1.0_dp - (jnu * jnu) / (2.0_dp * Nscale * Nscale)
    else
        theta = pi * (nn - real(k, dp) + 0.75_dp + 0.5_dp * beta) / Nscale
        x0 = cos(theta)
    end if

    x0 = clamp_x(x0)
end subroutine kth_root_starter

!> Find exact k-th root (1-based ascending) verified by Sturm sign-variation
!> count of the Jacobi polynomial sequence P_0..P_{n-1}, returning log|P_n'(x_k)|
!> safely without intermediate binary64 overflow even for large (n, alpha, beta).
subroutine find_kth_verified(npts, alpha, beta, c_b, c_c, c_d, k, xk, ldk)
    integer, intent(in) :: npts, k
    real(dp), intent(in) :: alpha, beta, c_b(*), c_c(*), c_d(*)
    real(dp), intent(out) :: xk
    real(dp), intent(out), optional :: ldk
    real(dp) :: lo, hi, mid, p_chk, dk, ld_local
    integer :: above, target_above, c_lo, c_hi, it, eshift

    target_above = npts - k
    call kth_root_starter(npts, alpha, beta, k, xk)
    call halley_polish(npts, alpha, beta, c_b, c_c, c_d, xk, ld_local)

    ! Accept fast path only if xk truly converged to a root of P_n AND has exact Sturm index.
    call eval_jacobi_p_pp_scaled(xk, npts, alpha, beta, c_b, c_c, c_d, p_chk, dk, eshift)
    if (abs(dk) > tiny(1.0_dp) .and. abs(p_chk) <= 1.0e-12_dp * abs(dk)) then
        above = jacobi_sturm_above(xk, npts, alpha, beta, c_b, c_c, c_d, .false.)
        if (above == target_above) then
            ld_local = log(abs(dk)) + real(eshift, dp) * ln2_dp
            if (present(ldk)) ldk = ld_local
            return
        end if
    end if

    ! Isolate k-th root strictly by bisection on Sturm count of P_0..P_n.
    lo = -1.0_dp + 10.0_dp * x_eps
    hi = 1.0_dp - 10.0_dp * x_eps
    c_lo = npts
    c_hi = 0
    do it = 1, 60
        mid = 0.5_dp * (lo + hi)
        if (hi - lo <= 4.0_dp * epsilon(1.0_dp) * (1.0_dp + abs(mid))) exit
        if (c_lo == target_above + 1 .and. c_hi == target_above .and. &
            hi - lo <= 1.0e-3_dp * (1.0_dp + abs(mid))) exit
        above = jacobi_sturm_above(mid, npts, alpha, beta, c_b, c_c, c_d, .true.)
        if (above > target_above) then
            lo = mid
            c_lo = above
        else
            hi = mid
            c_hi = above
        end if
    end do
    xk = 0.5_dp * (lo + hi)
    call halley_polish_bracketed(npts, alpha, beta, c_b, c_c, c_d, lo, hi, xk, ld_local)
    call eval_jacobi_log_der(xk, npts, alpha, beta, c_b, c_c, c_d, ld_local)
    if (present(ldk)) ldk = ld_local
end subroutine find_kth_verified

!> Number of roots strictly > x from sign variations of P_0(x)..P_m(x),
!> where m = npts if include_pn is true (for bisection at non-roots) or
!> m = npts - 1 if include_pn is false (for verifying exact roots of P_n).
pure integer function jacobi_sturm_above(x, npts, alpha, beta, c_b, c_c, c_d, include_pn) result(changes)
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
        ! Rescale if magnitude grows/shrinks toward binary64 limits (preserves signs!)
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
end function jacobi_sturm_above

pure real(dp) function rho_jacobi(n, alpha, beta, x) result(rho)
    integer, intent(in) :: n
    real(dp), intent(in) :: alpha, beta, x
    real(dp) :: lam, den, xm, xp, r2, bulk

    lam = real(n, dp) * (real(n, dp) + alpha + beta + 1.0_dp)
    den = max(1.0e-30_dp, 1.0_dp - x * x)
    xm = max(1.0e-14_dp, 1.0_dp - x)
    xp = max(1.0e-14_dp, 1.0_dp + x)
    bulk = lam / den
    r2 = bulk + (1.0_dp - alpha * alpha) / (4.0_dp * xm * xm) + &
         (1.0_dp - beta * beta) / (4.0_dp * xp * xp)
    if (r2 < 0.05_dp * bulk) r2 = 0.05_dp * bulk
    rho = sqrt(r2)
end function rho_jacobi

pure real(dp) function clamp_x(x) result(y)
    real(dp), intent(in) :: x
    y = x
    if (y <= -1.0_dp + 10.0_dp * x_eps) y = -1.0_dp + 10.0_dp * x_eps
    if (y >= 1.0_dp - 10.0_dp * x_eps) y = 1.0_dp - 10.0_dp * x_eps
end function clamp_x

pure subroutine precomp_glr_coeffs(npts, alpha, beta, c_b, c_c, c_d)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: c_b(*), c_c(*), c_d(*)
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
end subroutine precomp_glr_coeffs

!> Evaluate scaled (P_n(x), P_n'(x)) with exact power-of-2 exponent shift
!> so P_n_true = p * 2**eshift and P_n'_true = pp * 2**eshift without binary64
!> overflow or underflow at extreme (n, alpha, beta).
pure subroutine eval_jacobi_p_pp_scaled(x, npts, alpha, beta, c_b, c_c, c_d, p, pp, eshift)
    real(dp), intent(in) :: x, alpha, beta, c_b(*), c_c(*), c_d(*)
    integer, intent(in) :: npts
    real(dp), intent(out) :: p, pp
    integer, intent(out) :: eshift
    real(dp) :: pm1, pa1, rn, ab, amb, two_n_ab, na_nb2
    integer :: k

    eshift = 0
    ab = alpha + beta
    amb = alpha - beta
    pm1 = 1.0_dp
    p = 0.5_dp * (amb + ((1.0_dp + alpha) + (1.0_dp + beta)) * x)
    if (npts == 1) then
        pp = 0.5_dp * ((1.0_dp + alpha) + (1.0_dp + beta))
        return
    end if
    do k = 1, npts - 1
        pa1 = (c_b(k) + c_c(k) * x) * p - c_d(k) * pm1
        if (abs(pa1) > 1.0e150_dp) then
            pa1 = scale(pa1, -500)
            p = scale(p, -500)
            eshift = eshift + 500
        else if (abs(pa1) > 0.0_dp .and. abs(pa1) < 1.0e-150_dp) then
            pa1 = scale(pa1, 500)
            p = scale(p, 500)
            eshift = eshift - 500
        end if
        pm1 = p
        p = pa1
    end do
    rn = real(npts, dp)
    two_n_ab = 2.0_dp * rn + ab
    na_nb2 = 2.0_dp * (rn + alpha) * (rn + beta)
    pp = (rn * (amb - two_n_ab * x) * p + na_nb2 * pm1) / (((1.0_dp - x) * (1.0_dp + x)) * two_n_ab)
end subroutine eval_jacobi_p_pp_scaled

pure subroutine eval_jacobi_log_der(x, npts, alpha, beta, c_b, c_c, c_d, ldk)
    real(dp), intent(in) :: x, alpha, beta, c_b(*), c_c(*), c_d(*)
    integer, intent(in) :: npts
    real(dp), intent(out) :: ldk
    real(dp) :: p, pp
    integer :: eshift
    call eval_jacobi_p_pp_scaled(x, npts, alpha, beta, c_b, c_c, c_d, p, pp, eshift)
    ldk = log(abs(pp)) + real(eshift, dp) * ln2_dp
end subroutine eval_jacobi_log_der

pure subroutine halley_polish(npts, alpha, beta, c_b, c_c, c_d, xk, ldk)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta, c_b(*), c_c(*), c_d(*)
    real(dp), intent(inout) :: xk
    real(dp), intent(out) :: ldk
    real(dp) :: p, pp, r_val, ode_c, denom_h, dx, x_old, amb, ab2
    integer :: it, eshift

    amb = alpha - beta
    ab2 = alpha + beta + 2.0_dp
    do it = 1, halley_max_it
        call eval_jacobi_p_pp_scaled(xk, npts, alpha, beta, c_b, c_c, c_d, p, pp, eshift)
        if (abs(pp) < tiny(1.0_dp)) exit
        r_val = p / pp
        ode_c = (amb + ab2 * xk) / ((1.0_dp - xk) * (1.0_dp + xk))
        denom_h = 1.0_dp - 0.5_dp * r_val * ode_c
        if (denom_h > 0.25_dp .and. denom_h < 4.0_dp) then
            dx = -r_val / denom_h
        else
            dx = -r_val
        end if
        if (abs(dx) > 0.25_dp) dx = sign(0.25_dp, dx)
        x_old = xk
        xk = clamp_x(xk + dx)
        if (abs(dx) <= 1.0e-15_dp * max(abs(xk), 1.0e-12_dp)) exit
        if (abs(xk - x_old) <= 1.0e-16_dp * max(abs(xk), 1.0e-12_dp)) exit
    end do
    call eval_jacobi_p_pp_scaled(xk, npts, alpha, beta, c_b, c_c, c_d, p, pp, eshift)
    ldk = log(abs(pp)) + real(eshift, dp) * ln2_dp
end subroutine halley_polish

pure subroutine halley_polish_bracketed(npts, alpha, beta, c_b, c_c, c_d, lo0, hi0, xk, ldk)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta, c_b(*), c_c(*), c_d(*), lo0, hi0
    real(dp), intent(inout) :: xk
    real(dp), intent(out) :: ldk
    real(dp) :: lo, hi, p, pp, p_lo, r_val, ode_c, denom_h, dx, x_try, amb, ab2
    integer :: it, eshift

    lo = lo0
    hi = hi0
    dx = hi - lo
    amb = alpha - beta
    ab2 = alpha + beta + 2.0_dp
    call eval_jacobi_p_pp_scaled(lo, npts, alpha, beta, c_b, c_c, c_d, p_lo, pp, eshift)
    xk = 0.5_dp * (lo + hi)

    do it = 1, 50
        call eval_jacobi_p_pp_scaled(xk, npts, alpha, beta, c_b, c_c, c_d, p, pp, eshift)
        if (p == 0.0_dp) exit
        if ((p > 0.0_dp) .eqv. (p_lo > 0.0_dp)) then
            lo = xk
            p_lo = p
        else
            hi = xk
        end if
        if (hi - lo <= 2.0_dp * epsilon(1.0_dp) * (1.0_dp + abs(xk))) exit
        if (abs(pp) > tiny(1.0_dp)) then
            r_val = p / pp
            ode_c = (amb + ab2 * xk) / ((1.0_dp - xk) * (1.0_dp + xk))
            denom_h = 1.0_dp - 0.5_dp * r_val * ode_c
            if (denom_h > 0.25_dp .and. denom_h < 4.0_dp) then
                dx = -r_val / denom_h
            else
                dx = -r_val
            end if
            x_try = xk + dx
            if (x_try > lo .and. x_try < hi) then
                xk = x_try
            else
                xk = 0.5_dp * (lo + hi)
                dx = hi - lo
            end if
        else
            xk = 0.5_dp * (lo + hi)
            dx = hi - lo
        end if
        if (abs(dx) <= 1.0e-15_dp * (1.0_dp + abs(xk)) .and. hi - lo <= 1.0e-12_dp) exit
    end do
    call eval_jacobi_p_pp_scaled(xk, npts, alpha, beta, c_b, c_c, c_d, p, pp, eshift)
    ldk = log(abs(pp)) + real(eshift, dp) * ln2_dp
end subroutine halley_polish_bracketed

end module gjp_glr
