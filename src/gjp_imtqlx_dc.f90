! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> O(n^2)-time, O(n)-memory Cuppen-Gu-Eisenstat divide-and-conquer tridiagonal
!> eigensolver tracking only row 1 and row n of Q (sufficient for Golub-Welsch
!> quadrature nodes and weights without ever materializing an n x n matrix or
!> calling dense O(n^3) LAPACKE_dsyev).
!>
!> References:
!>   - Cuppen (1981), Numer. Math. 36, 177-195
!>   - Gu & Eisenstat (1994), SIAM J. Matrix Anal. Appl. 15(4), 1266-1276
!>   - Li (1994), LAPACK Working Note 73 (dlaed4 shifted secular solver)
module gjp_imtqlx_dc
use gjp_types, only: dp
use gjp_imtqlx, only: imtqlx_two_rows
use gjp_rec, only: caf_root_owner, caf_owns_index
use rgsafemath, only: blue_norm2, dot2, safe_givens
implicit none

private
public :: imtqlx_dc, imtqlx_dc_caf

integer, parameter :: leaf_size = 32

contains

!> Serial O(n^2) Cuppen-Gu-Eisenstat DC; leaves use imtqlx_two_rows.
subroutine imtqlx_dc(n, diag, off_diag, evals, q1)
    integer, intent(in) :: n
    real(dp), intent(in) :: diag(n), off_diag(n)
    real(dp), intent(out) :: evals(n)
    real(dp), intent(out) :: q1(n)
    real(dp) :: dwork(n), owork(n), q_bot(n)

    dwork = diag
    owork = off_diag
    owork(n) = 0.0_dp
    call cuppen_two_rows(n, dwork, owork, q1, q_bot, .false.)
    evals = dwork
end subroutine imtqlx_dc

!> CAF: same O(n^2) Cuppen-Gu-Eisenstat recursion; secular roots and vector
!> projections partitioned round-robin across images at levels with m >= 32.
subroutine imtqlx_dc_caf(n, diag, off_diag, evals, q1)
    integer, intent(in) :: n
    real(dp), intent(in) :: diag(n), off_diag(n)
    real(dp), intent(out) :: evals(n)
    real(dp), intent(out) :: q1(n)
    real(dp) :: dwork(n), owork(n), q_bot(n)

    dwork = diag
    owork = off_diag
    owork(n) = 0.0_dp
    call cuppen_two_rows(n, dwork, owork, q1, q_bot, .true.)
    evals = dwork
end subroutine imtqlx_dc_caf

recursive subroutine cuppen_two_rows(n, diag, off_diag, q_top, q_bot, use_caf)
    integer, intent(in) :: n
    real(dp), intent(inout) :: diag(n), off_diag(n)
    real(dp), intent(out) :: q_top(n), q_bot(n)
    logical, intent(in) :: use_caf

    integer :: k, n2, i, j, m, ndef, p1, p2, idx, idx_ins
    real(dp) :: rho, rho_eff, sgn, z_norm, rho_n, dmax, scale_val, tol
    real(dp) :: cg, sg, rg, t1, t2, b1, b2, d_tau, d_val
    real(dp), allocatable :: d1(:), o1(:), top1(:), bot1(:)
    real(dp), allocatable :: d2(:), o2(:), top2(:), bot2(:)
    real(dp), allocatable :: d(:), z(:), r_top(:), r_bot(:)
    real(dp), allocatable :: da(:), za(:), top_a(:), bot_a(:)
    real(dp), allocatable :: d_def(:), top_def(:), bot_def(:)
    real(dp), allocatable :: lam(:), eta(:), z_hat(:), top_act(:), bot_act(:)
    integer, allocatable :: pole_idx(:)

    if (n <= leaf_size) then
        call imtqlx_two_rows(n, diag, off_diag, q_top, q_bot)
        return
    end if

    k = n / 2
    n2 = n - k
    rho = off_diag(k)
    rho_eff = abs(rho)
    sgn = merge(-1.0_dp, 1.0_dp, rho < 0.0_dp)

    allocate (d1(k), o1(k), top1(k), bot1(k))
    allocate (d2(n2), o2(n2), top2(n2), bot2(n2))

    ! T = blkdiag(T1_mod, T2_mod) + rho_eff * u * u^T with u = e_k + sgn * e_{k+1}.
    ! Guaranteeing rho_eff >= 0 keeps every secular root strictly above its pole.
    d1 = diag(1:k)
    o1 = 0.0_dp
    if (k > 1) o1(1:k - 1) = off_diag(1:k - 1)
    d1(k) = d1(k) - rho_eff

    d2 = diag(k + 1:n)
    o2 = 0.0_dp
    if (n2 > 1) o2(1:n2 - 1) = off_diag(k + 1:n - 1)
    d2(1) = d2(1) - rho_eff

    call cuppen_two_rows(k, d1, o1, top1, bot1, use_caf)
    call cuppen_two_rows(n2, d2, o2, top2, bot2, use_caf)

    ! O(n) linear merge of the two sorted subproblem spectra.
    allocate (d(n), z(n), r_top(n), r_bot(n))
    p1 = 1
    p2 = 1
    do idx = 1, n
        if (p1 <= k .and. (p2 > n2 .or. d1(p1) <= d2(p2))) then
            d(idx) = d1(p1)
            z(idx) = bot1(p1)
            r_top(idx) = top1(p1)
            r_bot(idx) = 0.0_dp
            p1 = p1 + 1
        else
            d(idx) = d2(p2)
            z(idx) = sgn * top2(p2)
            r_top(idx) = 0.0_dp
            r_bot(idx) = bot2(p2)
            p2 = p2 + 1
        end if
    end do
    deallocate (d1, o1, top1, bot1, d2, o2, top2, bot2)

    z_norm = blue_norm2(z)
    if (rho_eff == 0.0_dp .or. z_norm == 0.0_dp) then
        diag = d
        q_top = r_top
        q_bot = r_bot
        off_diag = 0.0_dp
        deallocate (d, z, r_top, r_bot)
        return
    end if

    rho_n = rho_eff * (z_norm * z_norm)
    z = z / z_norm
    dmax = maxval(abs(d))
    scale_val = max(dmax, rho_n)
    tol = 8.0_dp * epsilon(1.0_dp) * max(scale_val, tiny(1.0_dp))

    ! Single-pass Cuppen / LAPACK dlaed2 deflation (handles arbitrary multiplicities,
    ! including symmetric alpha == beta matrices where d1 and d2 coincide).
    allocate (da(n), za(n), top_a(n), bot_a(n))
    allocate (d_def(n), top_def(n), bot_def(n))
    m = 0
    ndef = 0
    do i = 1, n
        if (rho_n * abs(z(i)) <= tol) then
            ndef = ndef + 1
            d_val = d(i)
            idx_ins = ndef
            do while (idx_ins > 1)
                if (d_def(idx_ins - 1) <= d_val) exit
                d_def(idx_ins) = d_def(idx_ins - 1)
                top_def(idx_ins) = top_def(idx_ins - 1)
                bot_def(idx_ins) = bot_def(idx_ins - 1)
                idx_ins = idx_ins - 1
            end do
            d_def(idx_ins) = d_val
            top_def(idx_ins) = r_top(i)
            bot_def(idx_ins) = r_bot(i)
        else if (m > 0) then
            call safe_givens(za(m), z(i), cg, sg, rg)
            if (abs((d(i) - da(m)) * cg * sg) <= tol) then
                ! Deflate rotated second vector (zero z component); keep exact
                ! 2x2 Rayleigh diagonals (c^2*d1 + s^2*d2 and s^2*d1 + c^2*d2).
                d_tau = (sg * sg) * (d(i) - da(m))
                d_val = d(i) - d_tau
                da(m) = da(m) + d_tau
                t1 = cg * top_a(m) + sg * r_top(i)
                t2 = -sg * top_a(m) + cg * r_top(i)
                b1 = cg * bot_a(m) + sg * r_bot(i)
                b2 = -sg * bot_a(m) + cg * r_bot(i)
                za(m) = rg
                top_a(m) = t1
                bot_a(m) = b1
                ndef = ndef + 1
                idx_ins = ndef
                do while (idx_ins > 1)
                    if (d_def(idx_ins - 1) <= d_val) exit
                    d_def(idx_ins) = d_def(idx_ins - 1)
                    top_def(idx_ins) = top_def(idx_ins - 1)
                    bot_def(idx_ins) = bot_def(idx_ins - 1)
                    idx_ins = idx_ins - 1
                end do
                d_def(idx_ins) = d_val
                top_def(idx_ins) = t2
                bot_def(idx_ins) = b2
            else
                m = m + 1
                da(m) = d(i)
                za(m) = z(i)
                top_a(m) = r_top(i)
                bot_a(m) = r_bot(i)
            end if
        else
            m = 1
            da(1) = d(i)
            za(1) = z(i)
            top_a(1) = r_top(i)
            bot_a(1) = r_bot(i)
        end if
    end do

    if (m == 0) then
        diag = d_def(1:n)
        q_top = top_def(1:n)
        q_bot = bot_def(1:n)
        off_diag = 0.0_dp
        deallocate (d, z, r_top, r_bot, da, za, top_a, bot_a, d_def, top_def, bot_def)
        return
    end if

    allocate (lam(m), eta(m), pole_idx(m), z_hat(m), top_act(m), bot_act(m))

    if (m == 1) then
        lam(1) = da(1) + rho_n * za(1) * za(1)
        top_act(1) = top_a(1)
        bot_act(1) = bot_a(1)
    else
        if (use_caf .and. num_images() > 1 .and. m >= 32) then
            call solve_secular_caf(m, da(1:m), za(1:m), rho_n, top_a(1:m), bot_a(1:m), &
                                   lam, top_act, bot_act)
        else
            do j = 1, m
                call secular_root_shifted(m, j, da(1:m), za(1:m), rho_n, &
                                          lam(j), pole_idx(j), eta(j))
            end do
            call gu_eisenstat_zhat(m, da(1:m), za(1:m), rho_n, pole_idx, eta, z_hat)
            call project_two_rows(m, da(1:m), z_hat, pole_idx, eta, top_a(1:m), bot_a(1:m), &
                                  top_act, bot_act)
        end if
    end if

    ! O(n) merge of sorted deflated eigenvalues and sorted active secular eigenvalues.
    p1 = 1
    p2 = 1
    do idx = 1, n
        if (p1 <= ndef .and. (p2 > m .or. d_def(p1) <= lam(p2))) then
            diag(idx) = d_def(p1)
            q_top(idx) = top_def(p1)
            q_bot(idx) = bot_def(p1)
            p1 = p1 + 1
        else
            diag(idx) = lam(p2)
            q_top(idx) = top_act(p2)
            q_bot(idx) = bot_act(p2)
            p2 = p2 + 1
        end if
    end do
    off_diag = 0.0_dp

    deallocate (d, z, r_top, r_bot, da, za, top_a, bot_a, d_def, top_def, bot_def)
    deallocate (lam, eta, pole_idx, z_hat, top_act, bot_act)
end subroutine cuppen_two_rows

!> CAF-parallel secular root solve + Gu-Eisenstat z_hat + on-the-fly row projections.
subroutine solve_secular_caf(m, da, za, rho_n, top_a, bot_a, lam, top_act, bot_act)
    integer, intent(in) :: m
    real(dp), intent(in) :: da(m), za(m), rho_n, top_a(m), bot_a(m)
    real(dp), intent(out) :: lam(m), top_act(m), bot_act(m)
    real(dp), allocatable :: lam_c(:) [:], eta_c(:) [:], top_c(:) [:], bot_c(:) [:]
    integer, allocatable :: pole_c(:) [:]
    real(dp) :: eta(m), z_hat(m), w(m), nrm, diff
    integer :: pole_idx(m), me, nimg, j, i, img

    me = this_image()
    nimg = num_images()
    allocate (lam_c(m) [*], eta_c(m) [*], pole_c(m) [*], top_c(m) [*], bot_c(m) [*])
    lam_c = 0.0_dp
    eta_c = 0.0_dp
    pole_c = 1
    top_c = 0.0_dp
    bot_c = 0.0_dp

    do j = 1, m
        if (.not. caf_owns_index(j, me, nimg)) cycle
        call secular_root_shifted(m, j, da, za, rho_n, lam_c(j), pole_c(j), eta_c(j))
    end do
    sync all

    if (me == 1) then
        do j = 1, m
            img = caf_root_owner(j, nimg)
            if (img == 1) then
                lam(j) = lam_c(j)
                eta(j) = eta_c(j)
                pole_idx(j) = pole_c(j)
            else
                lam(j) = lam_c(j) [img]
                eta(j) = eta_c(j) [img]
                pole_idx(j) = pole_c(j) [img]
            end if
        end do
        lam_c = lam
        eta_c = eta
        pole_c = pole_idx
    end if
    sync all
    lam = lam_c(:) [1]
    eta = eta_c(:) [1]
    pole_idx = pole_c(:) [1]
    sync all

    call gu_eisenstat_zhat(m, da, za, rho_n, pole_idx, eta, z_hat)

    do j = 1, m
        if (.not. caf_owns_index(j, me, nimg)) cycle
        do i = 1, m
            diff = (da(i) - da(pole_idx(j))) - eta(j)
            w(i) = z_hat(i) / diff
        end do
        nrm = blue_norm2(w)
        if (nrm > 0.0_dp) w = w / nrm
        top_c(j) = dot2(top_a, w)
        bot_c(j) = dot2(bot_a, w)
    end do
    sync all

    if (me == 1) then
        do j = 1, m
            img = caf_root_owner(j, nimg)
            if (img == 1) then
                top_act(j) = top_c(j)
                bot_act(j) = bot_c(j)
            else
                top_act(j) = top_c(j) [img]
                bot_act(j) = bot_c(j) [img]
            end if
        end do
        top_c = top_act
        bot_c = bot_act
    end if
    sync all
    top_act = top_c(:) [1]
    bot_act = bot_c(:) [1]
    sync all
    deallocate (lam_c, eta_c, pole_c, top_c, bot_c)
end subroutine solve_secular_caf

!> Solve 1 + rho_n * sum_{i=1}^m za(i)^2 / (da(i) - lam) = 0 for root j in
!> (da(j), da(j+1)) (or (da(m), da(m) + rho_n * sum(za^2)] for j = m),
!> shifting origin to the closer pole so da(i) - lam never suffers cancellation.
subroutine secular_root_shifted(m, j, da, za, rho_n, lam, p_idx, eta)
    integer, intent(in) :: m, j
    real(dp), intent(in) :: da(m), za(m), rho_n
    real(dp), intent(out) :: lam, eta
    integer, intent(out) :: p_idx

    real(dp) :: delta_i(m), z2(m)
    real(dp) :: mid_off, f_mid, psi, phi, dpsi, dphi, w, dw
    real(dp) :: lo, hi, eta_try, origin, gap, d_j, d_jp1
    real(dp) :: c1, c2, c3, aa, bb, cc, disc, step_eta, err_bnd, zsum2
    real(dp) :: denom, eps
    integer :: i, it

    eps = epsilon(1.0_dp)
    zsum2 = 0.0_dp
    do i = 1, m
        z2(i) = za(i) * za(i)
        zsum2 = zsum2 + z2(i)
    end do

    if (j == m) then
        p_idx = m
        origin = da(m)
        do i = 1, m
            delta_i(i) = da(i) - origin
        end do
        lo = 0.0_dp
        hi = rho_n * zsum2
        ! Analytic 2-pole starting guess for the top root (or exact if m == 1)
        if (m >= 2) then
            gap = da(m) - da(m - 1)
            aa = 1.0_dp
            bb = -(gap + rho_n * (z2(m - 1) + z2(m)))
            cc = rho_n * z2(m) * gap
            disc = max(0.0_dp, bb * bb - 4.0_dp * aa * cc)
            eta = (-bb + sqrt(disc)) / (2.0_dp * aa)
            if (eta <= lo .or. eta >= hi) eta = 0.5_dp * (lo + hi)
        else
            eta = hi
        end if
    else
        gap = da(j + 1) - da(j)
        mid_off = 0.5_dp * gap
        ! Evaluate f at midpoint da(j) + mid_off to pick the closer pole as origin.
        psi = 0.0_dp
        phi = 0.0_dp
        do i = 1, j
            psi = psi + z2(i) / ((da(i) - da(j)) - mid_off)
        end do
        do i = j + 1, m
            phi = phi + z2(i) / ((da(i) - da(j)) - mid_off)
        end do
        f_mid = 1.0_dp + rho_n * (psi + phi)
        if (f_mid >= 0.0_dp) then
            ! Root lies in (da(j), mid] -> shift to left pole da(j), eta > 0
            p_idx = j
            origin = da(j)
            lo = 0.0_dp
            hi = mid_off
        else
            ! Root lies in (mid, da(j+1)) -> shift to right pole da(j+1), eta < 0
            p_idx = j + 1
            origin = da(j + 1)
            lo = -mid_off
            hi = 0.0_dp
        end if
        do i = 1, m
            delta_i(i) = da(i) - origin
        end do
        ! Start from midpoint of chosen half-interval (guaranteed inside (lo, hi))
        eta = 0.5_dp * (lo + hi)
    end if

    do it = 1, 60
        psi = 0.0_dp
        dpsi = 0.0_dp
        do i = 1, j
            denom = delta_i(i) - eta
            psi = psi + z2(i) / denom
            dpsi = dpsi + z2(i) / (denom * denom)
        end do
        phi = 0.0_dp
        dphi = 0.0_dp
        do i = j + 1, m
            denom = delta_i(i) - eta
            phi = phi + z2(i) / denom
            dphi = dphi + z2(i) / (denom * denom)
        end do
        w = 1.0_dp + rho_n * (psi + phi)
        dw = rho_n * (dpsi + dphi)

        if (w < 0.0_dp) then
            if (eta > lo) lo = eta
        else
            if (eta < hi) hi = eta
        end if

        err_bnd = 8.0_dp * eps * (1.0_dp + rho_n * (abs(psi) + abs(phi)))
        if (abs(w) <= err_bnd .or. (hi - lo) <= 4.0_dp * eps * (abs(origin) + abs(eta))) exit

        ! Two-pole rational interpolation (Li / Borges-Gragg): fits exact poles
        ! at delta_i(j) and delta_i(j+1) (or delta_i(m-1), delta_i(m) for j == m).
        if (j < m) then
            d_j = delta_i(j) - eta
            d_jp1 = delta_i(j + 1) - eta
            c1 = rho_n * dpsi * d_j * d_j
            c2 = rho_n * dphi * d_jp1 * d_jp1
            c3 = w - rho_n * (dpsi * d_j + dphi * d_jp1)
            ! Solve c3 + c1/(d_j - s) + c2/(d_jp1 - s) = 0 for s = eta_new - eta
            aa = c3
            bb = -(c3 * (d_j + d_jp1) + c1 + c2)
            cc = w * d_j * d_jp1
            disc = bb * bb - 4.0_dp * aa * cc
            if (disc >= 0.0_dp) then
                disc = sqrt(disc)
                if (bb <= 0.0_dp) then
                    step_eta = (2.0_dp * cc) / (-bb + disc)
                else if (abs(aa) > 1.0e-300_dp) then
                    step_eta = (-bb - disc) / (2.0_dp * aa)
                else
                    step_eta = -cc / bb
                end if
                eta_try = eta + step_eta
            else
                eta_try = eta - w / dw
            end if
        else
            ! Top root j == m: single-pole + constant rational fit
            d_j = delta_i(m) - eta
            c1 = rho_n * dpsi * d_j * d_j
            c3 = w - rho_n * dpsi * d_j
            if (abs(c3) > 0.0_dp) then
                step_eta = d_j + c1 / c3
                eta_try = eta + step_eta
            else
                eta_try = eta - w / dw
            end if
        end if

        ! Safeguard: fall back to Newton or bisection if step escapes (lo, hi)
        if (eta_try <= lo .or. eta_try >= hi .or. eta_try /= eta_try) then
            eta_try = eta - w / dw
            if (eta_try <= lo .or. eta_try >= hi .or. eta_try /= eta_try) then
                eta_try = 0.5_dp * (lo + hi)
            end if
        end if
        eta = eta_try
    end do

    lam = origin + eta
end subroutine secular_root_shifted

!> Gu-Eisenstat (1994) modified weights z_hat guaranteeing full numerical
!> orthogonality of eigenvectors to machine precision even for clustered poles:
!>   z_hat(i)^2 = ((lam(i) - da(i)) / rho_n) * prod_{k /= i} ((lam(k) - da(i)) / (da(k) - da(i)))
subroutine gu_eisenstat_zhat(m, da, za, rho_n, pole_idx, eta, z_hat)
    integer, intent(in) :: m
    real(dp), intent(in) :: da(m), za(m), rho_n, eta(m)
    integer, intent(in) :: pole_idx(m)
    real(dp), intent(out) :: z_hat(m)
    real(dp) :: prod, num, den, ratio
    integer :: i, k, eshift

    do i = 1, m
        ! Every factor is strictly positive; track binary exponent shift to prevent
        ! any intermediate overflow/underflow for large m.
        num = (da(pole_idx(i)) - da(i)) + eta(i)
        prod = max(0.0_dp, num / rho_n)
        eshift = 0
        do k = 1, m
            if (k == i) cycle
            num = (da(pole_idx(k)) - da(i)) + eta(k)
            den = da(k) - da(i)
            ratio = num / den
            if (ratio > 0.0_dp) then
                prod = prod * ratio
                if (prod > 1.0e100_dp) then
                    prod = scale(prod, -300)
                    eshift = eshift + 300
                else if (prod > 0.0_dp .and. prod < 1.0e-100_dp) then
                    prod = scale(prod, 300)
                    eshift = eshift - 300
                end if
            end if
        end do
        if (mod(abs(eshift), 2) == 1) then
            prod = prod * 2.0_dp
            eshift = eshift - 1
        end if
        z_hat(i) = sign(scale(sqrt(max(0.0_dp, prod)), eshift / 2), za(i))
    end do
end subroutine gu_eisenstat_zhat

!> On-the-fly O(m^2)-time, O(m)-space projection of secular eigenvectors onto
!> row 1 (top_a) and row n (bot_a) without ever forming the m x m eigenvector matrix.
subroutine project_two_rows(m, da, z_hat, pole_idx, eta, top_a, bot_a, top_act, bot_act)
    integer, intent(in) :: m
    real(dp), intent(in) :: da(m), z_hat(m), eta(m), top_a(m), bot_a(m)
    integer, intent(in) :: pole_idx(m)
    real(dp), intent(out) :: top_act(m), bot_act(m)
    real(dp) :: w(m), nrm, diff
    integer :: i, j

    do j = 1, m
        do i = 1, m
            diff = (da(i) - da(pole_idx(j))) - eta(j)
            w(i) = z_hat(i) / diff
        end do
        nrm = blue_norm2(w)
        if (nrm > 0.0_dp) w = w / nrm
        top_act(j) = dot2(top_a, w)
        bot_act(j) = dot2(bot_a, w)
    end do
end subroutine project_two_rows

end module gjp_imtqlx_dc
