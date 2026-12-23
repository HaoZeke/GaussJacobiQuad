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
!> quadrature nodes and weights without ever materializing an n x n matrix).
!>
!> The rows of a merged vector are only as good as the distance eta of its root
!> from the pole next to it, and they enter the rank-one update of the next
!> level. Every root is therefore iterated until eta itself, and not only the
!> eigenvalue, has converged.
!>
!> References:
!>   - Cuppen (1980), Numer. Math. 36, 177-195, doi:10.1007/BF01396757
!>   - Gu & Eisenstat (1994), SIAM J. Matrix Anal. Appl. 15(4), 1266-1276,
!>     doi:10.1137/S089547989223924X (modified weights of the rank-one update)
!>   - Gu & Eisenstat (1995), SIAM J. Matrix Anal. Appl. 16(1), 172-191,
!>     doi:10.1137/S0895479892241287 (divide and conquer)
!>   - Li (1994), LAPACK Working Note 89 (dlaed4 shifted secular solver)
module gjp_imtqlx_dc
use gjp_types, only: dp
use gjp_imtqlx, only: imtqlx
use gjp_images, only: caf_share
use rgsafemath, only: blue_norm2, dot2, safe_givens
implicit none

private
public :: imtqlx_dc

integer, parameter :: leaf_size = 32

contains

!> Eigenvalues of the tridiagonal matrix and the first row of Q.
!>
!> @param[in] n Order of the matrix
!> @param[in] diag Diagonal
!> @param[in] off_diag Subdiagonal
!> @param[out] evals Eigenvalues, ascending
!> @param[out] q1 First components of their unit eigenvectors
!> @param[in] use_caf Divide the secular roots and vector projections between the
!>            images at levels with at least 32 of them.
!> @param[out] ok false when a leaf or a secular root does not converge
subroutine imtqlx_dc(n, diag, off_diag, evals, q1, use_caf, ok)
    integer, intent(in) :: n
    real(dp), intent(in) :: diag(n), off_diag(n - 1)
    real(dp), intent(out) :: evals(n)
    real(dp), intent(out) :: q1(n)
    logical, intent(in) :: use_caf
    logical, intent(out) :: ok
    real(dp) :: owork(n), q_bot(n)

    evals = diag
    owork(1:n - 1) = off_diag
    owork(n) = 0.0_dp
    call cuppen_two_rows(n, evals, owork, q1, q_bot, use_caf, ok)
end subroutine imtqlx_dc

recursive subroutine cuppen_two_rows(n, diag, off_diag, q_top, q_bot, use_caf, ok)
    integer, intent(in) :: n
    real(dp), intent(inout) :: diag(n), off_diag(n)
    real(dp), intent(out) :: q_top(n), q_bot(n)
    logical, intent(in) :: use_caf
    logical, intent(out) :: ok

    integer :: k, n2, i, m, ndef, p1, p2, idx
    real(dp) :: rho_eff, sgn, z_norm, rho_n, tol
    real(dp) :: cg, sg, rg, t1, b1, d_tau
    real(dp), allocatable :: d1(:), o1(:), top1(:), bot1(:)
    real(dp), allocatable :: d2(:), o2(:), top2(:), bot2(:)
    real(dp), allocatable :: d(:), z(:), r_top(:), r_bot(:)
    real(dp), allocatable :: da(:), za(:), top_a(:), bot_a(:)
    real(dp), allocatable :: d_def(:), top_def(:), bot_def(:)
    real(dp), allocatable :: lam(:), top_act(:), bot_act(:)

    if (n <= leaf_size) then
        call leaf_two_rows(n, diag, off_diag, q_top, q_bot, ok)
        return
    end if

    k = n / 2
    n2 = n - k
    rho_eff = abs(off_diag(k))
    sgn = merge(-1.0_dp, 1.0_dp, off_diag(k) < 0.0_dp)

    allocate (d1(k), o1(k), top1(k), bot1(k))
    allocate (d2(n2), o2(n2), top2(n2), bot2(n2))

    ! T = blkdiag(T1_mod, T2_mod) + rho_eff * u * u^T with u = e_k + sgn * e_{k+1}.
    ! Guaranteeing rho_eff >= 0 keeps every secular root strictly above its pole.
    d1 = diag(1:k)
    o1 = off_diag(1:k)
    d1(k) = d1(k) - rho_eff
    d2 = diag(k + 1:n)
    o2 = off_diag(k + 1:n)
    d2(1) = d2(1) - rho_eff

    call cuppen_two_rows(k, d1, o1, top1, bot1, use_caf, ok)
    if (.not. ok) return
    call cuppen_two_rows(n2, d2, o2, top2, bot2, use_caf, ok)
    if (.not. ok) return

    ! O(n) linear merge of the two sorted subproblem spectra.
    allocate (d(n), z(n), r_top(n), r_bot(n))
    p1 = 1
    p2 = 1
    do idx = 1, n
        if (take_first(d1, p1, k, d2, p2, n2)) then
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

    z_norm = blue_norm2(z)
    if (rho_eff == 0.0_dp .or. z_norm == 0.0_dp) then
        diag = d
        q_top = r_top
        q_bot = r_bot
        return
    end if

    rho_n = rho_eff * (z_norm * z_norm)
    z = z / z_norm
    tol = 8.0_dp * epsilon(1.0_dp) * max(maxval(abs(d)), rho_n, tiny(1.0_dp))

    ! Single-pass Cuppen / LAPACK dlaed2 deflation (handles arbitrary multiplicities,
    ! including symmetric alpha == beta matrices where d1 and d2 coincide).
    allocate (da(n), za(n), top_a(n), bot_a(n))
    allocate (d_def(n), top_def(n), bot_def(n))
    m = 0
    ndef = 0
    do i = 1, n
        if (rho_n * abs(z(i)) <= tol) then
            call deflate(d(i), r_top(i), r_bot(i))
            cycle
        end if
        if (m > 0) then
            call safe_givens(za(m), z(i), cg, sg, rg)
            if (abs((d(i) - da(m)) * cg * sg) <= tol) then
                ! Deflate rotated second vector (zero z component); keep exact
                ! 2x2 Rayleigh diagonals (c^2*d1 + s^2*d2 and s^2*d1 + c^2*d2).
                d_tau = (sg * sg) * (d(i) - da(m))
                t1 = cg * top_a(m) + sg * r_top(i)
                b1 = cg * bot_a(m) + sg * r_bot(i)
                call deflate(d(i) - d_tau, -sg * top_a(m) + cg * r_top(i), &
                             -sg * bot_a(m) + cg * r_bot(i))
                da(m) = da(m) + d_tau
                za(m) = rg
                top_a(m) = t1
                bot_a(m) = b1
                cycle
            end if
        end if
        m = m + 1
        da(m) = d(i)
        za(m) = z(i)
        top_a(m) = r_top(i)
        bot_a(m) = r_bot(i)
    end do

    allocate (lam(m), top_act(m), bot_act(m))
    if (m == 1) then
        lam(1) = da(1) + rho_n * za(1) * za(1)
        top_act(1) = top_a(1)
        bot_act(1) = bot_a(1)
    else if (m > 1) then
        call solve_secular(m, da(1:m), za(1:m), rho_n, top_a(1:m), bot_a(1:m), use_caf, &
                           lam, top_act, bot_act, ok)
        if (.not. ok) return
    end if

    ! O(n) merge of sorted deflated eigenvalues and sorted active secular eigenvalues.
    p1 = 1
    p2 = 1
    do idx = 1, n
        if (take_first(d_def, p1, ndef, lam, p2, m)) then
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

contains

    !> Insert an eigenpair that the rank-one update does not change.
    subroutine deflate(d_val, top, bot)
        real(dp), intent(in) :: d_val, top, bot
        integer :: at
        ndef = ndef + 1
        at = ndef
        do while (at > 1)
            if (d_def(at - 1) <= d_val) exit
            d_def(at) = d_def(at - 1)
            top_def(at) = top_def(at - 1)
            bot_def(at) = bot_def(at - 1)
            at = at - 1
        end do
        d_def(at) = d_val
        top_def(at) = top
        bot_def(at) = bot
    end subroutine deflate

end subroutine cuppen_two_rows

!> Merge order of the lists a(pa:na) and b(pb:nb), one of which has an element.
pure logical function take_first(a, pa, na, b, pb, nb) result(first)
    real(dp), intent(in) :: a(:), b(:)
    integer, intent(in) :: pa, na, pb, nb
    first = pa <= na
    if (first .and. pb <= nb) first = a(pa) <= b(pb)
end function take_first

!> First and last row of Q for a small matrix, by the QL iteration.
subroutine leaf_two_rows(n, diag, off_diag, q_top, q_bot, ok)
    integer, intent(in) :: n
    real(dp), intent(inout) :: diag(n), off_diag(n)
    real(dp), intent(out) :: q_top(n), q_bot(n)
    logical, intent(out) :: ok
    real(dp) :: rows(2, n)
    rows = 0.0_dp
    rows(1, 1) = 1.0_dp
    rows(2, n) = 1.0_dp
    call imtqlx(n, diag, off_diag, rows, ok)
    q_top = rows(1, :)
    q_bot = rows(2, :)
end subroutine leaf_two_rows

!> Roots of the secular equation and the two rows of the updated vectors.
!>
!> Each image takes every num_images()-th root when use_caf is set.
subroutine solve_secular(m, da, za, rho_n, top_a, bot_a, use_caf, lam, top_act, bot_act, ok)
    integer, intent(in) :: m
    real(dp), intent(in) :: da(m), za(m), rho_n, top_a(m), bot_a(m)
    logical, intent(in) :: use_caf
    real(dp), intent(out) :: lam(m), top_act(m), bot_act(m)
    logical, intent(out) :: ok
    real(dp) :: eta(m), z_hat(m)
    integer :: pole_idx(m), me, nimg, j

    me = 1
    nimg = 1
    if (use_caf .and. m >= 32) then
        me = this_image()
        nimg = num_images()
    end if

    ok = .true.
    lam = 0.0_dp
    eta = 0.0_dp
    pole_idx = 0
    do j = me, m, nimg
        call secular_root_shifted(m, j, da, za, rho_n, lam(j), pole_idx(j), eta(j), ok)
        if (.not. ok) exit
    end do
    if (nimg > 1) then
        call co_sum(pole_idx)
        call caf_share(m, lam, eta, ok)
    end if
    if (.not. ok) return

    call gu_eisenstat_zhat(m, da, za, rho_n, pole_idx, eta, z_hat)
    top_act = 0.0_dp
    bot_act = 0.0_dp
    do j = me, m, nimg
        call project_two_rows(m, da, z_hat, da(pole_idx(j)), eta(j), top_a, bot_a, &
                              top_act(j), bot_act(j))
    end do
    if (nimg > 1) call caf_share(m, top_act, bot_act, ok)
end subroutine solve_secular

!> Solve 1 + rho_n * sum_{i=1}^m za(i)^2 / (da(i) - lam) = 0 for root j in
!> (da(j), da(j+1)) (or (da(m), da(m) + rho_n * sum(za^2)] for j = m),
!> shifting origin to the closer pole so da(i) - lam never suffers cancellation.
!>
!> @param[in] m Number of poles
!> @param[in] j Number of the root, from the left
!> @param[in] da Poles, ascending
!> @param[in] za Components of the rank-one vector, none of them zero
!> @param[in] rho_n Its positive factor
!> @param[out] lam The root
!> @param[out] p_idx Number of the closer pole
!> @param[out] eta Distance of the root from da(p_idx), to full relative accuracy
!> @param[out] ok false when the iteration does not converge
subroutine secular_root_shifted(m, j, da, za, rho_n, lam, p_idx, eta, ok)
    integer, intent(in) :: m, j
    real(dp), intent(in) :: da(m), za(m), rho_n
    real(dp), intent(out) :: lam, eta
    integer, intent(out) :: p_idx
    logical, intent(out) :: ok

    integer, parameter :: max_iter = 200
    real(dp), parameter :: eps = epsilon(1.0_dp)
    real(dp) :: delta_i(m), z2(m)
    real(dp) :: mid_off, psi, phi, dpsi, dphi, partial, w, dw
    real(dp) :: lo, hi, eta_try, origin, gap, d_j, d_jp1
    real(dp) :: c1, c2, c3, bb, cc, disc, step_eta, denom
    integer :: i, it

    z2 = za * za
    if (j == m) then
        p_idx = m
        lo = 0.0_dp
        hi = rho_n * sum(z2)
        ! Analytic 2-pole starting guess for the top root
        gap = da(m) - da(m - 1)
        bb = gap + rho_n * (z2(m - 1) + z2(m))
        cc = rho_n * z2(m) * gap
        eta = 0.5_dp * (bb + sqrt(max(0.0_dp, bb * bb - 4.0_dp * cc)))
        if (eta <= lo .or. eta >= hi) eta = 0.5_dp * (lo + hi)
    else
        ! The sign at the midpoint of the poles tells which one is closer.
        mid_off = 0.5_dp * (da(j + 1) - da(j))
        w = 0.0_dp
        do i = 1, m
            w = w + z2(i) / ((da(i) - da(j)) - mid_off)
        end do
        if (1.0_dp + rho_n * w >= 0.0_dp) then
            ! Root lies in (da(j), mid] -> shift to left pole da(j), eta > 0
            p_idx = j
            lo = 0.0_dp
            hi = mid_off
        else
            ! Root lies in (mid, da(j+1)) -> shift to right pole da(j+1), eta < 0
            p_idx = j + 1
            lo = -mid_off
            hi = 0.0_dp
        end if
        eta = 0.5_dp * (lo + hi)
    end if
    origin = da(p_idx)
    delta_i = da - origin

    ok = .true.
    do it = 1, max_iter
        ! Both sums end with the terms of the poles next to the root, which are
        ! the large ones. partial bounds the rounding errors of the summation.
        psi = 0.0_dp
        dpsi = 0.0_dp
        partial = 0.0_dp
        do i = 1, j
            denom = delta_i(i) - eta
            psi = psi + z2(i) / denom
            dpsi = dpsi + z2(i) / (denom * denom)
            partial = partial + abs(psi)
        end do
        phi = 0.0_dp
        dphi = 0.0_dp
        do i = m, j + 1, -1
            denom = delta_i(i) - eta
            phi = phi + z2(i) / denom
            dphi = dphi + z2(i) / (denom * denom)
            partial = partial + abs(phi)
        end do
        w = 1.0_dp + rho_n * (psi + phi)
        dw = rho_n * (dpsi + dphi)

        if (w < 0.0_dp) then
            lo = max(lo, eta)
        else
            hi = min(hi, eta)
        end if
        if (abs(w) <= eps * (8.0_dp + rho_n * (8.0_dp * (abs(psi) + abs(phi)) + partial)) .or. &
            hi - lo <= 4.0_dp * eps * abs(eta)) then
            lam = origin + eta
            return
        end if

        ! Two-pole rational interpolation (Li / Borges-Gragg): fits exact poles
        ! at delta_i(j) and delta_i(j+1) (or delta_i(m) alone for j == m).
        if (j < m) then
            d_j = delta_i(j) - eta
            d_jp1 = delta_i(j + 1) - eta
            c1 = rho_n * dpsi * d_j * d_j
            c2 = rho_n * dphi * d_jp1 * d_jp1
            c3 = w - rho_n * (dpsi * d_j + dphi * d_jp1)
            ! Solve c3 + c1/(d_j - s) + c2/(d_jp1 - s) = 0 for s = eta_new - eta
            bb = -(c3 * (d_j + d_jp1) + c1 + c2)
            cc = w * d_j * d_jp1
            disc = bb * bb - 4.0_dp * c3 * cc
            if (disc < 0.0_dp) then
                step_eta = -w / dw
            else if (bb <= 0.0_dp) then
                step_eta = (2.0_dp * cc) / (-bb + sqrt(disc))
            else if (abs(c3) > 1.0e-300_dp) then
                step_eta = (-bb - sqrt(disc)) / (2.0_dp * c3)
            else
                step_eta = -cc / bb
            end if
        else
            d_j = delta_i(m) - eta
            c3 = w - rho_n * dpsi * d_j
            step_eta = -w / dw
            if (abs(c3) > 0.0_dp) step_eta = d_j + (rho_n * dpsi * d_j * d_j) / c3
        end if

        ! Safeguard: fall back to Newton or bisection if step escapes (lo, hi)
        eta_try = eta + step_eta
        if (.not. (eta_try > lo .and. eta_try < hi)) eta_try = eta - w / dw
        if (.not. (eta_try > lo .and. eta_try < hi)) eta_try = 0.5_dp * (lo + hi)
        eta = eta_try
    end do
    ok = .false.
end subroutine secular_root_shifted

!> Gu-Eisenstat (1994) modified weights z_hat guaranteeing full numerical
!> orthogonality of eigenvectors to machine precision even for clustered poles:
!>   z_hat(i)^2 = ((lam(i) - da(i)) / rho_n) * prod_{k /= i} ((lam(k) - da(i)) / (da(k) - da(i)))
subroutine gu_eisenstat_zhat(m, da, za, rho_n, pole_idx, eta, z_hat)
    integer, intent(in) :: m
    real(dp), intent(in) :: da(m), za(m), rho_n, eta(m)
    integer, intent(in) :: pole_idx(m)
    real(dp), intent(out) :: z_hat(m)
    real(dp) :: prod, ratio
    integer :: i, k, eshift

    do i = 1, m
        ! Every factor is strictly positive; track binary exponent shift to prevent
        ! any intermediate overflow/underflow for large m. The shift stays even.
        prod = max(0.0_dp, ((da(pole_idx(i)) - da(i)) + eta(i)) / rho_n)
        eshift = 0
        do k = 1, m
            if (k == i) cycle
            ratio = ((da(pole_idx(k)) - da(i)) + eta(k)) / (da(k) - da(i))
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
        z_hat(i) = sign(scale(sqrt(prod), eshift / 2), za(i))
    end do
end subroutine gu_eisenstat_zhat

!> On-the-fly O(m)-time, O(m)-space projection of one secular eigenvector, whose
!> root is pole + eta, onto row 1 (top_a) and row n (bot_a).
subroutine project_two_rows(m, da, z_hat, pole, eta, top_a, bot_a, top_act, bot_act)
    integer, intent(in) :: m
    real(dp), intent(in) :: da(m), z_hat(m), pole, eta, top_a(m), bot_a(m)
    real(dp), intent(out) :: top_act, bot_act
    real(dp) :: w(m), nrm

    w = z_hat / ((da - pole) - eta)
    nrm = blue_norm2(w)
    if (nrm > 0.0_dp) w = w / nrm
    top_act = dot2(top_a, w)
    bot_act = dot2(bot_a, w)
end subroutine project_two_rows

end module gjp_imtqlx_dc
