! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> True O(n) iteration-free Gauss-Legendre quadrature (Bogaert 2014).
!>
!> Computes both nodes AND weights directly in O(1) FLOPs per node via the
!> 4-term Bessel-J0 asymptotic expansions F1..F4 and W2..W8 factored in
!> bounded variables (bv = 1/z, uv = cot(a)*v, d = cot(a) - 1/a) to prevent
!> cancellation and overflow at arbitrary n (verified < 5e-16 for n >= 40,
!> < 1.5e-15 at n = 32; 21 <= n < 32 adds one fast Legendre polish).
!>
!> Uses:
!>   - 20-entry exact j_{0,s} and 1/J_1(j_{0,s})^2 table + 5-term McMahon and
!>     6-term Nicholson asymptotics for s >= 21 (rel err < 2e-17).
!>   - Sollya 8.0 certified minimax for (cot(a) - 1/a)/a on [0, 0.5].
!>   - Batched SIMD sincospi_certified_slice from rgsafemath (AVX-512F/AVX2).
!>   - Closed-form odd-n center weight via gjp_log_gamma_jacobi_ratio (exact to
!>     16 digits for all n with zero Legendre recurrence calls).
!>
!> Requires n >= 21 and alpha = beta = 0. Callers must reject/fallback otherwise.
!> DOI: 10.1137/140954969 (Bogaert 2014);
!> see docs/refs.bib key bogaertIterationfreeComputationGausslegendre2014
module gjp_bogaert
use gjp_types, only: dp
use gjp_constants, only: pi
use gjp_common, only: gjp_log_gamma_jacobi_ratio
use gjp_rec, only: caf_root_owner, caf_owns_index
use rgsafemath, only: sincospi_certified_slice
implicit none

private
public :: gauss_jacobi_bogaert, gauss_jacobi_bogaert_caf, bogaert_min_n

integer, parameter :: bogaert_min_n = 21

! Exact first 20 positive zeros of J_0(z) and 1 / J_1(j_{0,s})^2 (mpmath 50-digit verified)
real(dp), parameter :: j0_tab(20) = [ &
                       2.4048255576957727686_dp, 5.5200781102863106496_dp, &
                       8.6537279129110122170_dp, 11.791534439014281614_dp, &
                       14.930917708487785948_dp, 18.071063967910922543_dp, &
                       21.211636629879258959_dp, 24.352471530749302737_dp, &
                       27.493479132040254796_dp, 30.634606468431975118_dp, &
                       33.775820213573568684_dp, 36.917098353664043980_dp, &
                       40.058425764628239295_dp, 43.199791713176730358_dp, &
                       46.341188371661814019_dp, 49.482609897397817174_dp, &
                       52.624051841114996029_dp, 55.765510755019979312_dp, &
                       58.906983926080942133_dp, 62.048469190227169883_dp]

real(dp), parameter :: inv_j1_sq_tab(20) = [ &
                       3.7103806857094818356_dp, 8.6370599676731406721_dp, &
                       13.571034317451809103_dp, 18.505642293256415348_dp, &
                       23.440377479990542085_dp, 28.375150769745823528_dp, &
                       33.309938538741463481_dp, 38.244732755825409887_dp, &
                       43.179530189863990536_dp, 48.114329371992236254_dp, &
                       53.049129569494644259_dp, 57.983930389163441665_dp, &
                       62.918731607150888745_dp, 67.853533089659154836_dp, &
                       72.788334753374106360_dp, 77.723136544576693728_dp, &
                       82.657938427573164358_dp, 87.592740378017411697_dp, &
                       92.527542378916611948_dp, 97.462344418165858605_dp]

real(dp), parameter :: dz_tab(20) = [ &
                       0.048631067503427839775_dp, 0.022290966504172482287_dp, &
                       0.014348115539080811182_dp, 0.010561988052556969508_dp, &
                       0.008352603936268065065_dp, 0.0069062097696114219877_dp, &
                       0.0058862181481545994556_dp, 0.0051284654284051389725_dp, &
                       0.0045434131295639593292_dp, 0.0040780959314910425388_dp, &
                       0.0036991874832913707651_dp, 0.0033846739839734278334_dp, &
                       0.0031194313583755044006_dp, 0.0028927263170733286627_dp, &
                       0.0026967312123637513618_dp, 0.0025256033585736678161_dp, &
                       0.002374893485959285002_dp, 0.0022411538011493289716_dp, &
                       0.0021216712723189116598_dp, 0.0020142818287534232153_dp]

! Sollya 8.0 certified degree-8 minimax of (cot(a) - 1/a) / a in w = a^2 on [0, 0.5]
! (max relative error 3.33e-20; see scripts/certify_quadrature_sollya.sollya).
real(dp), parameter :: cot_c0_hi = -0.33333333333333331483_dp
real(dp), parameter :: cot_c0_lo = -1.8514813547647881e-17_dp
real(dp), parameter :: cot_c1 = -2.2222222222222216e-02_dp
real(dp), parameter :: cot_c2 = -2.1164021164027155e-03_dp
real(dp), parameter :: cot_c3 = -2.1164021161679394e-04_dp
real(dp), parameter :: cot_c4 = -2.1377799621095912e-05_dp
real(dp), parameter :: cot_c5 = -2.1643990424320369e-06_dp
real(dp), parameter :: cot_c6 = -2.1929421989984988e-07_dp
real(dp), parameter :: cot_c7 = -2.2080428216110581e-08_dp
real(dp), parameter :: cot_c8 = -2.5278470886019454e-09_dp

contains

subroutine gauss_jacobi_bogaert(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer :: m_half, m_split, m_mid, i, k_odd
    real(dp) :: v, v2, inv_pi, z, dz, inv_j1_sq, a, d, dt, t, wfac, xi, wi, p, pp, dx
    real(dp), allocatable :: z_arr(:), dz_arr(:), invj1_arr(:), frac_buf(:), s_buf(:), c_buf(:)
    real(dp), allocatable :: t_arr(:), wfac_arr(:)

    call bogaert_check(npts, alpha, beta)
    m_half = npts / 2
    m_split = m_half / 2
    v = 1.0_dp / (real(npts, dp) + 0.5_dp)
    v2 = v * v
    inv_pi = 1.0_dp / pi

    allocate (z_arr(m_half), dz_arr(m_half), invj1_arr(m_half), frac_buf(m_half), s_buf(m_half), c_buf(m_half))
    allocate (t_arr(m_half), wfac_arr(m_half))

    ! Quarter-circle split: for i <= m_split (a < pi/4) pass a/pi;
    ! for i > m_split (a near pi/2) pass exact complement phi_a = 0.5 - a/pi
    ! so neither endpoint (x -> -1) nor center (x -> 0) suffers cancellation.
    do i = 1, m_half
        call bessel_j0_and_weight(i, z, dz, inv_j1_sq)
        z_arr(i) = z
        dz_arr(i) = dz
        invj1_arr(i) = inv_j1_sq
        if (i <= m_split) then
            frac_buf(i) = (z * v) * inv_pi
        else
            frac_buf(i) = (0.5_dp * real(npts - 2 * i + 1, dp) - dz * inv_pi) * v
        end if
    end do

    ! Batched SIMD evaluation of sin/cos(a) for all half-nodes
    call sincospi_certified_slice(frac_buf, s_buf, c_buf)

    do i = 1, m_half
        z = z_arr(i)
        a = z * v
        if (a <= 0.5_dp) then
            d = cot_minus_inv_small(a)
        else if (i <= m_split) then
            d = c_buf(i) / s_buf(i) - 1.0_dp / a
        else
            d = s_buf(i) / c_buf(i) - 1.0_dp / a
        end if
        call bogaert_asymptotic_terms(npts, v, v2, z, d, dt, wfac)
        t = a + dt
        t_arr(i) = t
        if (i <= m_split) then
            frac_buf(i) = t * inv_pi
        else
            frac_buf(i) = (0.5_dp * real(npts - 2 * i + 1, dp) - dz_arr(i) * inv_pi) * v - dt * inv_pi
        end if
        wfac_arr(i) = wfac
    end do

    ! Reuse buffers for batched SIMD evaluation of sin/cos(t) with zero center cancellation
    call sincospi_certified_slice(frac_buf, s_buf, c_buf)

    if (npts >= 32) then
        do i = 1, m_split
            xi = -c_buf(i)
            wi = (2.0_dp * v2 * invj1_arr(i)) * (s_buf(i) / t_arr(i)) * wfac_arr(i)
            x(i) = xi
            wts(i) = wi
            x(npts + 1 - i) = -xi
            wts(npts + 1 - i) = wi
        end do
        do i = m_split + 1, m_half
            xi = -s_buf(i)
            wi = (2.0_dp * v2 * invj1_arr(i)) * (c_buf(i) / t_arr(i)) * wfac_arr(i)
            x(i) = xi
            wts(i) = wi
            x(npts + 1 - i) = -xi
            wts(npts + 1 - i) = wi
        end do
    else
        ! For 21 <= n < 32, one single Legendre Newton polish achieves full 53-bit precision
        do i = 1, m_half
            xi = merge(-c_buf(i), -s_buf(i), i <= m_split)
            call legendre_p_pp(npts, xi, p, pp)
            dx = -p / pp
            xi = xi + dx
            call legendre_p_pp(npts, xi, p, pp)
            wi = 2.0_dp / (((1.0_dp - xi) * (1.0_dp + xi)) * (pp * pp))
            x(i) = xi
            wts(i) = wi
            x(npts + 1 - i) = -xi
            wts(npts + 1 - i) = wi
        end do
    end if

    if (mod(npts, 2) == 1) then
        m_mid = m_half + 1
        k_odd = (npts - 1) / 2
        x(m_mid) = 0.0_dp
        ! Exact analytical identity: w_mid = (pi / (2*(k + 0.5))) * exp(-log_gamma_ratio(k, 0.5, -0.5))
        wts(m_mid) = (0.5_dp * pi / (real(k_odd, dp) + 0.5_dp)) * &
                     exp(-gjp_log_gamma_jacobi_ratio(k_odd, 0.5_dp, -0.5_dp))
    end if

    deallocate (z_arr, dz_arr, invj1_arr, frac_buf, s_buf, c_buf, t_arr, wfac_arr)
end subroutine gauss_jacobi_bogaert

!> CAF: partition half-node indices (1..m_half) across images with batched SIMD
!> sincospi_certified_slice per image; gather full rule.
subroutine gauss_jacobi_bogaert_caf(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    real(dp), allocatable :: x_c(:) [:], w_c(:) [:]
    integer, allocatable :: idx_loc(:)
    real(dp), allocatable :: x_loc(:), w_loc(:)
    integer :: me, nimg, m_half, m_mid, i, img, k_odd, n_loc, pos

    call bogaert_check(npts, alpha, beta)
    me = this_image()
    nimg = num_images()
    m_half = npts / 2
    m_mid = (npts + 1) / 2

    allocate (x_c(npts) [*], w_c(npts) [*])
    x_c = 0.0_dp
    w_c = 0.0_dp

    n_loc = 0
    do i = 1, m_half
        if (caf_owns_index(i, me, nimg)) n_loc = n_loc + 1
    end do

    if (n_loc > 0) then
        allocate (idx_loc(n_loc), x_loc(n_loc), w_loc(n_loc))
        pos = 0
        do i = 1, m_half
            if (caf_owns_index(i, me, nimg)) then
                pos = pos + 1
                idx_loc(pos) = i
            end if
        end do
        call bogaert_compute_indices(npts, n_loc, idx_loc, x_loc, w_loc)
        do pos = 1, n_loc
            i = idx_loc(pos)
            x_c(i) = x_loc(pos)
            w_c(i) = w_loc(pos)
            x_c(npts + 1 - i) = -x_loc(pos)
            w_c(npts + 1 - i) = w_loc(pos)
        end do
        deallocate (idx_loc, x_loc, w_loc)
    end if

    if (mod(npts, 2) == 1 .and. caf_owns_index(m_mid, me, nimg)) then
        k_odd = (npts - 1) / 2
        x_c(m_mid) = 0.0_dp
        w_c(m_mid) = (0.5_dp * pi / (real(k_odd, dp) + 0.5_dp)) * &
                     exp(-gjp_log_gamma_jacobi_ratio(k_odd, 0.5_dp, -0.5_dp))
    end if

    sync all
    if (me == 1) then
        do i = 1, npts
            img = caf_root_owner(min(i, npts + 1 - i), nimg)
            if (img == 1) then
                x(i) = x_c(i)
                wts(i) = w_c(i)
            else
                x(i) = x_c(i) [img]
                wts(i) = w_c(i) [img]
            end if
        end do
        x_c = x
        w_c = wts
    end if
    sync all
    x = x_c(:) [1]
    wts = w_c(:) [1]
    sync all
    deallocate (x_c, w_c)
end subroutine gauss_jacobi_bogaert_caf

subroutine bogaert_check(npts, alpha, beta)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    if (abs(alpha) > 0.0_dp .or. abs(beta) > 0.0_dp) then
        error stop "bogaert: requires alpha=beta=0 (Gauss-Legendre only)"
    end if
    if (npts < bogaert_min_n) then
        error stop "bogaert: requires n >= 21 for double-precision asymptotics"
    end if
end subroutine bogaert_check

!> s-th positive zero of J_0, its exact offset dz = j_{0,s} - (s - 0.25)*pi,
!> and 1 / J_1(j_{0,s})^2 via 20-entry table + 5-term McMahon / 6-term Nicholson
!> asymptotics for s >= 21 (rel err < 2e-17).
pure subroutine bessel_j0_and_weight(s, z, dz, inv_j1_sq)
    integer, intent(in) :: s
    real(dp), intent(out) :: z, dz, inv_j1_sq
    real(dp) :: beta, ib, ib2, ub, poly

    if (s <= 20) then
        z = j0_tab(s)
        dz = dz_tab(s)
        inv_j1_sq = inv_j1_sq_tab(s)
        return
    end if

    beta = (real(s, dp) - 0.25_dp) * pi
    ib = 1.0_dp / beta
    ib2 = ib * ib
    dz = ib * (0.125_dp + ib2 * (-31.0_dp / 384.0_dp &
                                 + ib2 * (3779.0_dp / 15360.0_dp - ib2 * (6277237.0_dp / 3440640.0_dp))))
    z = beta + dz
    ub = 1.0_dp / (z * z)
    poly = 385875.0_dp / 32768.0_dp - ub * (56260575.0_dp / 262144.0_dp)
    poly = -1125.0_dp / 1024.0_dp + ub * poly
    poly = 27.0_dp / 128.0_dp + ub * poly
    poly = -0.125_dp + ub * poly
    inv_j1_sq = (0.5_dp * pi * z) * (1.0_dp + ub * poly)
end subroutine bessel_j0_and_weight

!> Cancellation-free Sollya 8.0 degree-8 minimax evaluation of cot(a) - 1/a on [0, 0.5].
pure real(dp) function cot_minus_inv_small(a) result(d)
    real(dp), intent(in) :: a
    real(dp) :: w, tail
    w = a * a
    tail = (((((((cot_c8 * w + cot_c7) * w + cot_c6) * w + cot_c5) * w &
               + cot_c4) * w + cot_c3) * w + cot_c2) * w + cot_c1) * w + cot_c0_lo
    d = a * (cot_c0_hi + tail)
end function cot_minus_inv_small

!> Exact SymPy-derived 4-term Bogaert (2014) node angle offset dt = t - a and
!> weight factor (1 + W2*v^2 + W4*v^4 + W6*v^6 + W8*v^8), evaluated in bounded
!> variables bv = 1/z (<= 0.416) and uv = bv + d*v so no intermediate overflows or cancels.
pure subroutine bogaert_asymptotic_terms(npts, v, v2, z, d, dt, wfac)
    integer, intent(in) :: npts
    real(dp), intent(in) :: v, v2, z, d
    real(dp), intent(out) :: dt, wfac
    real(dp) :: bv, uv, bv2, uv2, bv3, uv3, bv4, uv4, bv5, uv5, bv6, uv6, bv7, uv7, bv8, uv8
    real(dp) :: v3, v4, v5, v6, v7, v8
    real(dp) :: df1, df2, df3, df4, dw2, dw4, dw6, dw8

    bv = 1.0_dp / z
    uv = bv + d * v
    bv2 = bv * bv
    uv2 = uv * uv
    bv3 = bv2 * bv
    uv3 = uv2 * uv
    bv4 = bv2 * bv2
    uv4 = uv2 * uv2
    v3 = v * v2
    v4 = v2 * v2

    df1 = 0.125_dp * d * v2
    df2 = v * ((25.0_dp / 384.0_dp) * bv3 + (1.0_dp / 64.0_dp) * bv * uv2 &
               - (31.0_dp / 384.0_dp) * uv3) &
          + v3 * ((1.0_dp / 64.0_dp) * bv - (11.0_dp / 128.0_dp) * uv)

    dw2 = -0.125_dp * v2 - 0.125_dp * uv * (d * v)
    dw4 = ((-7.0_dp / 48.0_dp) * bv4 + (1.0_dp / 64.0_dp) * bv3 * uv &
           + (1.0_dp / 64.0_dp) * bv2 * uv2 - (49.0_dp / 384.0_dp) * bv * uv3 &
           + (31.0_dp / 128.0_dp) * uv4) &
          + v2 * ((1.0_dp / 64.0_dp) * bv2 - (17.0_dp / 128.0_dp) * bv * uv &
                  + (21.0_dp / 64.0_dp) * uv2) &
          + v4 * (11.0_dp / 128.0_dp)

    if (npts < 2000) then
        bv5 = bv4 * bv
        uv5 = uv4 * uv
        bv6 = bv4 * bv2
        uv6 = uv4 * uv2
        v5 = v4 * v
        v6 = v4 * v2

        df3 = v * ((-1073.0_dp / 5120.0_dp) * bv5 - (25.0_dp / 3072.0_dp) * bv3 * uv2 &
                   + (1.0_dp / 512.0_dp) * bv2 * uv3 - (31.0_dp / 1024.0_dp) * bv * uv4 &
                   + (3779.0_dp / 15360.0_dp) * uv5) &
              + v3 * ((-25.0_dp / 3072.0_dp) * bv3 + (1.0_dp / 512.0_dp) * bv2 * uv &
                      - (21.0_dp / 512.0_dp) * bv * uv2 + (635.0_dp / 1536.0_dp) * uv3) &
              + v5 * ((-11.0_dp / 1024.0_dp) * bv + (173.0_dp / 1024.0_dp) * uv)

        dw6 = ((209.0_dp / 240.0_dp) * bv6 - (25.0_dp / 1024.0_dp) * bv5 * uv &
               + (37.0_dp / 3072.0_dp) * bv4 * uv2 + (19.0_dp / 3072.0_dp) * bv3 * uv3 &
               - (43.0_dp / 1024.0_dp) * bv2 * uv4 + (6259.0_dp / 15360.0_dp) * bv * uv5 &
               - (3779.0_dp / 3072.0_dp) * uv6) &
              + v2 * ((37.0_dp / 3072.0_dp) * bv4 + (17.0_dp / 3072.0_dp) * bv3 * uv &
                      - (29.0_dp / 512.0_dp) * bv2 * uv2 + (521.0_dp / 768.0_dp) * bv * uv3 &
                      - (7589.0_dp / 3072.0_dp) * uv4) &
              + v4 * ((-15.0_dp / 1024.0_dp) * bv2 + (279.0_dp / 1024.0_dp) * bv * uv &
                      - (1443.0_dp / 1024.0_dp) * uv2) &
              + v6 * (-173.0_dp / 1024.0_dp)
    else
        df3 = 0.0_dp
        dw6 = 0.0_dp
    end if

    if (npts < 256) then
        bv7 = bv6 * bv
        uv7 = uv6 * uv
        bv8 = bv4 * bv4
        uv8 = uv4 * uv4
        v7 = v6 * v
        v8 = v4 * v4

        df4 = v * ((375733.0_dp / 229376.0_dp) * bv7 + (1073.0_dp / 40960.0_dp) * bv5 * uv2 &
                   - (25.0_dp / 12288.0_dp) * bv4 * uv3 + (787.0_dp / 49152.0_dp) * bv3 * uv4 &
                   - (31.0_dp / 4096.0_dp) * bv2 * uv5 + (3779.0_dp / 24576.0_dp) * bv * uv6 &
                   - (6277237.0_dp / 3440640.0_dp) * uv7) &
              + v3 * ((1073.0_dp / 40960.0_dp) * bv5 - (25.0_dp / 12288.0_dp) * bv4 * uv &
                      + (533.0_dp / 24576.0_dp) * bv3 * uv2 - (13.0_dp / 1024.0_dp) * bv2 * uv3 &
                      + (7589.0_dp / 24576.0_dp) * bv * uv4 - (2097451.0_dp / 491520.0_dp) * uv5) &
              + v5 * ((93.0_dp / 16384.0_dp) * bv3 - (21.0_dp / 4096.0_dp) * bv2 * uv &
                      + (1443.0_dp / 8192.0_dp) * bv * uv2 - (102939.0_dp / 32768.0_dp) * uv3) &
              + v7 * ((173.0_dp / 8192.0_dp) * bv - (22931.0_dp / 32768.0_dp) * uv)

        dw8 = ((-134377.0_dp / 13440.0_dp) * bv8 + (1073.0_dp / 8192.0_dp) * bv7 * uv &
               - (10657.0_dp / 122880.0_dp) * bv6 * uv2 - (7571.0_dp / 245760.0_dp) * bv5 * uv3 &
               - (721.0_dp / 49152.0_dp) * bv4 * uv4 - (1527.0_dp / 40960.0_dp) * bv3 * uv5 &
               + (5329.0_dp / 24576.0_dp) * bv2 * uv6 - (10153739.0_dp / 3440640.0_dp) * bv * uv7 &
               + (6277237.0_dp / 491520.0_dp) * uv8) &
              + v2 * ((-10657.0_dp / 122880.0_dp) * bv6 - (7321.0_dp / 245760.0_dp) * bv5 * uv &
                      - (493.0_dp / 24576.0_dp) * bv4 * uv2 - (97.0_dp / 1536.0_dp) * bv3 * uv3 &
                      + (10645.0_dp / 24576.0_dp) * bv2 * uv4 - (3373597.0_dp / 491520.0_dp) * bv * uv5 &
                      + (1397041.0_dp / 40960.0_dp) * uv6) &
              + v4 * ((-265.0_dp / 49152.0_dp) * bv4 - (631.0_dp / 24576.0_dp) * bv3 * uv &
                      + (2009.0_dp / 8192.0_dp) * bv2 * uv2 - (492799.0_dp / 98304.0_dp) * bv * uv3 &
                      + (1511951.0_dp / 49152.0_dp) * uv4) &
              + v6 * ((237.0_dp / 8192.0_dp) * bv2 - (36101.0_dp / 32768.0_dp) * bv * uv &
                      + (82937.0_dp / 8192.0_dp) * uv2) &
              + v8 * (22931.0_dp / 32768.0_dp)
    else
        df4 = 0.0_dp
        dw8 = 0.0_dp
    end if

    dt = df1 + df2 + df3 + df4
    wfac = 1.0_dp + dw2 + dw4 + dw6 + dw8
end subroutine bogaert_asymptotic_terms

!> Batched SIMD evaluation for an arbitrary list of left half-node indices
!> `idx_list(1:n_loc)` in 1..npts/2 (used by CAF per-image partitions).
subroutine bogaert_compute_indices(npts, n_loc, idx_list, x_loc, w_loc)
    integer, intent(in) :: npts, n_loc
    integer, intent(in) :: idx_list(n_loc)
    real(dp), intent(out) :: x_loc(n_loc), w_loc(n_loc)
    integer :: m_half, m_split, pos, i
    real(dp) :: v, v2, inv_pi, z, dz, inv_j1_sq, a, d, dt, t, wfac, xi, p, pp, dx
    real(dp), allocatable :: z_arr(:), dz_arr(:), invj1_arr(:), frac_buf(:), s_buf(:), c_buf(:)
    real(dp), allocatable :: t_arr(:), wfac_arr(:)

    m_half = npts / 2
    m_split = m_half / 2
    v = 1.0_dp / (real(npts, dp) + 0.5_dp)
    v2 = v * v
    inv_pi = 1.0_dp / pi

    allocate (z_arr(n_loc), dz_arr(n_loc), invj1_arr(n_loc), frac_buf(n_loc), s_buf(n_loc), c_buf(n_loc))
    allocate (t_arr(n_loc), wfac_arr(n_loc))

    do pos = 1, n_loc
        i = idx_list(pos)
        call bessel_j0_and_weight(i, z, dz, inv_j1_sq)
        z_arr(pos) = z
        dz_arr(pos) = dz
        invj1_arr(pos) = inv_j1_sq
        if (i <= m_split) then
            frac_buf(pos) = (z * v) * inv_pi
        else
            frac_buf(pos) = (0.5_dp * real(npts - 2 * i + 1, dp) - dz * inv_pi) * v
        end if
    end do

    call sincospi_certified_slice(frac_buf, s_buf, c_buf)

    do pos = 1, n_loc
        i = idx_list(pos)
        z = z_arr(pos)
        a = z * v
        if (a <= 0.5_dp) then
            d = cot_minus_inv_small(a)
        else if (i <= m_split) then
            d = c_buf(pos) / s_buf(pos) - 1.0_dp / a
        else
            d = s_buf(pos) / c_buf(pos) - 1.0_dp / a
        end if
        call bogaert_asymptotic_terms(npts, v, v2, z, d, dt, wfac)
        t = a + dt
        t_arr(pos) = t
        if (i <= m_split) then
            frac_buf(pos) = t * inv_pi
        else
            frac_buf(pos) = (0.5_dp * real(npts - 2 * i + 1, dp) - dz_arr(pos) * inv_pi) * v - dt * inv_pi
        end if
        wfac_arr(pos) = wfac
    end do

    call sincospi_certified_slice(frac_buf, s_buf, c_buf)

    if (npts >= 32) then
        do pos = 1, n_loc
            i = idx_list(pos)
            if (i <= m_split) then
                x_loc(pos) = -c_buf(pos)
                w_loc(pos) = (2.0_dp * v2 * invj1_arr(pos)) * (s_buf(pos) / t_arr(pos)) * wfac_arr(pos)
            else
                x_loc(pos) = -s_buf(pos)
                w_loc(pos) = (2.0_dp * v2 * invj1_arr(pos)) * (c_buf(pos) / t_arr(pos)) * wfac_arr(pos)
            end if
        end do
    else
        do pos = 1, n_loc
            i = idx_list(pos)
            xi = merge(-c_buf(pos), -s_buf(pos), i <= m_split)
            call legendre_p_pp(npts, xi, p, pp)
            dx = -p / pp
            xi = xi + dx
            call legendre_p_pp(npts, xi, p, pp)
            x_loc(pos) = xi
            w_loc(pos) = 2.0_dp / (((1.0_dp - xi) * (1.0_dp + xi)) * (pp * pp))
        end do
    end if

    deallocate (z_arr, dz_arr, invj1_arr, frac_buf, s_buf, c_buf, t_arr, wfac_arr)
end subroutine bogaert_compute_indices

pure subroutine legendre_p_pp(n, x, p, pp)
    integer, intent(in) :: n
    real(dp), intent(in) :: x
    real(dp), intent(out) :: p, pp
    real(dp) :: pm1, pk
    integer :: k

    if (n == 0) then
        p = 1.0_dp
        pp = 0.0_dp
        return
    end if
    pm1 = 1.0_dp
    p = x
    do k = 1, n - 1
        pk = ((2 * k + 1) * x * p - k * pm1) / real(k + 1, dp)
        pm1 = p
        p = pk
    end do
    ! Exact Legendre derivative identity (no separate Pp recurrence)
    pp = real(n, dp) * (pm1 - x * p) / (1.0_dp - x * x)
end subroutine legendre_p_pp

end module gjp_bogaert
