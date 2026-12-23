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
!! @details Every node is found on its own. It starts from an asymptotic value,
!! takes Halley steps on the three-term recurrence in binary64, 64 nodes at a
!! time, and is finished by gjp_refine, which certifies its number and gives the
!! weight. The cost is O(n**2).
!!
!! The asymptotic values are meant for parameters that are small against n. A
!! node that the refinement refuses, because its estimate led to another zero
!! or overflowed, sends the whole rule to gauss_jacobi_gst.
!!
!! DOI: 10.1137/120889873; docs/refs.bib key haleFastAccurateComputation2013
!!
!! Coarray Fortran: `gauss_jacobi_rec_caf` deals the nodes out to the images in
!! turn and shares them with a collective sum.
module gjp_rec
use gjp_types, only: dp
use gjp_constants, only: pi
use gjp_dd, only: dd_t, dd
use gjp_images, only: caf_root_owner, caf_owns_index
use gjp_refine, only: refine_t, refine_setup, refine_node, complete_rule
implicit none

private
public :: gauss_jacobi_rec, gauss_jacobi_rec_caf, rec_estimates
public :: caf_root_owner, caf_owns_index

integer, parameter :: rec_tile = 64

contains

!> Returns ascending Gauss-Jacobi nodes and weights on [-1, 1] (serial).
!>
!> @param[in] npts Number of nodes. Must be positive.
!> @param[in] alpha Exponent of 1-x, above -1.
!> @param[in] beta Exponent of 1+x, above -1.
!> @param[out] x Nodes, ascending.
!> @param[out] wts Weights.
!> @param[out] ierr 0, or 7 for the cases gauss_jacobi_gst refuses. Without it
!>             those stop the program.
subroutine gauss_jacobi_rec(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    call rec_rule(npts, alpha, beta, 1, 1, x, wts, ierr)
end subroutine gauss_jacobi_rec

!> The same rule with the nodes divided between the images.
subroutine gauss_jacobi_rec_caf(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    call rec_rule(npts, alpha, beta, this_image(), num_images(), x, wts, ierr)
end subroutine gauss_jacobi_rec_caf

!> The share of image me, and the exchange with the others.
subroutine rec_rule(npts, alpha, beta, me, nimg, x, wts, ierr)
    integer, intent(in) :: npts, me, nimg
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    type(refine_t) :: rule
    type(dd_t) :: at
    integer, allocatable :: node(:)
    real(dp), allocatable :: est(:)
    real(dp) :: w
    integer :: first, j, e
    logical :: ok

    x = 0.0_dp
    wts = 0.0_dp
    first = merge(npts / 2 + 1, 1, alpha == beta)
    ok = npts > 1
    if (ok) call refine_setup(npts, alpha, beta, rule, ok)
    if (ok) then
        node = [(j, j=first + me - 1, npts, nimg)]
        allocate (est(size(node)))
        call rec_estimates(npts, alpha, beta, node, est)
        do j = 1, size(node)
            at = dd(est(j))
            call refine_node(rule, node(j), at, w, e, ok)
            if (.not. ok) exit
            x(node(j)) = at%hi
            wts(node(j)) = scale(w, e)
        end do
    end if
    call complete_rule(npts, alpha, beta, first, nimg, ok, x, wts, ierr)
end subroutine rec_rule

!> Binary64 estimates of the given nodes, whose numbers must ascend.
!>
!> Each half of the rule is computed from its own end, which keeps the
!> recurrence away from the cancellation at the other one.
subroutine rec_estimates(npts, alpha, beta, node, x)
    integer, intent(in) :: npts, node(:)
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(size(node))
    integer :: left
    left = count(node <= npts / 2)
    call halley_zeros(npts, beta, alpha, node(:left), x(:left))
    x(:left) = -x(:left)
    call halley_zeros(npts, alpha, beta, npts + 1 - node(left + 1:), x(left + 1:))
    if (alpha == beta .and. mod(npts, 2) == 1) then
        where (node == npts / 2 + 1) x = 0.0_dp
    end if
end subroutine rec_estimates

!> Zeros of P_n, numbered by rank from +1.
subroutine halley_zeros(npts, alpha, beta, rank, x)
    integer, intent(in) :: npts, rank(:)
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(size(rank))
    integer, parameter :: max_iter = 10
    real(dp), allocatable :: c_b(:), c_c(:), c_d(:)
    real(dp) :: xt(rec_tile), p(rec_tile), pp(rec_tile)
    real(dp) :: lam, om, r, denom, dx, moved, largest
    integer :: i, j, j0, nt, it

    if (size(rank) == 0) return
    allocate (c_b(npts - 1), c_c(npts - 1), c_d(npts - 1))
    call precompute_jacobi_coeffs(npts, alpha, beta, c_b, c_c, c_d)
    do i = 1, size(rank)
        x(i) = cos(start_angle(npts, alpha, beta, rank(i)))
    end do

    lam = real(npts, dp) * (real(npts, dp) + alpha + beta + 1.0_dp)
    do j0 = 1, size(rank), rec_tile
        nt = min(rec_tile, size(rank) - j0 + 1)
        xt(1:nt) = x(j0:j0 + nt - 1)
        do it = 1, max_iter
            call eval_jacobi_tile(nt, xt(1:nt), npts, alpha, beta, c_b, c_c, c_d, p(1:nt), pp(1:nt))
            largest = 0.0_dp
            do j = 1, nt
                om = (1.0_dp - xt(j)) * (1.0_dp + xt(j))
                r = p(j) / pp(j)
                denom = 1.0_dp - 0.5_dp * r * ((alpha - beta) + (alpha + beta + 2.0_dp) * xt(j)) / om
                if (denom > 0.25_dp .and. denom < 4.0_dp) r = r / denom
                dx = -sign(min(abs(r), 0.25_dp), r)
                if (abs(xt(j) + dx) >= 1.0_dp) dx = 0.5_dp * (sign(1.0_dp, dx) - xt(j))
                xt(j) = xt(j) + dx
                ! Square of the step over the local distance of the zeros. The
                ! error left behind is about its 3/2 power.
                moved = lam * dx * dx / om
                ! The refinement takes the zero next to an end with a negative
                ! exponent from a series.
                if (rank(j0 + j - 1) == 1 .and. alpha < 0.0_dp) moved = 0.0_dp
                largest = max(largest, moved)
            end do
            if (largest <= 1.0e-8_dp) exit
        end do
        x(j0:j0 + nt - 1) = xt(1:nt)
    end do
end subroutine halley_zeros

!> arccos of the zero with the given rank: Gatteschi's expansion, or a Bessel
!> zero where its correction is not small.
pure real(dp) function start_angle(npts, alpha, beta, rank) result(theta)
    integer, intent(in) :: npts, rank
    real(dp), intent(in) :: alpha, beta
    real(dp) :: inv, base, tn, delta
    inv = 1.0_dp / (2.0_dp * real(npts, dp) + alpha + beta + 1.0_dp)
    base = (2.0_dp * real(rank, dp) + alpha - 0.5_dp) * pi * inv
    tn = tan(0.5_dp * base)
    delta = inv * inv * ((0.25_dp - alpha * alpha) / tn - (0.25_dp - beta * beta) * tn)
    theta = base + delta
    if (abs(delta) > 0.4_dp * base .or. theta <= 0.05_dp * base .or. &
        theta >= pi - 0.05_dp * (pi - base)) then
        theta = base
        if (rank <= 4 .and. alpha > 1.0_dp) then
            theta = 2.0_dp * inv * (rec_bessel_j1(alpha) + real(rank - 1, dp) * pi)
        end if
        theta = min(pi - 1.0e-6_dp, max(1.0e-6_dp, theta))
    end if
end function start_angle

!> First positive zero j_{nu,1} of J_nu for nu > 1: DLMF 10.21.40, and below 2 a
!> linear fit of its ratio to sqrt(nu + 1).
pure real(dp) function rec_bessel_j1(nu) result(j1)
    real(dp), intent(in) :: nu
    real(dp) :: cbrt, inv, inv3, inv5
    if (nu <= 2.0_dp) then
        j1 = sqrt(nu + 1.0_dp) * (2.4048255576957728_dp + 0.42_dp * nu)
    else
        cbrt = nu**(1.0_dp / 3.0_dp)
        inv = 1.0_dp / cbrt
        inv3 = inv * inv * inv
        inv5 = inv3 * inv * inv
        j1 = nu + 1.8557570814892385_dp * cbrt + 1.0331503036492368_dp * inv &
             - 0.0039740570689507454_dp * inv3 - 0.090762742004126111_dp * inv5
    end if
end function rec_bessel_j1

!> Precompute three-term Jacobi recurrence coefficients once for k = 1..npts-1:
!>   P_{k+1}(x) = (c_b(k) + c_c(k)*x) * P_k(x) - c_d(k) * P_{k-1}(x)
pure subroutine precompute_jacobi_coeffs(npts, alpha, beta, c_b, c_c, c_d)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: c_b(npts - 1), c_c(npts - 1), c_d(npts - 1)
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
    real(dp), intent(in) :: c_b(npts - 1), c_c(npts - 1), c_d(npts - 1)
    real(dp), intent(out) :: P(nt), Pp(nt)
    real(dp) :: Pm1(nt), Pa1(nt)
    real(dp) :: rn, ab, amb, two_n_ab, na_nb2, cb, cc, cd, c0, c1
    integer :: k, j

    ab = alpha + beta
    amb = alpha - beta
    c0 = 0.5_dp * amb
    c1 = 0.5_dp * ((1.0_dp + alpha) + (1.0_dp + beta))

    do j = 1, nt
        Pm1(j) = 1.0_dp
        P(j) = c0 + c1 * x(j)
    end do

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

end module gjp_rec
