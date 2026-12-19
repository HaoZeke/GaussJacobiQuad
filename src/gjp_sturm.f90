! BEGIN_HEADER
! -----------------------------------------------------------------------------
! Gauss-Jacobi Quadrature Implementation
! Authors: Rohit Goswami <rgoswami[at]ieee.org>
! Source: GaussJacobiQuad Library
! License: MIT
! GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
! -----------------------------------------------------------------------------
! END_HEADER
!> Golub-Welsch via Sturm bisection + safeguarded Rayleigh Quotient Iteration
!> (RQI) on the Jacobi tridiagonal matrix.
!>
!> Unlike sequential imtqlx (one long QL path), each eigenvalue index k is an
!> independent scalar search (Sturm count) accelerated to cubic convergence by
!> bracketed RQI, which simultaneously produces the converged eigenvector for
!> the first-component weight formula.
!>
!> References: Parlett, The Symmetric Eigenvalue Problem; Golub-Welsch 1969.
module gjp_sturm
use gjp_types, only: dp, gjp_sparse_matrix
use gjp_common, only: jacobi_matrix
use gjp_rec, only: caf_root_owner, caf_owns_index, gjp_mu0_times_qsq
use rgsafemath, only: blue_norm2
implicit none

private
public :: gauss_jacobi_sturm, gauss_jacobi_sturm_caf

contains

!> Serial: all eigenvalues of Jacobi T by Sturm+RQI, weights from converged vector.
subroutine gauss_jacobi_sturm(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    real(dp) :: a(npts), b(max(1, npts - 1)), b2(max(1, npts - 1))
    real(dp) :: lo, hi, lo_cur, q1
    type(gjp_sparse_matrix) :: jm
    integer :: k

    if (npts == 1) then
        x(1) = (beta - alpha) / ((1.0_dp + alpha) + (1.0_dp + beta))
        wts(1) = sturm_weight(alpha, beta, 1.0_dp)
        return
    end if

    jm = jacobi_matrix(npts, alpha, beta)
    a = jm%diagonal(1:npts)

    b(1:npts - 1) = jm%off_diagonal(1:npts - 1)
    b2(1:npts - 1) = b(1:npts - 1) * b(1:npts - 1)

    call gershgorin_bounds(npts, a, b, lo, hi)
    lo_cur = lo
    do k = 1, npts
        call sturm_rqi_kth(npts, a, b, b2, k, lo_cur, hi, x(k), q1)
        wts(k) = sturm_weight(alpha, beta, q1)
        ! Strict eigenvalue monotonicity tightens the lower bracket for k + 1.
        lo_cur = x(k)
    end do
end subroutine gauss_jacobi_sturm

!> CAF: eigenvalue indices partitioned across images; gather nodes/weights.
subroutine gauss_jacobi_sturm_caf(npts, alpha, beta, x, wts)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    real(dp) :: a(npts), b(max(1, npts - 1)), b2(max(1, npts - 1))
    real(dp) :: lo, hi, q1
    real(dp), allocatable :: x_c(:) [:], w_c(:) [:]
    type(gjp_sparse_matrix) :: jm
    integer :: k, me, nimg, img

    if (npts == 1) then
        x(1) = (beta - alpha) / ((1.0_dp + alpha) + (1.0_dp + beta))
        wts(1) = sturm_weight(alpha, beta, 1.0_dp)
        return
    end if

    me = this_image()
    nimg = num_images()
    jm = jacobi_matrix(npts, alpha, beta)
    a = jm%diagonal(1:npts)

    b(1:npts - 1) = jm%off_diagonal(1:npts - 1)
    b2(1:npts - 1) = b(1:npts - 1) * b(1:npts - 1)
    call gershgorin_bounds(npts, a, b, lo, hi)

    allocate (x_c(npts) [*], w_c(npts) [*])
    x_c = 0.0_dp
    w_c = 0.0_dp

    do k = 1, npts
        if (.not. caf_owns_index(k, me, nimg)) cycle
        call sturm_rqi_kth(npts, a, b, b2, k, lo, hi, x_c(k), q1)
        w_c(k) = sturm_weight(alpha, beta, q1)
    end do
    sync all

    if (me == 1) then
        do k = 1, npts
            img = caf_root_owner(k, nimg)
            if (img == 1) then
                x(k) = x_c(k)
                wts(k) = w_c(k)
            else
                x(k) = x_c(k) [img]
                wts(k) = w_c(k) [img]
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
end subroutine gauss_jacobi_sturm_caf

subroutine gershgorin_bounds(n, a, b, lo, hi)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n), b(*)
    real(dp), intent(out) :: lo, hi
    integer :: i
    real(dp) :: rad, left, right, scale, pad

    lo = a(1)
    hi = a(1)
    scale = abs(a(1))
    do i = 1, n
        rad = 0.0_dp
        scale = max(scale, abs(a(i)))
        if (i > 1) then
            rad = rad + abs(b(i - 1))
            scale = max(scale, abs(b(i - 1)))
        end if
        if (i < n) then
            rad = rad + abs(b(i))
            scale = max(scale, abs(b(i)))
        end if
        left = a(i) - rad
        right = a(i) + rad
        if (left < lo) lo = left
        if (right > hi) hi = right
    end do
    ! Pad by a few ulps of the entries. An absolute 1e-3 pad widens a
    ! 1/sqrt(alpha) spectrum (about 1e-40 at alpha = 1e80) up to 1e-3.
    pad = 32.0_dp * epsilon(1.0_dp) * max(scale, tiny(1.0_dp))
    lo = lo - pad
    hi = hi + pad
end subroutine gershgorin_bounds

!> Number of eigenvalues of tridiag(a, b) strictly < lambda using precomputed b^2.
pure integer function sturm_count(n, a, b2, lambda) result(cnt)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n), b2(*), lambda
    integer :: i
    real(dp) :: d, eps, bmax

    bmax = 0.0_dp
    do i = 1, n - 1
        bmax = max(bmax, b2(i))
    end do
    ! Pivot floor tracks |lambda| and the off-diagonal scale. An absolute
    ! 1e-19 floor replaces a 1e-40 pivot and wipes the sign count.
    eps = epsilon(1.0_dp) * 1.0e-3_dp * max(abs(lambda), max(maxval(abs(a)), sqrt(bmax)))
    if (eps == 0.0_dp) eps = tiny(1.0_dp)
    cnt = 0
    d = a(1) - lambda
    if (d < 0.0_dp) cnt = 1
    if (abs(d) < eps) d = sign(eps, d)
    if (d == 0.0_dp) d = eps
    do i = 2, n
        d = (a(i) - lambda) - b2(i - 1) / d
        if (d < 0.0_dp) cnt = cnt + 1
        if (abs(d) < eps) d = sign(eps, d)
        if (d == 0.0_dp) d = eps
    end do
end function sturm_count

!> Locate k-th smallest eigenvalue and first eigenvector component q1 via
!> Sturm bisection to isolate the root followed by safeguarded Rayleigh
!> Quotient Iteration (cubic convergence, fusing the inverse iteration).
subroutine sturm_rqi_kth(n, a, b, b2, k, lo0, hi0, lam, q1)
    integer, intent(in) :: n, k
    real(dp), intent(in) :: a(n), b(*), b2(*), lo0, hi0
    real(dp), intent(out) :: lam, q1

    real(dp) :: lo, hi, mid, tol, coarse_tol, lam_try, delta, nrm
    real(dp) :: xv(n), yv(n), inv_sq
    integer :: it, cnt, i, rqi_it

    lo = lo0
    hi = hi0
    tol = 16.0_dp * epsilon(1.0_dp) * max(abs(lo0), abs(hi0))
    if (tol == 0.0_dp) tol = tiny(1.0_dp)
    coarse_tol = 1.0e-3_dp * max(abs(lo0), abs(hi0))
    if (coarse_tol == 0.0_dp) coarse_tol = tol

    ! Phase 1: Sturm bisection until bracket isolates eigenvalue k within coarse_tol.
    do it = 1, 60
        mid = 0.5_dp * (lo + hi)
        if (abs(hi - lo) <= tol) exit
        cnt = sturm_count(n, a, b2, mid)
        if (cnt >= k) then
            hi = mid
        else
            lo = mid
        end if
        if (abs(hi - lo) <= coarse_tol) then
            if (sturm_count(n, a, b2, lo) == k - 1 .and. sturm_count(n, a, b2, hi) == k) exit
        end if
    end do

    lam = 0.5_dp * (lo + hi)

    ! Deterministic alternating unit starting vector (broad spectral overlap).
    inv_sq = 1.0_dp / sqrt(real(n, dp))
    do i = 1, n
        xv(i) = merge(inv_sq, -inv_sq, mod(i, 2) == 1)
    end do

    ! Phase 2: Safeguarded Rayleigh Quotient Iteration inside proven bracket (lo, hi).
    do rqi_it = 1, 12
        call tridiag_solve_piv(n, a, b, lam, xv, yv)
        nrm = blue_norm2(yv)
        if (nrm == 0.0_dp) exit
        yv = yv / nrm
        delta = dot_product(xv, yv) / nrm
        xv = yv

        if (abs(delta) <= 4.0_dp * epsilon(1.0_dp) * max(abs(lam), tol) .and. rqi_it >= 2) then
            lam_try = lam + delta
            if (lam_try >= lo .and. lam_try <= hi) lam = lam_try
            exit
        end if

        lam_try = lam + delta
        if (lam_try > lo .and. lam_try < hi) then
            cnt = sturm_count(n, a, b2, lam_try)
            if (cnt >= k) then
                hi = lam_try
            else
                lo = lam_try
            end if
            lam = lam_try
        else
            ! Bisect if RQI tries to escape the proven Sturm bracket.
            mid = 0.5_dp * (lo + hi)
            cnt = sturm_count(n, a, b2, mid)
            if (cnt >= k) then
                hi = mid
            else
                lo = mid
            end if
            lam = 0.5_dp * (lo + hi)
        end if
        if (abs(hi - lo) <= tol) exit
    end do

    ! Final inverse-iteration polish at converged eigenvalue for 53-bit q1.
    do rqi_it = 1, 2
        call tridiag_solve_piv(n, a, b, lam, xv, yv)
        nrm = blue_norm2(yv)
        if (nrm == 0.0_dp) then
            q1 = 0.0_dp
            return
        end if
        xv = yv / nrm
    end do
    q1 = abs(xv(1))
end subroutine sturm_rqi_kth

!> Solve symmetric tridiagonal (T - lambda*I) y = x using Gaussian elimination
!> with partial pivoting (backward-stable even when a(i) - lambda == 0).
subroutine tridiag_solve_piv(n, a, b, lambda, x, y)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n), b(*), lambda, x(n)
    real(dp), intent(out) :: y(n)
    real(dp) :: d(n), u1(n), u2(n), rhs(n)
    real(dp) :: eps, mult, t1, t2, t3, piv, bscale
    integer :: i

    bscale = 0.0_dp
    do i = 1, n - 1
        bscale = max(bscale, abs(b(i)))
    end do
    ! Floor at the entry scale. A unit floor exceeds a 1e-40 matrix, and a
    ! floor of tiny overflows b/pivot at a zero eigenvalue of an O(1) matrix
    ! (Legendre n = 3).
    eps = epsilon(1.0_dp) * max(maxval(abs(a)) + abs(lambda), bscale)
    if (eps == 0.0_dp) eps = tiny(1.0_dp)
    do i = 1, n
        d(i) = a(i) - lambda
        rhs(i) = x(i)
    end do
    do i = 1, n - 1
        u1(i) = b(i)
        u2(i) = 0.0_dp
    end do
    u1(n) = 0.0_dp
    u2(n) = 0.0_dp

    ! Forward elimination with row-swapping partial pivoting.
    do i = 1, n - 1
        if (abs(d(i)) >= abs(b(i))) then
            if (abs(d(i)) < eps) d(i) = sign(eps, d(i))
            if (d(i) == 0.0_dp) d(i) = eps
            mult = b(i) / d(i)
            d(i + 1) = d(i + 1) - mult * u1(i)
            if (i < n - 1) u1(i + 1) = u1(i + 1) - mult * u2(i)
            rhs(i + 1) = rhs(i + 1) - mult * rhs(i)
        else
            ! Swap rows i and i+1
            piv = b(i)
            if (abs(piv) < eps) piv = sign(eps, piv)
            if (piv == 0.0_dp) piv = eps
            mult = d(i) / piv
            t1 = d(i + 1)
            t2 = u1(i)
            d(i) = piv
            u1(i) = t1
            if (i < n - 1) then
                t3 = u1(i + 1)
                u2(i) = t3
                u1(i + 1) = -mult * t3
            end if
            d(i + 1) = t2 - mult * t1
            t1 = rhs(i)
            rhs(i) = rhs(i + 1)
            rhs(i + 1) = t1 - mult * rhs(i)
        end if
    end do

    if (abs(d(n)) < eps) d(n) = sign(eps, d(n))
    if (d(n) == 0.0_dp) d(n) = eps

    ! Back substitution.
    y(n) = rhs(n) / d(n)
    if (n >= 2) then
        y(n - 1) = (rhs(n - 1) - u1(n - 1) * y(n)) / d(n - 1)
    end if
    do i = n - 2, 1, -1
        y(i) = (rhs(i) - u1(i) * y(i + 1) - u2(i) * y(i + 2)) / d(i)
    end do
end subroutine tridiag_solve_piv

!> Golub-Welsch weight mu0*q1^2. mu0 = 2^(alpha+beta+1)
!> * Gamma(alpha+1)*Gamma(beta+1)/Gamma(alpha+beta+2) is evaluated in log
!> space with q1^2 folded in, so alpha+beta >= 1023 or extreme mu0/q1
!> scaling does not overflow an intermediate power of two.
pure real(dp) function sturm_weight(alpha, beta, q1) result(w)
    real(dp), intent(in) :: alpha, beta, q1

    w = gjp_mu0_times_qsq(alpha, beta, q1)
end function sturm_weight

end module gjp_sturm
