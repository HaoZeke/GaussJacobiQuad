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
!> the first-component weight formula. Two Sturm counts at the end certify that
!> the eigenvalue is number k.
!>
!> References: Parlett, The Symmetric Eigenvalue Problem; Golub-Welsch 1969.
module gjp_sturm
use gjp_types, only: dp, gjp_sparse_matrix, GJP_ERR_BOUNDS
use gjp_common, only: jacobi_matrix, golub_welsch_weights
use gjp_images, only: caf_share
use rgsafemath, only: blue_norm2
implicit none

private
public :: gauss_jacobi_sturm, gauss_jacobi_sturm_caf

contains

!> Serial: all eigenvalues of Jacobi T by Sturm+RQI, weights from converged vector.
!>
!> @param[out] ierr 0, or 7 when an eigenvalue does not converge or the zeroth
!>             moment is above 2**(2**30). Without it those cases stop the program.
subroutine gauss_jacobi_sturm(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    call sturm_rule(npts, alpha, beta, 1, 1, x, wts, ierr)
end subroutine gauss_jacobi_sturm

!> CAF: eigenvalue indices partitioned across images.
subroutine gauss_jacobi_sturm_caf(npts, alpha, beta, x, wts, ierr)
    integer, intent(in) :: npts
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    call sturm_rule(npts, alpha, beta, this_image(), num_images(), x, wts, ierr)
end subroutine gauss_jacobi_sturm_caf

!> The eigenvalues of image me, and the exchange with the others.
subroutine sturm_rule(npts, alpha, beta, me, nimg, x, wts, ierr)
    integer, intent(in) :: npts, me, nimg
    real(dp), intent(in) :: alpha, beta
    real(dp), intent(out) :: x(npts), wts(npts)
    integer, intent(out), optional :: ierr
    type(gjp_sparse_matrix) :: jm
    real(dp) :: b(npts), b2(npts), q1(npts), lo, hi, norm
    integer :: k
    logical :: ok

    jm = jacobi_matrix(npts, alpha, beta)
    b(1:npts - 1) = jm%off_diagonal
    b(npts) = 0.0_dp
    b2 = b * b
    call gershgorin_bounds(npts, jm%diagonal, b, lo, hi)
    norm = max(abs(lo), abs(hi))

    x = 0.0_dp
    q1 = 0.0_dp
    ok = .true.
    if (npts == 1) then
        x(1) = jm%diagonal(1)
        q1(1) = 1.0_dp
    else
        do k = me, npts, nimg
            call sturm_rqi_kth(npts, jm%diagonal, b, b2, k, norm, lo, hi, x(k), q1(k), ok)
            if (.not. ok) exit
            ! Strict eigenvalue monotonicity tightens the lower bracket for the next one.
            lo = x(k)
        end do
        if (nimg > 1) call caf_share(npts, x, q1, ok)
    end if
    if (ok) call golub_welsch_weights(alpha, beta, q1, wts, ok)
    if (present(ierr)) then
        ierr = merge(0, int(GJP_ERR_BOUNDS), ok)
    else if (.not. ok) then
        error stop "sturm: an eigenvalue did not converge or the zeroth moment overflows"
    end if
end subroutine sturm_rule

subroutine gershgorin_bounds(n, a, b, lo, hi)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n), b(n)
    real(dp), intent(out) :: lo, hi
    real(dp) :: rad(n), pad

    ! b(n) is zero, so cshift puts a zero before the first row.
    rad = b + cshift(b, -1)
    lo = minval(a - rad)
    hi = maxval(a + rad)
    ! Pad by a few ulps of the entries. An absolute 1e-3 pad widens a
    ! 1/sqrt(alpha) spectrum (about 1e-40 at alpha = 1e80) up to 1e-3.
    pad = 32.0_dp * epsilon(1.0_dp) * max(maxval(abs(a)), maxval(rad), tiny(1.0_dp))
    lo = lo - pad
    hi = hi + pad
end subroutine gershgorin_bounds

!> Number of eigenvalues of tridiag(a, b) strictly < lambda using precomputed b^2.
!>
!> A pivot below eps * norm / 1000 is replaced by that value: a fixed floor would
!> replace every pivot of a matrix with entries of 1e-40.
pure integer function sturm_count(n, a, b2, norm, lambda) result(cnt)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n), b2(n), norm, lambda
    integer :: i
    real(dp) :: d, floor

    floor = max(epsilon(1.0_dp) * 1.0e-3_dp * norm, tiny(1.0_dp))
    cnt = 0
    d = a(1) - lambda
    if (d < 0.0_dp) cnt = 1
    do i = 2, n
        if (abs(d) < floor) d = sign(floor, d)
        d = (a(i) - lambda) - b2(i - 1) / d
        if (d < 0.0_dp) cnt = cnt + 1
    end do
end function sturm_count

!> Locate k-th smallest eigenvalue and first eigenvector component q1 via
!> Sturm bisection to isolate the root followed by safeguarded Rayleigh
!> Quotient Iteration (cubic convergence, fusing the inverse iteration).
!>
!> 1/|y| for the solution y of (T - lam) y = x with a unit vector x bounds the
!> distance from lam to the nearest eigenvalue. Once that is down at the rounding
!> error of the matrix, Rayleigh corrections go on until they stop to halve:
!> an eigenvalue that is small against the norm gains digits that way.
subroutine sturm_rqi_kth(n, a, b, b2, k, norm, lo0, hi0, lam, q1, ok)
    integer, intent(in) :: n, k
    real(dp), intent(in) :: a(n), b(n), b2(n), norm, lo0, hi0
    real(dp), intent(out) :: lam, q1
    logical, intent(out) :: ok

    integer, parameter :: max_bisect = 60, max_iter = 200
    real(dp), parameter :: eps = epsilon(1.0_dp)
    real(dp) :: lo, hi, noise, lam_try, delta, last, nrm
    real(dp) :: xv(n), yv(n)
    integer :: it

    lo = lo0
    hi = hi0
    noise = 16.0_dp * eps * norm

    ! Phase 1: Sturm bisection until bracket isolates eigenvalue k within norm / 1000.
    do it = 1, max_bisect
        if (hi - lo <= noise) exit
        lam = 0.5_dp * (lo + hi)
        if (sturm_count(n, a, b2, norm, lam) >= k) then
            hi = lam
        else
            lo = lam
        end if
        if (hi - lo <= 1.0e-3_dp * norm) then
            if (sturm_count(n, a, b2, norm, lo) == k - 1 .and. &
                sturm_count(n, a, b2, norm, hi) == k) exit
        end if
    end do

    ! Phase 2: Safeguarded Rayleigh Quotient Iteration inside proven bracket (lo, hi).
    ok = .false.
    lam = 0.5_dp * (lo + hi)
    call start_vector(xv)
    last = huge(last)
    do it = 1, max_iter
        call tridiag_solve_piv(n, a, b, norm, lam, xv, yv)
        nrm = blue_norm2(yv)
        if (.not. nrm > 0.0_dp) return
        yv = yv / nrm
        delta = dot_product(xv, yv) / nrm
        xv = yv
        lam_try = lam + delta

        if (1.0_dp / nrm <= noise) then
            lam = min(max(lam_try, lo), hi)
            if (abs(delta) > eps * abs(lam) .and. abs(delta) < 0.5_dp * last) then
                last = abs(delta)
                cycle
            end if
            if (sturm_count(n, a, b2, norm, lam + 2.0_dp * noise) < k) then
                lo = lam + 2.0_dp * noise
            else if (sturm_count(n, a, b2, norm, lam - 2.0_dp * noise) >= k) then
                hi = lam - 2.0_dp * noise
            else
                ok = .true.
                exit
            end if
            ! A neighbour just outside the bracket. Start again without its vector.
            lam = 0.5_dp * (lo + hi)
            call start_vector(xv)
            last = huge(last)
            cycle
        end if

        ! Bisect if RQI tries to escape the proven Sturm bracket.
        if (.not. (lam_try > lo .and. lam_try < hi)) then
            lam = 0.5_dp * (lo + hi)
            if (sturm_count(n, a, b2, norm, lam) >= k) then
                hi = lam
            else
                lo = lam
            end if
            lam = 0.5_dp * (lo + hi)
        else
            lam = lam_try
            if (sturm_count(n, a, b2, norm, lam) >= k) then
                hi = lam
            else
                lo = lam
            end if
        end if
    end do
    if (.not. ok) return

    ! Final inverse-iteration polish at converged eigenvalue for 53-bit q1.
    call tridiag_solve_piv(n, a, b, norm, lam, xv, yv)
    q1 = abs(yv(1)) / blue_norm2(yv)

contains

    !> Deterministic alternating unit starting vector (broad spectral overlap).
    pure subroutine start_vector(v)
        real(dp), intent(out) :: v(n)
        v(1 :: 2) = 1.0_dp / sqrt(real(n, dp))
        v(2 :: 2) = -v(1)
    end subroutine start_vector

end subroutine sturm_rqi_kth

!> Solve symmetric tridiagonal (T - lambda*I) y = x using Gaussian elimination
!> with partial pivoting (backward-stable even when a(i) - lambda == 0).
subroutine tridiag_solve_piv(n, a, b, norm, lambda, x, y)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n), b(n), norm, lambda, x(n)
    real(dp), intent(out) :: y(n)
    real(dp) :: d(n), u1(n), u2(n), rhs(n)
    real(dp) :: eps, mult, t1, t2, t3, piv
    integer :: i

    ! Floor at the entry scale. A unit floor exceeds a 1e-40 matrix, and a
    ! floor of tiny overflows b/pivot at a zero eigenvalue of an O(1) matrix
    ! (Legendre n = 3).
    eps = max(epsilon(1.0_dp) * norm, tiny(1.0_dp))
    d = a - lambda
    rhs = x
    u1 = b
    u2 = 0.0_dp

    ! Forward elimination with row-swapping partial pivoting.
    do i = 1, n - 1
        if (abs(d(i)) >= abs(b(i))) then
            if (abs(d(i)) < eps) d(i) = sign(eps, d(i))
            mult = b(i) / d(i)
            d(i + 1) = d(i + 1) - mult * u1(i)
            rhs(i + 1) = rhs(i + 1) - mult * rhs(i)
        else
            ! Swap rows i and i+1
            piv = b(i)
            if (abs(piv) < eps) piv = sign(eps, piv)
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

    ! Back substitution.
    y(n) = rhs(n) / d(n)
    if (n >= 2) then
        y(n - 1) = (rhs(n - 1) - u1(n - 1) * y(n)) / d(n - 1)
    end if
    do i = n - 2, 1, -1
        y(i) = (rhs(i) - u1(i) * y(i + 1) - u2(i) * y(i + 2)) / d(i)
    end do
end subroutine tridiag_solve_piv

end module gjp_sturm
