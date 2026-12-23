// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
/* In-repo C consumer: drives shipped gauss_jacobi_rule_c vs algo665 reference. */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "GaussJacobiQuadCInterp.h"
#include "GaussJacobiQuadDLPack.h"

static int check_case(int n, double alpha, double beta, const char *method, double tol) {
    double *x, *w, *xref, *wref;
    int i, st;
    double max_dx = 0.0, max_dw = 0.0, wsum = 0.0;

    x = (double *)malloc((size_t)n * sizeof(double));
    w = (double *)malloc((size_t)n * sizeof(double));
    xref = (double *)malloc((size_t)n * sizeof(double));
    wref = (double *)malloc((size_t)n * sizeof(double));
    if (!x || !w || !xref || !wref) {
        fprintf(stderr, "malloc failed\n");
        return 1;
    }

    st = gauss_jacobi_rule_c(n, alpha, beta, xref, wref, "algo665");
    if (st != GJP_OK) {
        fprintf(stderr, "ref algo665 failed: %s\n", gjp_status_string(st));
        return 1;
    }
    st = gauss_jacobi_rule_c(n, alpha, beta, x, w, method);
    if (st != GJP_OK) {
        fprintf(stderr, "method %s failed: %s\n", method, gjp_status_string(st));
        return 1;
    }
    for (i = 0; i < n; ++i) {
        double dx = fabs(x[i] - xref[i]);
        double dw = fabs(w[i] - wref[i]);
        if (dx > max_dx) max_dx = dx;
        if (dw > max_dw) max_dw = dw;
        wsum += w[i];
        if (!(w[i] > 0.0) || !(x[i] > -1.0 && x[i] < 1.0) || !isfinite(x[i]) || !isfinite(w[i])) {
            fprintf(stderr, "bad node/weight at %d: x=%g w=%g\n", i, x[i], w[i]);
            return 1;
        }
    }
    printf("C method=%s n=%d a=%.2f b=%.2f max|dx|=%.3e max|dw|=%.3e sum(w)=%.6e\n", method, n,
           alpha, beta, max_dx, max_dw, wsum);
    free(x);
    free(w);
    free(xref);
    free(wref);
    if (max_dx > tol || max_dw > tol * 10.0) {
        fprintf(stderr, "FAIL tol\n");
        return 1;
    }
    return 0;
}

static int check_lobatto_one(int n, const char *method) {
    double *x = NULL;
    double *w = NULL;
    int i, p, k, rc = 0;
    int st;
    double wsum = 0.0, quad = 0.0, tol;

    x = (double *)malloc((size_t)n * sizeof(double));
    w = (double *)malloc((size_t)n * sizeof(double));
    if (!x || !w) {
        fprintf(stderr, "lobatto malloc failed\n");
        free(x);
        free(w);
        return 1;
    }
    st = gauss_lobatto_rule_c(n, x, w, method);
    if (st != GJP_OK) {
        fprintf(stderr, "lobatto n=%d status=%d (%s)\n", n, st, gjp_status_string(st));
        free(x);
        free(w);
        return 1;
    }
    if (x[0] != -1.0 || x[n - 1] != 1.0) {
        fprintf(stderr, "lobatto endpoints n=%d x0=%g xn=%g\n", n, x[0], x[n - 1]);
        rc = 1;
    }
    for (i = 0; i < n; ++i) {
        if (!(w[i] > 0.0) || !isfinite(x[i]) || !isfinite(w[i])) {
            fprintf(stderr, "lobatto bad value n=%d i=%d x=%g w=%g\n", n, i, x[i], w[i]);
            rc = 1;
            break;
        }
        wsum += w[i];
    }
    tol = (n >= 64) ? 1e-10 : 1e-12;
    if (fabs(wsum - 2.0) > tol) {
        fprintf(stderr, "lobatto sum(w) n=%d got %.16e\n", n, wsum);
        rc = 1;
    }
    p = 2 * n - 3;
    for (i = 0; i < n; ++i) {
        double t = 1.0;
        for (k = 0; k < p; ++k)
            t *= x[i];
        quad += w[i] * t;
    }
    if (fabs(quad) > 1e-8) {
        fprintf(stderr, "lobatto moment x^%d n=%d quad=%.3e\n", p, n, quad);
        rc = 1;
    }
    if (n == 2 && (w[0] != 1.0 || w[1] != 1.0)) {
        fprintf(stderr, "lobatto n=2 weights %g %g\n", w[0], w[1]);
        rc = 1;
    }
    if (n == 3) {
        if (fabs(x[1]) > 1e-12 || fabs(w[0] - 1.0 / 3.0) > 1e-12 ||
            fabs(w[1] - 4.0 / 3.0) > 1e-12 || fabs(w[2] - 1.0 / 3.0) > 1e-12) {
            fprintf(stderr, "lobatto n=3 classical mismatch\n");
            rc = 1;
        }
    }
    if (n == 4) {
        double s = sqrt(0.2);
        if (fabs(x[1] + s) > 1e-12 || fabs(x[2] - s) > 1e-12 ||
            fabs(w[0] - 1.0 / 6.0) > 1e-12 || fabs(w[1] - 5.0 / 6.0) > 1e-12) {
            fprintf(stderr, "lobatto n=4 classical mismatch x1=%g w0=%g w1=%g\n", x[1], w[0],
                    w[1]);
            rc = 1;
        }
    }
    printf("C lobatto n=%d sum(w)=%.6e moment=%.3e\n", n, wsum, quad);
    free(x);
    free(w);
    return rc;
}

static int check_lobatto_errors(void) {
    double x[4] = {1.0, 2.0, 3.0, 4.0};
    double w[4] = {5.0, 6.0, 7.0, 8.0};
    double xc[4], wc[4];
    int st;

    memcpy(xc, x, sizeof x);
    memcpy(wc, w, sizeof w);
    st = gauss_lobatto_rule_c(1, x, w, "auto");
    if (st != GJP_ERR_NPTS || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
        fprintf(stderr, "FAIL lobatto n=1 st=%d\n", st);
        return 1;
    }
    st = gauss_lobatto_rule_c(0, x, w, "auto");
    if (st != GJP_ERR_NPTS || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
        fprintf(stderr, "FAIL lobatto n=0 st=%d\n", st);
        return 1;
    }
    st = gauss_lobatto_rule_c(-3, x, w, NULL);
    if (st != GJP_ERR_NPTS || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
        fprintf(stderr, "FAIL lobatto n<0 st=%d\n", st);
        return 1;
    }
    st = gauss_lobatto_rule_c(4, NULL, w, "auto");
    if (st != GJP_ERR_NPTS || memcmp(w, wc, sizeof w)) {
        fprintf(stderr, "FAIL lobatto NULL x st=%d\n", st);
        return 1;
    }
    st = gauss_lobatto_rule_c(4, x, NULL, "auto");
    if (st != GJP_ERR_NPTS || memcmp(x, xc, sizeof x)) {
        fprintf(stderr, "FAIL lobatto NULL w st=%d\n", st);
        return 1;
    }
    st = gauss_lobatto_rule_c(4, x, w, "no-such-method");
    if (st != GJP_ERR_METHOD || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
        fprintf(stderr, "FAIL lobatto bad method st=%d\n", st);
        return 1;
    }
    st = gauss_lobatto_rule_c(4, x, w, "bogaert");
    if (st != GJP_ERR_BOGAERT_AB || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
        fprintf(stderr, "FAIL lobatto bogaert st=%d\n", st);
        return 1;
    }
    return 0;
}

/* Relative error of at most four units of roundoff. */
static int check_close(const char *what, int i, double got, double want) {
    if (fabs(got - want) <= 4.0 * DBL_EPSILON * fabs(want))
        return 0;
    fprintf(stderr, "FAIL %s[%d] got %.17g want %.17g\n", what, i, got, want);
    return 1;
}

/* The relative error of want_w is an absolute error of its logarithm. */
static int check_log(const char *what, int i, double got, double want_w) {
    double want = log(want_w);
    if (fabs(got - want) <= 4.0 * DBL_EPSILON * fmax(1.0, fabs(want)))
        return 0;
    fprintf(stderr, "FAIL %s[%d] got %.17g want %.17g\n", what, i, got, want);
    return 1;
}

/* gauss_jacobi_ends_c: Radau rules in closed form (weight 1, three nodes), the
 * rules of the other two entries, weights out of range, and the status codes. */
static int check_ends(void) {
    enum { n = 3, m = 16, big = 500 };
    const double s = sqrt(6.0);
    const double left_x[3] = {-1.0, (1.0 - s) / 5.0, (1.0 + s) / 5.0};
    const double left_w[3] = {2.0 / 9.0, (16.0 + s) / 18.0, (16.0 - s) / 18.0};
    const double left_q[3] = {2.0, (4.0 + s) / 5.0, (4.0 - s) / 5.0};
    const double left_r[3] = {0.0, (6.0 - s) / 5.0, (6.0 + s) / 5.0};
    const double left_b[3] = {2.0 * (s - 1.0) / 5.0, -1.0, (7.0 - 2.0 * s) / 5.0};
    const struct {
        int npts;
        double alpha, beta;
        int ends, status;
    } bad[] = {
        {0, 0.0, 0.0, GJP_ENDS_NONE, GJP_ERR_NPTS},
        {-1, 0.0, 0.0, GJP_ENDS_LEFT, GJP_ERR_NPTS},
        {1, 0.0, 0.0, GJP_ENDS_BOTH, GJP_ERR_NPTS},
        {3, -1.0, 0.0, GJP_ENDS_NONE, GJP_ERR_ALPHA},
        {3, HUGE_VAL, 0.0, GJP_ENDS_NONE, GJP_ERR_ALPHA},
        {3, 0.0, -1.0, GJP_ENDS_LEFT, GJP_ERR_BETA},
        {3, 0.0, nan(""), GJP_ENDS_LEFT, GJP_ERR_BETA},
        {3, 0.0, 0.0, -1, GJP_ERR_ENDS},
        {3, 0.0, 0.0, 4, GJP_ERR_ENDS},
        {3, 1e61, 0.0, GJP_ENDS_NONE, GJP_ERR_BOUNDS},
    };
    double x[16], w[16], q[16], r[16], lw[16], b[16], x2[16], w2[16];
    static double xb[500], wb[500], lb[500];
    int i, st, rc = 0;

    st = gauss_jacobi_ends_c(n, 0.0, 0.0, GJP_ENDS_LEFT, x, w, q, r, lw, b);
    if (st != GJP_OK) {
        fprintf(stderr, "FAIL left Radau status %d\n", st);
        return 1;
    }
    for (i = 0; i < n; ++i) {
        rc |= check_close("left x", i, x[i], left_x[i]);
        rc |= check_close("left w", i, w[i], left_w[i]);
        rc |= check_close("left 1-x", i, q[i], left_q[i]);
        rc |= check_close("left 1+x", i, r[i], left_r[i]);
        rc |= check_log("left log w", i, lw[i], left_w[i]);
        rc |= check_close("left barycentric", i, b[i], left_b[i]);
    }

    st = gauss_jacobi_ends_c(n, 0.0, 0.0, GJP_ENDS_RIGHT, x, w, q, r, lw, b);
    if (st != GJP_OK) {
        fprintf(stderr, "FAIL right Radau status %d\n", st);
        return 1;
    }
    for (i = 0; i < n; ++i) {
        rc |= check_close("right x", i, x[i], -left_x[n - 1 - i]);
        rc |= check_close("right w", i, w[i], left_w[n - 1 - i]);
        rc |= check_close("right 1-x", i, q[i], left_r[n - 1 - i]);
        rc |= check_close("right 1+x", i, r[i], left_q[n - 1 - i]);
        rc |= check_log("right log w", i, lw[i], left_w[n - 1 - i]);
        rc |= check_close("right barycentric", i, b[i], left_b[n - 1 - i]);
    }

    /* The same numbers as the entries for the Gauss and the Lobatto rule. */
    st = gauss_jacobi_ends_c(m, -0.5, 0.3, GJP_ENDS_NONE, x, w, NULL, NULL, NULL, NULL);
    if (st != GJP_OK || gauss_jacobi_rule_c(m, -0.5, 0.3, x2, w2, "gst") != GJP_OK ||
        memcmp(x, x2, sizeof x) || memcmp(w, w2, sizeof w)) {
        fprintf(stderr, "FAIL Gauss rule differs between the entries, status %d\n", st);
        rc = 1;
    }
    st = gauss_jacobi_ends_c(m, 0.0, 0.0, GJP_ENDS_BOTH, x, w, NULL, NULL, NULL, NULL);
    if (st != GJP_OK || gauss_lobatto_rule_c(m, x2, w2, NULL) != GJP_OK ||
        memcmp(x, x2, sizeof x) || memcmp(w, w2, sizeof w)) {
        fprintf(stderr, "FAIL Lobatto rule differs between the entries, status %d\n", st);
        rc = 1;
    }

    /* The weights of this rule overflow, their logarithms do not. */
    st = gauss_jacobi_ends_c(big, 0.0, 1400.0, GJP_ENDS_NONE, xb, wb, NULL, NULL, NULL, NULL);
    if (st != GJP_ERR_BOUNDS) {
        fprintf(stderr, "FAIL weights above the range, status %d\n", st);
        rc = 1;
    }
    st = gauss_jacobi_ends_c(big, 0.0, 1400.0, GJP_ENDS_NONE, xb, NULL, NULL, NULL, lb, NULL);
    if (st != GJP_OK || !(lb[big - 1] > log(DBL_MAX))) {
        fprintf(stderr, "FAIL logarithms above the range, status %d, last %g\n", st, lb[big - 1]);
        rc = 1;
    }
    for (i = 0; i < big; ++i) {
        if (!isfinite(xb[i]) || !isfinite(lb[i])) {
            fprintf(stderr, "FAIL log weight %d is %g at %g\n", i, lb[i], xb[i]);
            rc = 1;
            break;
        }
    }

    /* A rejected call does not write, and a call without arrays reports the status. */
    for (i = 0; i < 16; ++i)
        x[i] = w[i] = x2[i] = w2[i] = (double)(i + 1);
    for (i = 0; i < (int)(sizeof bad / sizeof bad[0]); ++i) {
        st = gauss_jacobi_ends_c(bad[i].npts, bad[i].alpha, bad[i].beta, bad[i].ends, x, w, NULL,
                                 NULL, NULL, NULL);
        if (st != bad[i].status || memcmp(x, x2, sizeof x) || memcmp(w, w2, sizeof w)) {
            fprintf(stderr, "FAIL rejected call %d: status %d, want %d\n", i, st, bad[i].status);
            rc = 1;
        }
    }
    st = gauss_jacobi_ends_c(n, 0.0, 0.0, GJP_ENDS_LEFT, NULL, NULL, NULL, NULL, NULL, NULL);
    if (st != GJP_OK) {
        fprintf(stderr, "FAIL call without arrays, status %d\n", st);
        rc = 1;
    }
    if (strcmp(gjp_status_string(GJP_ERR_ENDS), "ends must be none, left, right or both")) {
        fprintf(stderr, "FAIL text of GJP_ERR_ENDS\n");
        rc = 1;
    }
    if (rc == 0)
        printf("C fixed ends ok\n");
    return rc;
}

int main(void) {
    int rc = 0;
    /* auto Legendre -> bogaert */
    rc |= check_case(32, 0.0, 0.0, "auto", 1e-10);
    rc |= check_case(4, 0.0, 0.0, "bogaert", 1e-10);
    rc |= check_case(32, 0.0, 0.0, "bogaert", 1e-10);
    rc |= check_case(40, 0.5, 0.5, "glr", 1e-10);
    rc |= check_case(40, 0.5, 0.5, "sturm", 1e-10);
    rc |= check_case(24, 0.5, 0.5, "rec", 1e-10);
    /* bogaert non-Legendre must return status, not crash */
    {
        double x[32], w[32];
        int st = gauss_jacobi_rule_c(32, 0.5, 0.0, x, w, "bogaert");
        printf("C bogaert non-Legendre status=%d (%s)\n", st, gjp_status_string(st));
        if (st != GJP_ERR_BOGAERT_AB) {
            fprintf(stderr, "expected GJP_ERR_BOGAERT_AB\n");
            rc = 1;
        }
    }
    /* A name behind which only blanks stand is that name. One that is no method,
       also a long one that begins like a method, leaves the arrays alone. */
    {
        static const char *const bad[] = {"no-such-method", "rec_caf", "x",
                                          "algo665_dc_or_a_longer_name", "auto                x"};
        double x[5] = {1.0, 2.0, 3.0, 4.0, 5.0}, w[5] = {6.0, 7.0, 8.0, 9.0, 10.0};
        double xc[5], wc[5];
        size_t k;
        memcpy(xc, x, sizeof x);
        memcpy(wc, w, sizeof w);
        for (k = 0; k < sizeof bad / sizeof bad[0]; ++k) {
            int st = gauss_jacobi_rule_c(5, 0.5, 0.0, x, w, bad[k]);
            if (st != GJP_ERR_METHOD || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
                fprintf(stderr, "FAIL method \"%s\" st=%d\n", bad[k], st);
                rc = 1;
            }
        }
        if (gauss_jacobi_rule_c(5, 0.5, 0.0, x, w, "rec") != GJP_OK ||
            gauss_jacobi_rule_c(5, 0.5, 0.0, xc, wc, "rec                    ") != GJP_OK ||
            memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL method padded with blanks\n");
            rc = 1;
        }
    }
    /* scaled rule: ∫_0^3 (3-t) t^2 * t^3 dt = 729/14 */
    {
        enum { n = 8 };
        double x[8], w[8];
        double quad = 0.0, exact = 729.0 / 14.0;
        int i, st = gauss_jacobi_rule_c(n, 1.0, 2.0, x, w, "rec");
        if (st != GJP_OK) {
            fprintf(stderr, "scale setup failed: %s\n", gjp_status_string(st));
            rc = 1;
        } else {
            st = gauss_jacobi_scale_c(n, 1.0, 2.0, 0.0, 3.0, x, w);
            if (st != GJP_OK) {
                fprintf(stderr, "scale failed: %s\n", gjp_status_string(st));
                rc = 1;
            } else {
                for (i = 0; i < n; ++i)
                    quad += w[i] * x[i] * x[i] * x[i];
                printf("C scale [0,3] poly err=%.3e\n", fabs(quad - exact));
                if (fabs(quad - exact) > 1e-12) {
                    fprintf(stderr, "FAIL scale integral\n");
                    rc = 1;
                }
            }
        }
        st = gauss_jacobi_scale_c(4, 1.0, 2.0, 3.0, 0.0, x, w);
        if (st != GJP_ERR_BOUNDS) {
            fprintf(stderr, "expected GJP_ERR_BOUNDS got %d\n", st);
            rc = 1;
        }
    }
    /* Huge finite intervals: finite values, or a nonzero status.
       Never status 0 with inf/NaN. Non-finite inputs are nonzero. */
    {
        enum { n = 4 };
        double x[4], w[4], y[4], z[4];
        double a, b;
        int i, st = gauss_jacobi_rule_c(n, 0.0, 0.0, x, w, "rec");
        if (st != GJP_OK) {
            fprintf(stderr, "huge setup failed: %s\n", gjp_status_string(st));
            rc = 1;
        } else {
            for (i = 0; i < n; ++i) {
                y[i] = x[i];
                z[i] = w[i];
            }
            a = 1e308;
            b = 1.7e308;
            st = gauss_jacobi_scale_c(n, 0.0, 0.0, a, b, x, w);
            if (st != GJP_OK) {
                fprintf(stderr, "FAIL [1e308, 1.7e308] status %d\n", st);
                rc = 1;
            } else {
                for (i = 0; i < n; ++i) {
                    if (!isfinite(x[i]) || !isfinite(w[i]) || !(x[i] > a && x[i] < b)) {
                        fprintf(stderr, "FAIL [1e308, 1.7e308] status 0 non-finite\n");
                        rc = 1;
                        break;
                    }
                }
            }
            a = -1e308;
            b = 1e308;
            st = gauss_jacobi_scale_c(n, 0.0, 0.0, a, b, y, z);
            if (st != GJP_OK) {
                fprintf(stderr, "FAIL [-1e308, 1e308] status %d\n", st);
                rc = 1;
            } else {
                for (i = 0; i < n; ++i) {
                    if (!isfinite(y[i]) || !isfinite(z[i]) || !(y[i] > a && y[i] < b)) {
                        fprintf(stderr, "FAIL [-1e308, 1e308] status 0 non-finite\n");
                        rc = 1;
                        break;
                    }
                }
            }
            st = gauss_jacobi_scale_c(n, 0.0, 0.0, 0.0, HUGE_VAL, x, w);
            if (st != GJP_ERR_BOUNDS) {
                fprintf(stderr, "FAIL +inf bound status %d\n", st);
                rc = 1;
            }
            st = gauss_jacobi_scale_c(n, nan(""), 0.0, 0.0, 1.0, x, w);
            if (st != GJP_ERR_ALPHA) {
                fprintf(stderr, "FAIL NaN alpha status %d\n", st);
                rc = 1;
            }
            st = gauss_jacobi_scale_c(n, 0.0, nan(""), 0.0, 1.0, x, w);
            if (st != GJP_ERR_BETA) {
                fprintf(stderr, "FAIL NaN beta status %d\n", st);
                rc = 1;
            }
            st = gauss_jacobi_scale_c(n, 100.0, 100.0, -1e200, 1e200, x, w);
            if (st != GJP_ERR_BOUNDS) {
                fprintf(stderr, "FAIL non-finite scale factor status %d\n", st);
                rc = 1;
            }
        }
    }
    /* Errors must not write. NULL pointers return GJP_ERR_NPTS. */
    {
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double w[4] = {5.0, 6.0, 7.0, 8.0};
        double xc[4], wc[4];
        int st;
        memcpy(xc, x, sizeof x);
        memcpy(wc, w, sizeof w);
        st = gauss_jacobi_scale_c(4, nan(""), 2.0, 0.0, 3.0, x, w);
        if (st != GJP_ERR_ALPHA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL NaN alpha wrote buffers st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_scale_c(4, 2.0, nan(""), 0.0, 3.0, x, w);
        if (st != GJP_ERR_BETA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL NaN beta wrote buffers st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_scale_c(4, 0.0, 0.0, -HUGE_VAL, 1.0, x, w);
        if (st != GJP_ERR_BOUNDS || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL -inf endpoint wrote buffers st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_scale_c(4, 0.0, 0.0, 0.0, 1.0, NULL, w);
        if (st != GJP_ERR_NPTS || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL NULL x st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_scale_c(4, 0.0, 0.0, 0.0, 1.0, x, NULL);
        if (st != GJP_ERR_NPTS || memcmp(x, xc, sizeof x)) {
            fprintf(stderr, "FAIL NULL w st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_scale_c(4, 0.0, 0.0, 0.0, 1.0, NULL, NULL);
        if (st != GJP_ERR_NPTS) {
            fprintf(stderr, "FAIL NULL both st=%d\n", st);
            rc = 1;
        }
    }
    /* Lease sum misses endpoints; a finite factor times w can still overflow. */
    {
        double x[1], w[1], xn, xkeep, wkeep;
        int st;
        if (strcmp(gjp_status_string(GJP_ERR_BOUNDS),
                   "invalid interval or non-finite scaled node or weight") != 0) {
            fprintf(stderr, "FAIL bounds string: %s\n", gjp_status_string(GJP_ERR_BOUNDS));
            rc = 1;
        }
        x[0] = nan("");
        w[0] = 1.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, 0.0, 1.0, x, w);
        if (st != GJP_ERR_BOUNDS || !isnan(x[0]) || w[0] != 1.0 ||
            strcmp(gjp_status_string(st),
                   "invalid interval or non-finite scaled node or weight") != 0) {
            fprintf(stderr, "FAIL NaN node st=%d msg=%s\n", st, gjp_status_string(st));
            rc = 1;
        }
        x[0] = -1.0;
        w[0] = 1.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, 1.0, 1e16, x, w);
        printf("C [1,1e16] x=-1 st=%d x=%.17g\n", st, x[0]);
        if (st != GJP_OK || !isfinite(x[0]) || x[0] != 1.0) {
            fprintf(stderr, "FAIL [1,1e16] x=-1\n");
            rc = 1;
        }
        xn = nextafter(-1.0, 0.0);
        x[0] = xn;
        w[0] = 1.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, 1.0, 1e16, x, w);
        printf("C [1,1e16] next st=%d x=%.17g\n", st, x[0]);
        if (st != GJP_OK || !isfinite(x[0]) || !(x[0] > 1.0 && x[0] < 1e16)) {
            fprintf(stderr, "FAIL [1,1e16] nextafter\n");
            rc = 1;
        }
        x[0] = -1.0;
        w[0] = 1.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, 1e6, 1e20, x, w);
        printf("C [1e6,1e20] x=-1 st=%d x=%.17g\n", st, x[0]);
        if (st != GJP_OK || !isfinite(x[0]) || x[0] != 1e6) {
            fprintf(stderr, "FAIL [1e6,1e20] x=-1\n");
            rc = 1;
        }
        x[0] = 1.0;
        w[0] = 1.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, 1e308, DBL_MAX, x, w);
        printf("C [1e308,DBL_MAX] x=1 st=%d x=%.17g\n", st, x[0]);
        if (st != GJP_OK || !isfinite(x[0]) || x[0] != DBL_MAX) {
            fprintf(stderr, "FAIL [1e308,DBL_MAX] x=1\n");
            rc = 1;
        }
        x[0] = 0.0;
        w[0] = 2.0;
        xkeep = x[0];
        wkeep = w[0];
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1e308, 1e308, x, w);
        printf("C weight overflow st=%d w=%.17g\n", st, w[0]);
        if (st != GJP_ERR_BOUNDS || x[0] != xkeep || w[0] != wkeep) {
            fprintf(stderr, "FAIL weight overflow wrote or status %d\n", st);
            rc = 1;
        }
        x[0] = -1.0;
        w[0] = 0.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1.0, 1e16, x, w);
        if (st != GJP_OK || x[0] != -1.0) {
            fprintf(stderr, "FAIL [-1,1e16] x=-1 got %.17g st=%d\n", x[0], st);
            rc = 1;
        }
        x[0] = nextafter(-1.0, 0.0);
        w[0] = 0.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1.0, 1e16, x, w);
        if (st != GJP_OK || !(x[0] < 0.0) || fabs(x[0] + 0.44488848768742173) > 1e-15) {
            fprintf(stderr, "FAIL [-1,1e16] nextafter got %.17g\n", x[0]);
            rc = 1;
        }
        x[0] = 1.0;
        w[0] = 0.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1e16, 1.0, x, w);
        if (st != GJP_OK || x[0] != 1.0) {
            fprintf(stderr, "FAIL [-1e16,1] x=1 got %.17g st=%d\n", x[0], st);
            rc = 1;
        }
        x[0] = nextafter(1.0, -1.0);
        w[0] = 0.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1e16, 1.0, x, w);
        if (st != GJP_OK || !(x[0] > 0.0) || fabs(x[0] - 0.44488848768742173) > 1e-15) {
            fprintf(stderr, "FAIL [-1e16,1] nextafter got %.17g\n", x[0]);
            rc = 1;
        }
        x[0] = -1.0;
        w[0] = 0.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1e16, -1.0, x, w);
        if (st != GJP_OK || x[0] != -1e16) {
            fprintf(stderr, "FAIL [-1e16,-1] x=-1 got %.17g\n", x[0]);
            rc = 1;
        }
        x[0] = 1.0;
        w[0] = 0.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1e16, -1.0, x, w);
        if (st != GJP_OK || x[0] != -1.0) {
            fprintf(stderr, "FAIL [-1e16,-1] x=1 got %.17g\n", x[0]);
            rc = 1;
        }
        x[0] = 1.0;
        w[0] = 0.0;
        st = gauss_jacobi_scale_c(1, 0.0, 0.0, -1e308, 1.0, x, w);
        if (st != GJP_OK || x[0] != 1.0) {
            fprintf(stderr, "FAIL [-1e308,1] x=1 got %.17g st=%d\n", x[0], st);
            rc = 1;
        }
    }
    /* gauss_jacobi_rule_c rejects non-finite alpha/beta and NULL buffers
       without writing into caller buffers. */
    {
        double x[4] = {1.0, 2.0, 3.0, 4.0};
        double w[4] = {5.0, 6.0, 7.0, 8.0};
        double xc[4], wc[4];
        int st;
        memcpy(xc, x, sizeof x);
        memcpy(wc, w, sizeof w);
        st = gauss_jacobi_rule_c(4, nan(""), 0.0, x, w, "auto");
        if (st != GJP_ERR_ALPHA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule NaN alpha st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, HUGE_VAL, 0.0, x, w, "rec");
        if (st != GJP_ERR_ALPHA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule +inf alpha st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, -HUGE_VAL, 0.0, x, w, "gw");
        if (st != GJP_ERR_ALPHA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule -inf alpha st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, 0.0, nan(""), x, w, "auto");
        if (st != GJP_ERR_BETA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule NaN beta st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, 0.0, HUGE_VAL, x, w, "glr");
        if (st != GJP_ERR_BETA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule +inf beta st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, 0.0, -HUGE_VAL, x, w, "sturm");
        if (st != GJP_ERR_BETA || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule -inf beta st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, 0.0, 0.0, NULL, w, "auto");
        if (st != GJP_ERR_NPTS || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule NULL x st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, 0.0, 0.0, x, NULL, "auto");
        if (st != GJP_ERR_NPTS || memcmp(x, xc, sizeof x)) {
            fprintf(stderr, "FAIL rule NULL w st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(4, 0.0, 0.0, NULL, NULL, "auto");
        if (st != GJP_ERR_NPTS) {
            fprintf(stderr, "FAIL rule NULL both st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_c(0, 0.0, 0.0, x, w, "auto");
        if (st != GJP_ERR_NPTS || memcmp(x, xc, sizeof x) || memcmp(w, wc, sizeof w)) {
            fprintf(stderr, "FAIL rule npts=0 st=%d\n", st);
            rc = 1;
        }
    }
    /* DLPack v1.0 C ABI: owned export, pinned-host zero-alloc into, GPU rejection, scale */
    {
        DLManagedTensorVersioned *xm = NULL, *wm = NULL;
        DLManagedTensorVersioned *xs = NULL, *ws = NULL;
        double xref[32], wref[32];
        double dst_x[32], dst_w[32];
        int64_t shape[1] = {32};
        int64_t strides[1] = {1};
        DLManagedTensorVersioned dx, dw;
        int i, st;

        st = gauss_jacobi_rule_c(32, 0.5, 1.5, xref, wref, "auto");
        if (st != GJP_OK) {
            fprintf(stderr, "FAIL dlpack ref st=%d\n", st);
            rc = 1;
        }
        st = gauss_jacobi_rule_dlpack_c(32, 0.5, 1.5, "auto", &xm, &wm);
        if (st != GJP_OK || !xm || !wm) {
            fprintf(stderr, "FAIL dlpack owned rule st=%d\n", st);
            rc = 1;
        } else {
            const double *xp = (const double *)xm->dl_tensor.data;
            const double *wp = (const double *)wm->dl_tensor.data;
            if (xm->version.major != 1 || xm->version.minor != 0 ||
                xm->dl_tensor.device.device_type != kDLCPU || xm->dl_tensor.ndim != 1 ||
                xm->dl_tensor.shape[0] != 32 || xm->dl_tensor.dtype.code != (uint8_t)kDLFloat ||
                xm->dl_tensor.dtype.bits != 64 || xm->dl_tensor.dtype.lanes != 1 ||
                (((uintptr_t)xp) & 63U) != 0U || (((uintptr_t)wp) & 63U) != 0U) {
                fprintf(stderr, "FAIL dlpack metadata/alignment\n");
                rc = 1;
            }
            for (i = 0; i < 32; ++i) {
                if (xp[i] != xref[i] || wp[i] != wref[i]) {
                    fprintf(stderr, "FAIL dlpack mismatch at %d\n", i);
                    rc = 1;
                    break;
                }
            }
            /* Scale via DLPack v1.0 without mutating inputs */
            st = gauss_jacobi_scale_dlpack_c(xm, wm, 0.5, 1.5, 0.0, 2.0, &xs, &ws);
            if (st != GJP_OK || !xs || !ws) {
                fprintf(stderr, "FAIL dlpack scale st=%d\n", st);
                rc = 1;
            } else {
                const double *xsp = (const double *)xs->dl_tensor.data;
                const double *wsp = (const double *)ws->dl_tensor.data;
                for (i = 0; i < 32; ++i) {
                    if (!(xsp[i] > 0.0 && xsp[i] < 2.0) || !(wsp[i] > 0.0)) {
                        fprintf(stderr, "FAIL dlpack scaled value at %d\n", i);
                        rc = 1;
                        break;
                    }
                    if (xp[i] != xref[i] || wp[i] != wref[i]) {
                        fprintf(stderr, "FAIL dlpack scale mutated inputs\n");
                        rc = 1;
                        break;
                    }
                }
                gjp_dlpack_delete(xs);
                gjp_dlpack_delete(ws);
            }
            gjp_dlpack_delete(xm);
            gjp_dlpack_delete(wm);
        }

        /* Zero-allocation in-place write into CUDA pinned host buffer (kDLCUDAHost) */
        memset(&dx, 0, sizeof dx);
        memset(&dw, 0, sizeof dw);
        dx.version.major = 1;
        dw.version.major = 1;
        dx.dl_tensor.data = dst_x;
        dw.dl_tensor.data = dst_w;
        dx.dl_tensor.device.device_type = kDLCUDAHost;
        dw.dl_tensor.device.device_type = kDLCUDAHost;
        dx.dl_tensor.ndim = 1;
        dw.dl_tensor.ndim = 1;
        dx.dl_tensor.dtype.code = (uint8_t)kDLFloat;
        dx.dl_tensor.dtype.bits = 64;
        dx.dl_tensor.dtype.lanes = 1;
        dw.dl_tensor.dtype = dx.dl_tensor.dtype;
        dx.dl_tensor.shape = shape;
        dw.dl_tensor.shape = shape;
        dx.dl_tensor.strides = strides;
        dw.dl_tensor.strides = strides;

        st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &dx, &dw);
        if (st != GJP_OK) {
            fprintf(stderr, "FAIL dlpack into kDLCUDAHost st=%d\n", st);
            rc = 1;
        } else {
            for (i = 0; i < 32; ++i) {
                if (dst_x[i] != xref[i] || dst_w[i] != wref[i]) {
                    fprintf(stderr, "FAIL dlpack into mismatch at %d\n", i);
                    rc = 1;
                    break;
                }
            }
        }

        /* Reject non-host GPU device pointer (kDLCUDA) -- never silent host transfer */
        dx.dl_tensor.device.device_type = kDLCUDA;
        st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &dx, &dw);
        if (st != GJP_ERR_BOUNDS) {
            fprintf(stderr, "FAIL dlpack into kDLCUDA should reject, got st=%d\n", st);
            rc = 1;
        }
        /* Reject read-only destination tensor */
        dx.dl_tensor.device.device_type = kDLCPU;
        dx.flags = DLPACK_FLAG_BITMASK_READ_ONLY;
        st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &dx, &dw);
        if (st != GJP_ERR_BOUNDS) {
            fprintf(stderr, "FAIL dlpack into read-only should reject, got st=%d\n", st);
            rc = 1;
        }
        /* Owned IS_COPIED tensors without READ_ONLY remain writable in C (caller retains ownership);
         * READ_ONLY | IS_COPIED must still be rejected without modifying destination buffers. */
        {
            double xkeep[32], wkeep[32];
            dx.dl_tensor.device.device_type = kDLCPU;
            dx.flags = DLPACK_FLAG_BITMASK_IS_COPIED;
            dw.flags = DLPACK_FLAG_BITMASK_IS_COPIED;
            st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &dx, &dw);
            if (st != GJP_OK) {
                fprintf(stderr, "FAIL dlpack into owned IS_COPIED should succeed, got st=%d\n", st);
                rc = 1;
            }
            dx.flags = DLPACK_FLAG_BITMASK_READ_ONLY | DLPACK_FLAG_BITMASK_IS_COPIED;
            dw.flags = 0ULL;
            for (i = 0; i < 32; ++i) {
                dst_x[i] = -123.0;
                dst_w[i] = -456.0;
            }
            memcpy(xkeep, dst_x, sizeof xkeep);
            memcpy(wkeep, dst_w, sizeof wkeep);
            st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &dx, &dw);
            if (st != GJP_ERR_BOUNDS || memcmp(dst_x, xkeep, sizeof xkeep) ||
                memcmp(dst_w, wkeep, sizeof wkeep)) {
                fprintf(stderr, "FAIL dlpack into READ_ONLY|IS_COPIED should reject, got st=%d\n", st);
                rc = 1;
            }
        }
        /* Honor aligned non-zero byte_offset and reject misaligned byte_offset */
        {
            double padded_x[34], padded_w[34];
            DLManagedTensorVersioned ox = dx, ow = dw;
            padded_x[0] = -99.0;
            padded_w[0] = -99.0;
            ox.flags = 0ULL;
            ow.flags = 0ULL;
            ox.dl_tensor.device.device_type = kDLCPU;
            ow.dl_tensor.device.device_type = kDLCPU;
            ox.dl_tensor.data = padded_x;
            ow.dl_tensor.data = padded_w;
            ox.dl_tensor.byte_offset = (uint64_t)sizeof(double);
            ow.dl_tensor.byte_offset = (uint64_t)sizeof(double);
            st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &ox, &ow);
            if (st != GJP_OK || padded_x[0] != -99.0 || padded_w[0] != -99.0 ||
                padded_x[1] != xref[0] || padded_w[1] != wref[0]) {
                fprintf(stderr, "FAIL dlpack into aligned byte_offset st=%d\n", st);
                rc = 1;
            }
            ox.dl_tensor.byte_offset = 1ULL;
            st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &ox, &ow);
            if (st != GJP_ERR_BOUNDS) {
                fprintf(stderr, "FAIL dlpack into misaligned byte_offset got st=%d\n", st);
                rc = 1;
            }
            /* Reject identical or partially overlapping destination buffers */
            ox.dl_tensor.byte_offset = 0ULL;
            st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &ox, &ox);
            if (st != GJP_ERR_BOUNDS) {
                fprintf(stderr, "FAIL dlpack into identical buffers got st=%d\n", st);
                rc = 1;
            }
            ow.dl_tensor.data = padded_x;
            ow.dl_tensor.byte_offset = (uint64_t)(16 * sizeof(double));
            st = gauss_jacobi_rule_into_dlpack_c(32, 0.5, 1.5, "auto", &ox, &ow);
            if (st != GJP_ERR_BOUNDS) {
                fprintf(stderr, "FAIL dlpack into overlapping buffers got st=%d\n", st);
                rc = 1;
            }
        }
    }
    {
        static const int ns[] = {2, 3, 4, 8, 64, 128};
        int i;
        for (i = 0; i < 6; ++i)
            rc |= check_lobatto_one(ns[i], "auto");
        rc |= check_lobatto_one(4, NULL);
        rc |= check_lobatto_errors();
    }
    rc |= check_ends();
    if (rc == 0)
        printf("test_c_rule PASSED\n");
    else
        printf("test_c_rule FAILED\n");
    return rc;
}
