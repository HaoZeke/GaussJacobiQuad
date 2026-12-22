// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
/**
 * C helpers for GaussJacobiQuad.
 * Public gauss_jacobi_rule_c handles NULL method; Fortran core is gjp_rule_f.
 */
#include "GaussJacobiQuadCInterp.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Fortran bind(C, name="gjp_rule_f") */
extern int gjp_rule_f(int npts, double alpha, double beta, double *x, double *wts,
                      const char *method_c);

/* Fortran bind(C, name="gjp_lobatto_f"). method_code is a NUL-terminated name. */
extern int gjp_lobatto_f(int npts, const char *method_code, double *x, double *wts);

/* Fortran bind(C, name="gjp_ends_f"). The arrays are OPTIONAL: NULL is absent. */
extern int gjp_ends_f(int npts, double alpha, double beta, int ends, double *x, double *wts,
                      double *one_minus_x, double *one_plus_x, double *log_wts,
                      double *bary_wts);

/* Fortran bind(C, name="gjp_scale_f") */
extern int gjp_scale_f(int npts, double alpha, double beta, double a, double b, double *x,
                       double *wts);

int gauss_jacobi_rule_c(int npts, double alpha, double beta, double *x, double *wts,
                        const char *method) {
    const char *m = (method == NULL) ? "" : method;
    int st;
    int i;
    if (npts <= 0)
        return GJP_ERR_NPTS;
    /* npts > 0 with a null buffer would segfault inside Fortran. */
    if (x == NULL || wts == NULL)
        return GJP_ERR_NPTS;
    if (!isfinite(alpha) || alpha <= -1.0)
        return GJP_ERR_ALPHA;
    if (!isfinite(beta) || beta <= -1.0)
        return GJP_ERR_BETA;
    st = gjp_rule_f(npts, alpha, beta, x, wts, m);
    if (st != GJP_OK)
        return st;
    for (i = 0; i < npts; ++i) {
        if (!isfinite(x[i]) || !isfinite(wts[i]))
            return GJP_ERR_BOUNDS;
    }
    return GJP_OK;
}

/* Names accepted by gauss_jacobi_rule_c. CAF names stay on the Fortran facade. */
static int lobatto_c_method_ok(const char *m) {
    return m[0] == '\0' || strcmp(m, "auto") == 0 || strcmp(m, "rec") == 0 ||
           strcmp(m, "gw") == 0 || strcmp(m, "algo665") == 0 || strcmp(m, "algo665_dc") == 0 ||
           strcmp(m, "sturm") == 0 || strcmp(m, "glr") == 0 || strcmp(m, "gst") == 0 ||
           strcmp(m, "bogaert") == 0;
}

int gauss_lobatto_rule_c(int npts, double *x, double *wts, const char *method) {
    const char *m = (method == NULL) ? "" : method;
    int st;
    int i;
    if (npts < 2)
        return GJP_ERR_NPTS;
    /* npts >= 2 with a null buffer would segfault inside Fortran. */
    if (x == NULL || wts == NULL)
        return GJP_ERR_NPTS;
    if (!lobatto_c_method_ok(m))
        return GJP_ERR_METHOD;
    st = gjp_lobatto_f(npts, m, x, wts);
    if (st != GJP_OK)
        return st;
    for (i = 0; i < npts; ++i) {
        if (!isfinite(x[i]) || !isfinite(wts[i]))
            return GJP_ERR_BOUNDS;
    }
    return GJP_OK;
}

int gauss_jacobi_ends_c(int npts, double alpha, double beta, int ends, double *x, double *wts,
                        double *one_minus_x, double *one_plus_x, double *log_wts,
                        double *bary_wts) {
    return gjp_ends_f(npts, alpha, beta, ends, x, wts, one_minus_x, one_plus_x, log_wts,
                      bary_wts);
}

int gauss_jacobi_scale_c(int npts, double alpha, double beta, double a, double b, double *x,
                         double *wts) {
    if (npts <= 0)
        return GJP_ERR_NPTS;
    /* npts > 0 with a null buffer would segfault inside Fortran. */
    if (x == NULL || wts == NULL)
        return GJP_ERR_NPTS;
    if (!isfinite(alpha) || alpha <= -1.0)
        return GJP_ERR_ALPHA;
    if (!isfinite(beta) || beta <= -1.0)
        return GJP_ERR_BETA;
    if (!isfinite(a) || !isfinite(b) || !(a < b))
        return GJP_ERR_BOUNDS;
    return gjp_scale_f(npts, alpha, beta, a, b, x, wts);
}

const char *gjp_status_string(int status) {
    switch (status) {
    case GJP_OK:
        return "ok";
    case GJP_ERR_NPTS:
        return "npts must be positive";
    case GJP_ERR_ALPHA:
        return "alpha must be greater than -1";
    case GJP_ERR_BETA:
        return "beta must be greater than -1";
    case GJP_ERR_METHOD:
        return "unknown method (use auto|rec|gw|algo665|algo665_dc|sturm|glr|gst|bogaert)";
    case GJP_ERR_BOGAERT_AB:
        return "bogaert requires alpha=beta=0 (Gauss-Legendre only)";
    case GJP_ERR_BOGAERT_N:
        return "bogaert requires n >= 21";
    case GJP_ERR_BOUNDS:
        return "invalid interval or non-finite scaled node or weight";
    case GJP_ERR_ENDS:
        return "ends must be none, left, right or both";
    default:
        return "unknown status";
    }
}

void gauss_jacobi_c(int *npts, double *alpha, double *beta, double x[], double wts[],
                    const char *method) {
    int st;
    const char *m = method ? method : "auto";

    if (npts == NULL || alpha == NULL || beta == NULL || x == NULL || wts == NULL) {
        fprintf(stderr, "Error: null pointer passed to gauss_jacobi_c\n");
        exit(EXIT_FAILURE);
    }
    if (*npts <= 0) {
        fprintf(stderr, "Error: npts must be positive\n");
        exit(EXIT_FAILURE);
    }
    if (!isfinite(*alpha) || *alpha <= -1.0) {
        fprintf(stderr, "Error: alpha must be finite and greater than -1\n");
        exit(EXIT_FAILURE);
    }
    if (!isfinite(*beta) || *beta <= -1.0) {
        fprintf(stderr, "Error: beta must be finite and greater than -1\n");
        exit(EXIT_FAILURE);
    }

    st = gauss_jacobi_rule_c(*npts, *alpha, *beta, x, wts, m);
    if (st != GJP_OK) {
        fprintf(stderr, "Error: %s (status=%d, method=%s)\n", gjp_status_string(st), st, m);
        exit(EXIT_FAILURE);
    }
}
