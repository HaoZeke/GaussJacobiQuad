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
 * GaussJacobiQuad - C/C++ interface
 *
 * Preferred entries: gauss_jacobi_rule_c and gauss_lobatto_rule_c
 * (by-value scalars, optional method, status), and gauss_jacobi_ends_c for
 * Gauss, Radau and Lobatto rules with 1-x, 1+x, the logarithm of the weights and
 * barycentric weights.
 * Legacy per-method wrappers remain for ABI stability.
 *
 * Methods: auto (NULL / "" / "auto"), gst, rec, gw, algo665, algo665_dc, sturm, glr,
 * bogaert (alpha=beta=0 only). Multi-image CAF is not exposed here.
 */
#ifndef GAUSSJACOBIQUADCINTERP_H
#define GAUSSJACOBIQUADCINTERP_H

#ifdef __cplusplus
extern "C" {
#endif

enum gjp_status {
    GJP_OK = 0,
    GJP_ERR_NPTS = 1,
    GJP_ERR_ALPHA = 2,
    GJP_ERR_BETA = 3,
    GJP_ERR_METHOD = 4,
    GJP_ERR_BOGAERT_AB = 5,
    GJP_ERR_BOGAERT_N = 6, /**< not used: bogaert takes every npts */
    GJP_ERR_BOUNDS = 7,
    GJP_ERR_ENDS = 8
};

/** Which ends of [-1, 1] are nodes of a rule from gauss_jacobi_ends_c. */
enum gjp_ends {
    GJP_ENDS_NONE = 0,  /**< Gauss */
    GJP_ENDS_LEFT = 1,  /**< Radau with the node -1 */
    GJP_ENDS_RIGHT = 2, /**< Radau with the node +1 */
    GJP_ENDS_BOTH = 3   /**< Lobatto */
};

/**
 * Single dispatch (implemented in Fortran via ISO_C_BINDING).
 * @param npts Number of nodes. Non-positive values return GJP_ERR_NPTS.
 * @param alpha Jacobi parameter. Non-finite or <= -1 returns GJP_ERR_ALPHA.
 * @param beta Jacobi parameter. Non-finite or <= -1 returns GJP_ERR_BETA.
 * @param x Node buffer of length npts. NULL with npts > 0 returns GJP_ERR_NPTS
 *        and does not write.
 * @param wts Weight buffer of length npts. NULL with npts > 0 returns
 *        GJP_ERR_NPTS and does not write.
 * @param method NULL, "", or "auto" -> select_method_auto policy.
 * @return GJP_OK or GJP_ERR_* (does not abort on policy errors).
 *         Non-finite computed nodes or weights return GJP_ERR_BOUNDS.
 */
int gauss_jacobi_rule_c(int npts, double alpha, double beta, double *x, double *wts,
                        const char *method);

/**
 * n-point Gauss-Lobatto-Legendre rule on [-1, 1] (n >= 2).
 * Exact for polynomials of degree <= 2*n - 3. Endpoints are -1 and 1.
 * Interior nodes are the Gauss-Jacobi rule with alpha = beta = 1.
 * @param npts Number of nodes. Values below 2 return GJP_ERR_NPTS.
 * @param x Node buffer of length npts. NULL with npts >= 2 returns
 *        GJP_ERR_NPTS and does not write.
 * @param wts Weight buffer of length npts. NULL with npts >= 2 returns
 *        GJP_ERR_NPTS and does not write.
 * @param method NULL, "", "auto" or "gst" takes the kernel of gauss_jacobi_ends_c.
 *        Another name of gauss_jacobi_rule_c computes the interior nodes.
 * @return GJP_OK, or GJP_ERR_NPTS / GJP_ERR_METHOD (and the Jacobi status
 *         for a rejected interior method, including GJP_ERR_BOGAERT_AB).
 */
int gauss_lobatto_rule_c(int npts, double *x, double *wts, const char *method);

/**
 * Gauss, Radau or Lobatto rule for the weight (1-x)^alpha (1+x)^beta.
 * Exact for polynomials of degree 2*npts - 1 less the number of fixed ends.
 * Every array has length npts. An array that is NULL is not computed.
 * @param npts Number of nodes, the fixed ends included. Below 1, or below 2 for
 *        GJP_ENDS_BOTH, returns GJP_ERR_NPTS.
 * @param alpha Exponent of 1-x. Non-finite or <= -1 returns GJP_ERR_ALPHA.
 * @param beta Exponent of 1+x. Non-finite or <= -1 returns GJP_ERR_BETA.
 * @param ends A gjp_ends value. Any other returns GJP_ERR_ENDS.
 * @param x Nodes in ascending order.
 * @param wts Weights.
 * @param one_minus_x 1 - x to full relative accuracy, also where x rounds to 1.
 * @param one_plus_x 1 + x to full relative accuracy.
 * @param log_wts Natural logarithm of the weights, also where wts overflows or
 *        underflows.
 * @param bary_wts Weights of the barycentric interpolation formula at the
 *        nodes. Signs alternate, the last is positive, the largest magnitude is 1.
 * @return GJP_OK or GJP_ERR_*. GJP_ERR_BOUNDS when a parameter is above 1e60,
 *         when the zeroth moment is above 2**(2**30), or when wts is not NULL and
 *         a weight overflows. The arrays are then undefined.
 */
int gauss_jacobi_ends_c(int npts, double alpha, double beta, int ends, double *x, double *wts,
                        double *one_minus_x, double *one_plus_x, double *log_wts,
                        double *bary_wts);

/**
 * Map nodes and weights from [-1, 1] to [a, b] in place.
 * Nodes are one ties-to-even binary64 rounding of the real expression
 * t = (b-a)/2 * x + (a+b)/2. Weights are one ties-to-even binary64
 * rounding of w * H**(alpha+beta+1), where H is the binary64 half-width
 * fl((b-a)/2). A half-width that flushes to zero is treated as 2**-1075.
 * x = -1 is exactly a and x = 1 is exactly b.
 * That power integrates (b-t)^alpha * (t-a)^beta * f(t) on [a, b].
 * @param npts Number of nodes. Non-positive values return GJP_ERR_NPTS.
 * @param alpha Jacobi parameter. Non-finite or <= -1 returns GJP_ERR_ALPHA.
 * @param beta Jacobi parameter. Non-finite or <= -1 returns GJP_ERR_BETA.
 * @param a Left endpoint of the target interval.
 * @param b Right endpoint of the target interval. Requires finite a < b.
 * @param x Node buffer of length npts, updated in place.
 * @param wts Weight buffer of length npts, updated in place.
 * @return GJP_OK, or GJP_ERR_NPTS / GJP_ERR_ALPHA / GJP_ERR_BETA / GJP_ERR_BOUNDS.
 *         Non-finite alpha or beta is ALPHA/BETA. Non-finite a or b, a
 *         non-finite half-width, or a non-finite scaled node or weight,
 *         is GJP_ERR_BOUNDS. A weight factor that overflows on its own is
 *         not an error when the product with the weight is finite.
 *         Any non-zero status leaves both buffers unchanged. NULL x or
 *         wts with npts > 0 is GJP_ERR_NPTS and does not write.
 */
int gauss_jacobi_scale_c(int npts, double alpha, double beta, double a, double b,
                         double *x, double *wts);

/**
 * Human-readable status (static string).
 * @param status A gjp_status value.
 * @return Pointer to a static string. Never NULL.
 */
const char *gjp_status_string(int status);

/**
 * Legacy dispatcher: pointer scalars; prints and exits on error (old CLI path).
 * @param npts Pointer to the number of nodes.
 * @param alpha Pointer to the Jacobi alpha parameter.
 * @param beta Pointer to the Jacobi beta parameter.
 * @param x Node buffer of length *npts.
 * @param wts Weight buffer of length *npts.
 * @param method Method name. NULL is treated as "auto".
 */
void gauss_jacobi_c(int *npts, double *alpha, double *beta, double x[], double wts[],
                    const char *method);

/**
 * Legacy recurrence-method wrapper. Pointer scalars; no status return.
 * @param npts Pointer to the number of nodes.
 * @param alpha Pointer to the Jacobi alpha parameter.
 * @param beta Pointer to the Jacobi beta parameter.
 * @param x Node buffer of length *npts.
 * @param wts Weight buffer of length *npts.
 */
void gauss_jacobi_rec_c(int *npts, double *alpha, double *beta, double x[], double wts[]);
/**
 * Legacy Golub-Welsch wrapper. Pointer scalars; no status return.
 * @param npts Pointer to the number of nodes.
 * @param alpha Pointer to the Jacobi alpha parameter.
 * @param beta Pointer to the Jacobi beta parameter.
 * @param x Node buffer of length *npts.
 * @param wts Weight buffer of length *npts.
 */
void gauss_jacobi_gw_c(int *npts, double *alpha, double *beta, double x[], double wts[]);
/**
 * Legacy Algorithm 655 wrapper. Pointer scalars; no status return.
 * @param npts Pointer to the number of nodes.
 * @param alpha Pointer to the Jacobi alpha parameter.
 * @param beta Pointer to the Jacobi beta parameter.
 * @param x Node buffer of length *npts.
 * @param wts Weight buffer of length *npts.
 */
void gauss_jacobi_algo665_c(int *npts, double *alpha, double *beta, double x[], double wts[]);

#ifdef __cplusplus
} /* extern "C" */

inline int gauss_jacobi_rule(int npts, double alpha, double beta, double *x, double *wts,
                             const char *method = nullptr) {
    return gauss_jacobi_rule_c(npts, alpha, beta, x, wts, method);
}
#endif

#endif /* GAUSSJACOBIQUADCINTERP_H */
