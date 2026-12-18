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
 * Zero-copy DLPack v1.0 C ABI wrappers over gauss_jacobi_rule_c /
 * gauss_jacobi_scale_c.
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200112L
#endif

#include "GaussJacobiQuadDLPack.h"

#include <limits.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <malloc.h>
#endif

typedef struct {
    int64_t shape[1];
    int64_t strides[1];
    void *raw_data;
} gjp_dlpack_owned_ctx;

static void *gjp_alloc_aligned64(size_t nbytes) {
    if (nbytes == 0)
        return NULL;
#if defined(_WIN32)
    return _aligned_malloc(nbytes, 64);
#elif defined(_POSIX_C_SOURCE) && _POSIX_C_SOURCE >= 200112L
    void *ptr = NULL;
    if (posix_memalign(&ptr, 64, nbytes) != 0)
        return NULL;
    return ptr;
#else
    return malloc(nbytes);
#endif
}

static void gjp_free_aligned64(void *ptr) {
    if (!ptr)
        return;
#if defined(_WIN32)
    _aligned_free(ptr);
#else
    free(ptr);
#endif
}

static void gjp_dlpack_owned_deleter(DLManagedTensorVersioned *self) {
    if (!self)
        return;
    gjp_dlpack_owned_ctx *ctx = (gjp_dlpack_owned_ctx *)self->manager_ctx;
    if (ctx) {
        gjp_free_aligned64(ctx->raw_data);
        free(ctx);
    }
    free(self);
}

static int gjp_is_host_accessible_device(DLDeviceType device_type) {
    return device_type == kDLCPU || device_type == kDLCUDAHost || device_type == kDLROCMHost ||
           device_type == kDLCUDAManaged;
}

static DLManagedTensorVersioned *gjp_wrap_owned_f64_1d(double *data, int npts) {
    DLManagedTensorVersioned *managed =
        (DLManagedTensorVersioned *)calloc(1, sizeof(DLManagedTensorVersioned));
    gjp_dlpack_owned_ctx *ctx = (gjp_dlpack_owned_ctx *)calloc(1, sizeof(gjp_dlpack_owned_ctx));
    if (!managed || !ctx) {
        free(ctx);
        free(managed);
        return NULL;
    }

    ctx->shape[0] = (int64_t)npts;
    ctx->strides[0] = 1;
    ctx->raw_data = data;

    managed->version.major = DLPACK_MAJOR_VERSION;
    managed->version.minor = DLPACK_MINOR_VERSION;
    managed->manager_ctx = ctx;
    managed->deleter = gjp_dlpack_owned_deleter;
    managed->flags = 0ULL;

    managed->dl_tensor.data = data;
    managed->dl_tensor.device.device_type = kDLCPU;
    managed->dl_tensor.device.device_id = 0;
    managed->dl_tensor.ndim = 1;
    managed->dl_tensor.dtype.code = (uint8_t)kDLFloat;
    managed->dl_tensor.dtype.bits = 64U;
    managed->dl_tensor.dtype.lanes = 1U;
    managed->dl_tensor.shape = ctx->shape;
    managed->dl_tensor.strides = ctx->strides;
    managed->dl_tensor.byte_offset = 0ULL;
    return managed;
}

static int gjp_extract_host_f64_1d(const DLManagedTensorVersioned *managed, int require_writable,
                                   double **ptr_out, int *len_out) {
    const DLTensor *t;
    int64_t n64;
    uintptr_t base;
    uintptr_t addr;
    size_t nbytes;

    if (!managed)
        return GJP_ERR_NPTS;
    if (managed->version.major != (uint32_t)DLPACK_MAJOR_VERSION)
        return GJP_ERR_BOUNDS;
    if (require_writable && ((managed->flags & DLPACK_FLAG_BITMASK_READ_ONLY) != 0ULL))
        return GJP_ERR_BOUNDS;

    t = &managed->dl_tensor;
    if (!gjp_is_host_accessible_device(t->device.device_type))
        return GJP_ERR_BOUNDS;
    if (t->ndim != 1 || t->shape == NULL || t->data == NULL)
        return GJP_ERR_BOUNDS;
    if (t->dtype.code != (uint8_t)kDLFloat || t->dtype.bits != 64U || t->dtype.lanes != 1U)
        return GJP_ERR_BOUNDS;

    n64 = t->shape[0];
    if (n64 <= 0 || n64 > (int64_t)INT_MAX)
        return GJP_ERR_NPTS;
    if (t->strides != NULL && n64 > 1 && t->strides[0] != 1)
        return GJP_ERR_BOUNDS;

    base = (uintptr_t)t->data;
    if (t->byte_offset > (uint64_t)(UINTPTR_MAX - base))
        return GJP_ERR_BOUNDS;
    addr = base + (uintptr_t)t->byte_offset;
    if ((addr % sizeof(double)) != 0U)
        return GJP_ERR_BOUNDS;
    /* Reject before the size_t multiply so a 32-bit size_t cannot wrap. */
    if ((uint64_t)n64 > (uint64_t)(SIZE_MAX / sizeof(double)))
        return GJP_ERR_BOUNDS;
    nbytes = (size_t)n64 * sizeof(double);
    if (nbytes > (size_t)(UINTPTR_MAX - addr))
        return GJP_ERR_BOUNDS;

    *ptr_out = (double *)(void *)((unsigned char *)t->data + (size_t)t->byte_offset);
    *len_out = (int)n64;
    return GJP_OK;
}

int gauss_jacobi_rule_dlpack_c(int npts, double alpha, double beta, const char *method,
                               DLManagedTensorVersioned **x_out,
                               DLManagedTensorVersioned **wts_out) {
    size_t nbytes;
    double *x_data;
    double *w_data;
    int st;
    DLManagedTensorVersioned *x_m;
    DLManagedTensorVersioned *w_m;

    if (x_out)
        *x_out = NULL;
    if (wts_out)
        *wts_out = NULL;
    if (!x_out || !wts_out || npts <= 0)
        return GJP_ERR_NPTS;
    if ((size_t)npts > SIZE_MAX / sizeof(double))
        return GJP_ERR_NPTS;

    nbytes = (size_t)npts * sizeof(double);
    x_data = (double *)gjp_alloc_aligned64(nbytes);
    w_data = (double *)gjp_alloc_aligned64(nbytes);
    if (!x_data || !w_data) {
        gjp_free_aligned64(x_data);
        gjp_free_aligned64(w_data);
        return GJP_ERR_BOUNDS;
    }

    st = gauss_jacobi_rule_c(npts, alpha, beta, x_data, w_data, method);
    if (st != GJP_OK) {
        gjp_free_aligned64(x_data);
        gjp_free_aligned64(w_data);
        return st;
    }

    x_m = gjp_wrap_owned_f64_1d(x_data, npts);
    if (!x_m) {
        gjp_free_aligned64(x_data);
        gjp_free_aligned64(w_data);
        return GJP_ERR_BOUNDS;
    }
    w_m = gjp_wrap_owned_f64_1d(w_data, npts);
    if (!w_m) {
        gjp_dlpack_delete(x_m);
        gjp_free_aligned64(w_data);
        return GJP_ERR_BOUNDS;
    }

    *x_out = x_m;
    *wts_out = w_m;
    return GJP_OK;
}

int gauss_jacobi_rule_into_dlpack_c(int npts, double alpha, double beta, const char *method,
                                    DLManagedTensorVersioned *x_dst,
                                    DLManagedTensorVersioned *wts_dst) {
    double *x_ptr = NULL;
    double *w_ptr = NULL;
    int nx = 0, nw = 0;
    int st;

    if (npts <= 0)
        return GJP_ERR_NPTS;
    st = gjp_extract_host_f64_1d(x_dst, 1, &x_ptr, &nx);
    if (st != GJP_OK)
        return st;
    st = gjp_extract_host_f64_1d(wts_dst, 1, &w_ptr, &nw);
    if (st != GJP_OK)
        return st;
    if (nx != npts || nw != npts)
        return GJP_ERR_NPTS;

    {
        uintptr_t xa = (uintptr_t)x_ptr;
        uintptr_t wa = (uintptr_t)w_ptr;
        uintptr_t span = (uintptr_t)((size_t)npts * sizeof(double));
        if (xa < wa + span && wa < xa + span)
            return GJP_ERR_BOUNDS;
    }

    return gauss_jacobi_rule_c(npts, alpha, beta, x_ptr, w_ptr, method);
}

int gauss_jacobi_scale_dlpack_c(const DLManagedTensorVersioned *x_in,
                                const DLManagedTensorVersioned *wts_in, double alpha, double beta,
                                double a, double b, DLManagedTensorVersioned **x_out,
                                DLManagedTensorVersioned **wts_out) {
    double *x_src = NULL;
    double *w_src = NULL;
    int nx = 0, nw = 0;
    size_t nbytes;
    double *x_data;
    double *w_data;
    int st;
    DLManagedTensorVersioned *x_m;
    DLManagedTensorVersioned *w_m;

    if (x_out)
        *x_out = NULL;
    if (wts_out)
        *wts_out = NULL;
    if (!x_out || !wts_out)
        return GJP_ERR_NPTS;

    st = gjp_extract_host_f64_1d(x_in, 0, &x_src, &nx);
    if (st != GJP_OK)
        return st;
    st = gjp_extract_host_f64_1d(wts_in, 0, &w_src, &nw);
    if (st != GJP_OK)
        return st;
    if (nx != nw)
        return GJP_ERR_NPTS;

    nbytes = (size_t)nx * sizeof(double);
    x_data = (double *)gjp_alloc_aligned64(nbytes);
    w_data = (double *)gjp_alloc_aligned64(nbytes);
    if (!x_data || !w_data) {
        gjp_free_aligned64(x_data);
        gjp_free_aligned64(w_data);
        return GJP_ERR_BOUNDS;
    }
    memcpy(x_data, x_src, nbytes);
    memcpy(w_data, w_src, nbytes);

    st = gauss_jacobi_scale_c(nx, alpha, beta, a, b, x_data, w_data);
    if (st != GJP_OK) {
        gjp_free_aligned64(x_data);
        gjp_free_aligned64(w_data);
        return st;
    }

    x_m = gjp_wrap_owned_f64_1d(x_data, nx);
    if (!x_m) {
        gjp_free_aligned64(x_data);
        gjp_free_aligned64(w_data);
        return GJP_ERR_BOUNDS;
    }
    w_m = gjp_wrap_owned_f64_1d(w_data, nx);
    if (!w_m) {
        gjp_dlpack_delete(x_m);
        gjp_free_aligned64(w_data);
        return GJP_ERR_BOUNDS;
    }

    *x_out = x_m;
    *wts_out = w_m;
    return GJP_OK;
}

void gjp_dlpack_delete(DLManagedTensorVersioned *tensor) {
    if (tensor && tensor->deleter)
        tensor->deleter(tensor);
}
