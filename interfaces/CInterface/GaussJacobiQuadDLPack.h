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
 * GaussJacobiQuad -- Zero-copy DLPack v1.0 / v0.8 C ABI.
 *
 * Self-contained DLPack ABI definitions. Base types (DLDevice through
 * DLManagedTensor) are guarded by DLPACK_DLPACK_H_. DLPack 1.0 additions
 * (version macros, flag bitmasks, DLPackVersion, DLManagedTensorVersioned)
 * are guarded separately so an upstream v0.8 <dlpack/dlpack.h> included
 * first still provides DLManagedTensorVersioned without redefining v0.8
 * types. Standalone use needs no external DLPack header.
 *
 * GPU / device contract:
 * - Owned exports (`gauss_jacobi_rule_dlpack_c`, `gauss_jacobi_scale_dlpack_c`)
 *   produce 64-byte cache-line aligned 1-D contiguous float64 CPU tensors
 *   (`DLManagedTensorVersioned`, DLPack 1.0) ready for zero-copy import into
 *   NumPy, PyTorch, JAX, CuPy, TVM FFI, and Rust `dlpk`.
 * - In-place output (`gauss_jacobi_rule_into_dlpack_c`) writes directly into
 *   caller-owned host-accessible tensors (`kDLCPU`, `kDLCUDAHost`,
 *   `kDLROCMHost`, `kDLCUDAManaged`) with zero internal allocations, enabling
 *   direct population of CUDA/ROCm pinned host buffers for async GPU DMA.
 * - Non-host GPU tensors (`kDLCUDA`, `kDLROCM`, `kDLMetal`, etc.) are rejected
 *   explicitly (`GJP_ERR_BOUNDS`) -- silent host transfers are never performed.
 */
#ifndef GAUSSJACOBIQUADDLPACK_H
#define GAUSSJACOBIQUADDLPACK_H

#include "GaussJacobiQuadCInterp.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifndef DLPACK_DLPACK_H_
#define DLPACK_DLPACK_H_

typedef enum {
    kDLCPU = 1,
    kDLCUDA = 2,
    kDLCUDAHost = 3,
    kDLOpenCL = 4,
    kDLVulkan = 7,
    kDLMetal = 8,
    kDLVPI = 9,
    kDLROCM = 10,
    kDLROCMHost = 11,
    kDLExtDev = 12,
    kDLCUDAManaged = 13,
    kDLOneAPI = 14,
    kDLWebGPU = 15,
    kDLHexagon = 16
} DLDeviceType;

typedef struct {
    DLDeviceType device_type;
    int32_t device_id;
} DLDevice;

typedef enum {
    kDLInt = 0U,
    kDLUInt = 1U,
    kDLFloat = 2U,
    kDLOpaqueHandle = 3U,
    kDLBfloat = 4U,
    kDLComplex = 5U,
    kDLBool = 6U
} DLDataTypeCode;

typedef struct {
    uint8_t code;
    uint8_t bits;
    uint16_t lanes;
} DLDataType;

typedef struct {
    void *data;
    DLDevice device;
    int32_t ndim;
    DLDataType dtype;
    int64_t *shape;
    int64_t *strides;
    uint64_t byte_offset;
} DLTensor;

typedef struct DLManagedTensor {
    DLTensor dl_tensor;
    void *manager_ctx;
    void (*deleter)(struct DLManagedTensor *self);
} DLManagedTensor;

#endif /* DLPACK_DLPACK_H_ */

/* v1.0 additions. Upstream v0.8 sets DLPACK_DLPACK_H_ but not these. */
#ifndef DLPACK_FLAG_BITMASK_READ_ONLY
#define DLPACK_FLAG_BITMASK_READ_ONLY (1ULL << 0ULL)
#endif
#ifndef DLPACK_FLAG_BITMASK_IS_COPIED
#define DLPACK_FLAG_BITMASK_IS_COPIED (1ULL << 1ULL)
#endif

#if !defined(DLPACK_MAJOR_VERSION)
#define DLPACK_MAJOR_VERSION 1
#define DLPACK_MINOR_VERSION 0

typedef struct {
    uint32_t major;
    uint32_t minor;
} DLPackVersion;

typedef struct DLManagedTensorVersioned {
    DLPackVersion version;
    void *manager_ctx;
    void (*deleter)(struct DLManagedTensorVersioned *self);
    uint64_t flags;
    DLTensor dl_tensor;
} DLManagedTensorVersioned;
#endif /* !DLPACK_MAJOR_VERSION */

/**
 * Compute Gauss-Jacobi nodes and weights and export them as owned 64-byte
 * aligned 1-D float64 CPU DLPack v1.0 tensors.
 *
 * Caller owns the returned tensors and releases each via `tensor->deleter(tensor)`
 * (or `gjp_dlpack_delete`). On any error, `*x_out` and `*wts_out` are set to NULL.
 */
int gauss_jacobi_rule_dlpack_c(int npts, double alpha, double beta, const char *method,
                               DLManagedTensorVersioned **x_out,
                               DLManagedTensorVersioned **wts_out);

/**
 * Compute Gauss-Jacobi nodes and weights directly into caller-owned
 * host-accessible (`kDLCPU`, `kDLCUDAHost`, `kDLROCMHost`, `kDLCUDAManaged`)
 * 1-D contiguous writable float64 DLPack v1.0 tensors of length `npts`.
 *
 * Zero internal allocation. Non-host GPU tensors and read-only tensors
 * (`DLPACK_FLAG_BITMASK_READ_ONLY`) return `GJP_ERR_BOUNDS` without modifying
 * buffers. Caller-owned tensors with `DLPACK_FLAG_BITMASK_IS_COPIED` (and
 * without `DLPACK_FLAG_BITMASK_READ_ONLY`) remain writable because this C API
 * does not invoke their deleter.
 */
int gauss_jacobi_rule_into_dlpack_c(int npts, double alpha, double beta, const char *method,
                                    DLManagedTensorVersioned *x_dst,
                                    DLManagedTensorVersioned *wts_dst);

/**
 * Map nodes and weights from [-1, 1] onto [a, b], consuming host-accessible
 * 1-D contiguous float64 DLPack v1.0 tensors without mutating inputs and
 * returning newly owned 64-byte aligned DLPack v1.0 output tensors.
 */
int gauss_jacobi_scale_dlpack_c(const DLManagedTensorVersioned *x_in,
                                const DLManagedTensorVersioned *wts_in, double alpha, double beta,
                                double a, double b, DLManagedTensorVersioned **x_out,
                                DLManagedTensorVersioned **wts_out);

/** Free a DLPack v1.0 tensor by invoking its deleter (NULL-safe). */
void gjp_dlpack_delete(DLManagedTensorVersioned *tensor);

#ifdef __cplusplus
}
#endif

#endif /* GAUSSJACOBIQUADDLPACK_H */
