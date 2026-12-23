// BEGIN_HEADER
// -----------------------------------------------------------------------------
// Gauss-Jacobi Quadrature Implementation
// Authors: Rohit Goswami <rgoswami[at]ieee.org>
// Source: GaussJacobiQuad Library
// License: MIT
// GitHub Repository: https://github.com/HaoZeke/GaussJacobiQuad
// -----------------------------------------------------------------------------
// END_HEADER
/*
 * CPython extension for GaussJacobiQuad.
 *
 * Calls ISO_C_BINDING C ABI: gauss_jacobi_rule_c / gauss_lobatto_rule_c /
 * gauss_jacobi_ends_c / gauss_jacobi_scale_c / gjp_status_string (same objects
 * as libgjp_cinterp, linked into this module).
 *
 * Dual packaging (both are intentional):
 *
 * 1. Stable ABI (default): Py_LIMITED_API 0x03090000 -> one cp39-abi3 wheel
 *    for CPython 3.9+ GIL builds.
 * 2. Free-threaded (GJP_FULL_API / freethreaded interpreter): full C API +
 *    Py_mod_gil = Py_MOD_GIL_NOT_USED -> cp313t (and later) wheels. Free-threaded
 *    CPython is a different ABI and cannot load abi3.
 *
 * Common: multi-phase PEP 489 init, module state, heap GaussJacobiError,
 * heap DLPackBuffer (DLPack v1.0 "dltensor_versioned" + v0.8 "dltensor").
 */
#define PY_SSIZE_T_CLEAN
/* Limited API only for non-free-threaded / non-full-API builds (before Python.h). */
#if !defined(GJP_FULL_API) && !defined(Py_LIMITED_API)
#  define Py_LIMITED_API 0x03090000
#endif
#include <Python.h>

#include "GaussJacobiQuadCInterp.h"
#include "GaussJacobiQuadDLPack.h"

#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#  include <malloc.h>
#endif

/* ---- 64-byte cache-line aligned heap helpers ---- */
static void *
gjp_aligned64_alloc(size_t nbytes)
{
    if (nbytes == 0)
        return NULL;
#if defined(_WIN32)
    return _aligned_malloc(nbytes, 64);
#elif (defined(_POSIX_C_SOURCE) && _POSIX_C_SOURCE >= 200112L) || defined(__unix__) || defined(__APPLE__)
    void *ptr = NULL;
    if (posix_memalign(&ptr, 64, nbytes) != 0)
        return NULL;
    return ptr;
#else
    return malloc(nbytes);
#endif
}

static void
gjp_aligned64_free(void *ptr)
{
    if (!ptr)
        return;
#if defined(_WIN32)
    _aligned_free(ptr);
#else
    free(ptr);
#endif
}

static int
gjp_dlpack_is_host_accessible(int32_t dev_type)
{
    return dev_type == (int32_t)kDLCPU || dev_type == (int32_t)kDLCUDAHost ||
           dev_type == (int32_t)kDLROCMHost || dev_type == (int32_t)kDLCUDAManaged;
}

/* ---- module state ---- */
typedef struct {
    PyObject *error;        /* heap exception type */
    PyTypeObject *buf_type; /* heap DLPackBuffer type */
} gjp_module_state;

static gjp_module_state *
gjp_state(PyObject *module)
{
    return (gjp_module_state *)PyModule_GetState(module);
}

static int
gjp_traverse(PyObject *module, visitproc visit, void *arg)
{
    gjp_module_state *st = gjp_state(module);
    Py_VISIT(st->error);
    Py_VISIT(st->buf_type);
    return 0;
}

static int
gjp_clear(PyObject *module)
{
    gjp_module_state *st = gjp_state(module);
    Py_CLEAR(st->error);
    Py_CLEAR(st->buf_type);
    return 0;
}

static void
gjp_free(void *module)
{
    gjp_clear((PyObject *)module);
}

/* ---- DLPackBuffer heap type (Stable ABI 3.9 + free-threaded safe) ---- */
typedef struct {
    PyObject_HEAD
    double *data;
    Py_ssize_t len;
} GjpDLPackBufferObject;

typedef struct {
    PyObject *owner; /* NULL when copy=True owns raw_copy directly */
    double *raw_copy;
    int64_t shape[1];
    int64_t strides[1];
} gjp_py_dlpack_ctx;

static void
gjp_dlpack_buf_dealloc(PyObject *self)
{
    GjpDLPackBufferObject *buf = (GjpDLPackBufferObject *)self;
    if (buf->data) {
        gjp_aligned64_free(buf->data);
        buf->data = NULL;
    }
    buf->len = 0;
    PyTypeObject *tp = Py_TYPE(self);
    freefunc tp_free = (freefunc)PyType_GetSlot(tp, Py_tp_free);
    tp_free(self);
    Py_DECREF(tp);
}

static PyObject *
gjp_dlpack_buf_new(PyTypeObject *tp, double *data, Py_ssize_t len)
{
    allocfunc tp_alloc = (allocfunc)PyType_GetSlot(tp, Py_tp_alloc);
    GjpDLPackBufferObject *obj = (GjpDLPackBufferObject *)tp_alloc(tp, 0);
    if (!obj) {
        gjp_aligned64_free(data);
        return NULL;
    }
    obj->data = data;
    obj->len = len;
    return (PyObject *)obj;
}

static void
gjp_py_dlpack_ctx_release(gjp_py_dlpack_ctx *ctx)
{
    if (!ctx)
        return;
    if (ctx->owner) {
        /* PyGILState_Ensure attaches to the main interpreter, so skip it when
         * the runtime is gone. Py_IsFinalizing is only in the 3.13+ stable ABI
         * (and the full API); Limited API 3.9 keeps the initialized check. */
        int skip_decref = 0;
#if !defined(Py_LIMITED_API) || Py_LIMITED_API >= 0x030D0000
        if (!Py_IsInitialized() || Py_IsFinalizing())
            skip_decref = 1;
#else
        if (!Py_IsInitialized())
            skip_decref = 1;
#endif
        if (!skip_decref) {
            PyGILState_STATE gstate = PyGILState_Ensure();
            Py_DECREF(ctx->owner);
            PyGILState_Release(gstate);
        }
    }
    if (ctx->raw_copy) {
        gjp_aligned64_free(ctx->raw_copy);
    }
    free(ctx);
}

static void
gjp_dlpack_v1_deleter(DLManagedTensorVersioned *self)
{
    if (!self)
        return;
    gjp_py_dlpack_ctx_release((gjp_py_dlpack_ctx *)self->manager_ctx);
    free(self);
}

static void
gjp_dlpack_v0_deleter(DLManagedTensor *self)
{
    if (!self)
        return;
    gjp_py_dlpack_ctx_release((gjp_py_dlpack_ctx *)self->manager_ctx);
    free(self);
}

static void
gjp_dlpack_v1_capsule_destructor(PyObject *capsule)
{
    if (PyCapsule_IsValid(capsule, "dltensor_versioned")) {
        DLManagedTensorVersioned *m =
            (DLManagedTensorVersioned *)PyCapsule_GetPointer(capsule, "dltensor_versioned");
        if (m && m->deleter)
            m->deleter(m);
    }
}

static void
gjp_dlpack_v0_capsule_destructor(PyObject *capsule)
{
    if (PyCapsule_IsValid(capsule, "dltensor")) {
        DLManagedTensor *m = (DLManagedTensor *)PyCapsule_GetPointer(capsule, "dltensor");
        if (m && m->deleter)
            m->deleter(m);
    }
}

static PyObject *
gjp_dlpack_buf_dlpack_device(PyObject *self, PyObject *Py_UNUSED(ignored))
{
    (void)self;
    return Py_BuildValue("(ii)", (int)kDLCPU, 0);
}

static PyObject *
gjp_dlpack_buf_dlpack(PyObject *self, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"stream", "max_version", "dl_device", "copy", NULL};
    PyObject *stream_obj = Py_None;
    PyObject *max_version_obj = Py_None;
    PyObject *dl_device_obj = Py_None;
    PyObject *copy_obj = Py_None;
    GjpDLPackBufferObject *buf = (GjpDLPackBufferObject *)self;
    int use_v1 = 0;
    int do_copy = 0;
    double *export_ptr = buf->data;
    gjp_py_dlpack_ctx *ctx = NULL;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "|OOOO:__dlpack__", kwlist, &stream_obj,
                                     &max_version_obj, &dl_device_obj, &copy_obj))
        return NULL;
    (void)stream_obj;

    if (dl_device_obj != Py_None) {
        if (!PyTuple_Check(dl_device_obj) || PyTuple_Size(dl_device_obj) != 2) {
            PyErr_SetString(PyExc_TypeError, "dl_device must be a (device_type, device_id) tuple");
            return NULL;
        }
        long dev_type = PyLong_AsLong(PyTuple_GetItem(dl_device_obj, 0));
        if (dev_type == -1 && PyErr_Occurred())
            return NULL;
        long dev_id = PyLong_AsLong(PyTuple_GetItem(dl_device_obj, 1));
        if (dev_id == -1 && PyErr_Occurred())
            return NULL;
        if (dev_type != (long)kDLCPU || dev_id != 0) {
            PyErr_Format(PyExc_BufferError,
                         "DLPackBuffer resides on CPU (1, 0); cannot export directly to dl_device=(%ld, %ld)",
                         dev_type, dev_id);
            return NULL;
        }
    }

    if (max_version_obj != Py_None) {
        if (!PyTuple_Check(max_version_obj) || PyTuple_Size(max_version_obj) != 2) {
            PyErr_SetString(PyExc_TypeError, "max_version must be a (major, minor) tuple or None");
            return NULL;
        }
        long maj = PyLong_AsLong(PyTuple_GetItem(max_version_obj, 0));
        if (maj == -1 && PyErr_Occurred())
            return NULL;
        long min = PyLong_AsLong(PyTuple_GetItem(max_version_obj, 1));
        if (min == -1 && PyErr_Occurred())
            return NULL;
        if (maj < 0 || min < 0) {
            PyErr_SetString(PyExc_ValueError, "max_version components must be non-negative");
            return NULL;
        }
        use_v1 = (maj >= 1);
    }

    if (copy_obj != Py_None) {
        int truth = PyObject_IsTrue(copy_obj);
        if (truth < 0)
            return NULL;
        do_copy = truth;
    }

    ctx = (gjp_py_dlpack_ctx *)calloc(1, sizeof(gjp_py_dlpack_ctx));
    if (!ctx)
        return PyErr_NoMemory();
    ctx->shape[0] = (int64_t)buf->len;
    ctx->strides[0] = 1;

    if (do_copy) {
        size_t nbytes = (size_t)buf->len * sizeof(double);
        ctx->raw_copy = (double *)gjp_aligned64_alloc(nbytes);
        if (!ctx->raw_copy) {
            free(ctx);
            return PyErr_NoMemory();
        }
        memcpy(ctx->raw_copy, buf->data, nbytes);
        export_ptr = ctx->raw_copy;
    } else {
        Py_INCREF(self);
        ctx->owner = self;
    }

    if (use_v1) {
        DLManagedTensorVersioned *m =
            (DLManagedTensorVersioned *)calloc(1, sizeof(DLManagedTensorVersioned));
        if (!m) {
            gjp_py_dlpack_ctx_release(ctx);
            return PyErr_NoMemory();
        }
        m->version.major = DLPACK_MAJOR_VERSION;
        m->version.minor = DLPACK_MINOR_VERSION;
        m->manager_ctx = ctx;
        m->deleter = gjp_dlpack_v1_deleter;
        m->flags = do_copy ? DLPACK_FLAG_BITMASK_IS_COPIED : 0ULL;
        m->dl_tensor.data = export_ptr;
        m->dl_tensor.device.device_type = kDLCPU;
        m->dl_tensor.device.device_id = 0;
        m->dl_tensor.ndim = 1;
        m->dl_tensor.dtype.code = (uint8_t)kDLFloat;
        m->dl_tensor.dtype.bits = 64U;
        m->dl_tensor.dtype.lanes = 1U;
        m->dl_tensor.shape = ctx->shape;
        m->dl_tensor.strides = ctx->strides;
        m->dl_tensor.byte_offset = 0ULL;

        PyObject *cap =
            PyCapsule_New(m, "dltensor_versioned", gjp_dlpack_v1_capsule_destructor);
        if (!cap) {
            m->deleter(m);
            return NULL;
        }
        return cap;
    } else {
        DLManagedTensor *m = (DLManagedTensor *)calloc(1, sizeof(DLManagedTensor));
        if (!m) {
            gjp_py_dlpack_ctx_release(ctx);
            return PyErr_NoMemory();
        }
        m->manager_ctx = ctx;
        m->deleter = gjp_dlpack_v0_deleter;
        m->dl_tensor.data = export_ptr;
        m->dl_tensor.device.device_type = kDLCPU;
        m->dl_tensor.device.device_id = 0;
        m->dl_tensor.ndim = 1;
        m->dl_tensor.dtype.code = (uint8_t)kDLFloat;
        m->dl_tensor.dtype.bits = 64U;
        m->dl_tensor.dtype.lanes = 1U;
        m->dl_tensor.shape = ctx->shape;
        m->dl_tensor.strides = ctx->strides;
        m->dl_tensor.byte_offset = 0ULL;

        PyObject *cap = PyCapsule_New(m, "dltensor", gjp_dlpack_v0_capsule_destructor);
        if (!cap) {
            m->deleter(m);
            return NULL;
        }
        return cap;
    }
}

static PyObject *
gjp_dlpack_buf_repr(PyObject *self)
{
    GjpDLPackBufferObject *buf = (GjpDLPackBufferObject *)self;
    return PyUnicode_FromFormat("DLPackBuffer(shape=(%zd,), dtype='float64', device=(1, 0))",
                                buf->len);
}

static PyObject *
gjp_dlpack_buf_get_shape(PyObject *self, void *closure)
{
    GjpDLPackBufferObject *buf = (GjpDLPackBufferObject *)self;
    (void)closure;
    return Py_BuildValue("(n)", buf->len);
}

static PyObject *
gjp_dlpack_buf_get_ndim(PyObject *self, void *closure)
{
    (void)self;
    (void)closure;
    return PyLong_FromLong(1);
}

static PyObject *
gjp_dlpack_buf_get_size(PyObject *self, void *closure)
{
    GjpDLPackBufferObject *buf = (GjpDLPackBufferObject *)self;
    (void)closure;
    return PyLong_FromSsize_t(buf->len);
}

static PyObject *
gjp_dlpack_buf_get_nbytes(PyObject *self, void *closure)
{
    GjpDLPackBufferObject *buf = (GjpDLPackBufferObject *)self;
    (void)closure;
    return PyLong_FromSsize_t(buf->len * (Py_ssize_t)sizeof(double));
}

static PyObject *
gjp_dlpack_buf_get_dtype(PyObject *self, void *closure)
{
    (void)self;
    (void)closure;
    return PyUnicode_FromString("float64");
}

static PyObject *
gjp_dlpack_buf_get_data_ptr(PyObject *self, void *closure)
{
    GjpDLPackBufferObject *buf = (GjpDLPackBufferObject *)self;
    (void)closure;
    return PyLong_FromVoidPtr((void *)buf->data);
}

static PyMethodDef gjp_dlpack_buf_methods[] = {
    {"__dlpack__", (PyCFunction)gjp_dlpack_buf_dlpack, METH_VARARGS | METH_KEYWORDS,
     "__dlpack__(*, stream=None, max_version=None, dl_device=None, copy=None) -> capsule\n"
     "Export zero-copy DLPack v1.0 ('dltensor_versioned') or v0.8 ('dltensor') capsule."},
    {"__dlpack_device__", gjp_dlpack_buf_dlpack_device, METH_NOARGS,
     "__dlpack_device__() -> (1, 0) (kDLCPU, device 0)"},
    {NULL, NULL, 0, NULL},
};

static PyGetSetDef gjp_dlpack_buf_getset[] = {
    {"shape", gjp_dlpack_buf_get_shape, NULL, "1-D buffer shape tuple (n,).", NULL},
    {"ndim", gjp_dlpack_buf_get_ndim, NULL, "Number of dimensions (always 1).", NULL},
    {"size", gjp_dlpack_buf_get_size, NULL, "Number of float64 elements.", NULL},
    {"nbytes", gjp_dlpack_buf_get_nbytes, NULL, "Buffer size in bytes.", NULL},
    {"dtype", gjp_dlpack_buf_get_dtype, NULL, "Element dtype name ('float64').", NULL},
    {"data_ptr", gjp_dlpack_buf_get_data_ptr, NULL, "Base address of 64-byte aligned data.", NULL},
    {NULL, NULL, NULL, NULL, NULL},
};

static PyObject *
gjp_dlpack_buf_new_py(PyTypeObject *subtype, PyObject *args, PyObject *kwargs)
{
    (void)subtype;
    (void)args;
    (void)kwargs;
    PyErr_SetString(PyExc_TypeError,
                    "cannot create 'gauss_jacobi_quad._core.DLPackBuffer' instances directly");
    return NULL;
}

static PyType_Slot gjp_dlpack_buf_slots[] = {
    {Py_tp_doc, (void *)"Zero-copy 64-byte aligned 1-D float64 CPU buffer exporting DLPack v1.0/v0.8."},
    {Py_tp_new, (void *)gjp_dlpack_buf_new_py},
    {Py_tp_dealloc, (void *)gjp_dlpack_buf_dealloc},
    {Py_tp_repr, (void *)gjp_dlpack_buf_repr},
    {Py_tp_methods, (void *)gjp_dlpack_buf_methods},
    {Py_tp_getset, (void *)gjp_dlpack_buf_getset},
    {0, NULL},
};

static PyType_Spec gjp_dlpack_buf_spec = {
    "gauss_jacobi_quad._core.DLPackBuffer",
    sizeof(GjpDLPackBufferObject),
    0,
    Py_TPFLAGS_DEFAULT,
    gjp_dlpack_buf_slots,
};

/* ---- DLPack consumer helper (v1.0 "dltensor_versioned" + v0.8 "dltensor") ---- */
typedef struct {
    double *data;
    Py_ssize_t len;
    DLManagedTensorVersioned *v1;
    DLManagedTensor *v0;
} gjp_dlpack_view;

static void
gjp_dlpack_view_release(gjp_dlpack_view *view)
{
    if (view->v1) {
        if (view->v1->deleter)
            view->v1->deleter(view->v1);
        view->v1 = NULL;
    }
    if (view->v0) {
        if (view->v0->deleter)
            view->v0->deleter(view->v0);
        view->v0 = NULL;
    }
    view->data = NULL;
    view->len = 0;
}

static int
gjp_dlpack_validate_tensor(const DLTensor *t, const char *caller, double **ptr_out,
                           Py_ssize_t *len_out)
{
    if (!gjp_dlpack_is_host_accessible((int32_t)t->device.device_type)) {
        PyErr_Format(
            PyExc_ValueError,
            "%s requires host-accessible CPU/pinned tensors; got dl_device=(%d, %d). "
            "Move to CPU explicitly first (silent GPU-to-CPU transfers are disabled).",
            caller, (int)t->device.device_type, (int)t->device.device_id);
        return -1;
    }
    if (t->ndim != 1 || t->shape == NULL) {
        PyErr_SetString(PyExc_TypeError, "DLPack input must be a 1-D tensor");
        return -1;
    }
    if (t->dtype.code != (uint8_t)kDLFloat || t->dtype.bits != 64U || t->dtype.lanes != 1U) {
        PyErr_SetString(PyExc_ValueError, "DLPack input must have float64 dtype");
        return -1;
    }
    int64_t n64 = t->shape[0];
    if (n64 < 0 || n64 > (int64_t)INT_MAX) {
        PyErr_SetString(PyExc_ValueError, "DLPack input length exceeds INT_MAX");
        return -1;
    }
    if (n64 > 0 && t->data == NULL) {
        PyErr_SetString(PyExc_ValueError, "DLPack input has NULL data pointer");
        return -1;
    }
    if (t->strides != NULL && n64 > 1 && t->strides[0] != 1) {
        PyErr_SetString(PyExc_ValueError, "DLPack input must be 1-D contiguous (stride == 1)");
        return -1;
    }
    if (n64 > 0) {
        uintptr_t base = (uintptr_t)t->data;
        if (t->byte_offset > (uint64_t)(UINTPTR_MAX - base)) {
            PyErr_SetString(PyExc_ValueError, "DLPack input byte_offset overflows address space");
            return -1;
        }
        uintptr_t addr = base + (uintptr_t)t->byte_offset;
        if ((addr % sizeof(double)) != 0U) {
            PyErr_SetString(PyExc_ValueError, "DLPack input data+byte_offset must be 8-byte aligned");
            return -1;
        }
        /* 32-bit size_t / Py_ssize_t: INT_MAX elements still overflow n * sizeof(double). */
        if ((uint64_t)n64 > (uint64_t)(SIZE_MAX / sizeof(double)) ||
            (uint64_t)n64 > (uint64_t)(PY_SSIZE_T_MAX / sizeof(double))) {
            PyErr_SetString(PyExc_ValueError,
                            "DLPack input length overflows size_t or Py_ssize_t");
            return -1;
        }
        size_t nbytes = (size_t)n64 * sizeof(double);
        if (nbytes > (size_t)(UINTPTR_MAX - addr)) {
            PyErr_SetString(PyExc_ValueError, "DLPack input byte range overflows address space");
            return -1;
        }
        *ptr_out = (double *)(void *)((unsigned char *)t->data + (size_t)t->byte_offset);
    } else {
        *ptr_out = NULL;
    }
    *len_out = (Py_ssize_t)n64;
    return 0;
}

/* In-place consumers must not write a v0.8 tensor whose writability is unknown.
 * DLPack v0.8 has no READ_ONLY / IS_COPIED flags. PyMemoryView_FromObject is in
 * the stable ABI since 3.3 (safe under Py_LIMITED_API 0x03090000). */
static int
gjp_dlpack_v0_require_mutable(PyObject *obj, const char *caller, gjp_dlpack_view *view)
{
    int readonly = 1;
    PyObject *mv = PyMemoryView_FromObject(obj);
    if (!mv) {
        if (!PyErr_ExceptionMatches(PyExc_TypeError) &&
            !PyErr_ExceptionMatches(PyExc_BufferError)) {
            gjp_dlpack_view_release(view);
            return -1;
        }
        PyErr_Clear();
    } else {
        PyObject *ro = PyObject_GetAttrString(mv, "readonly");
        Py_DECREF(mv);
        if (!ro) {
            gjp_dlpack_view_release(view);
            return -1;
        }
        int truth = PyObject_IsTrue(ro);
        Py_DECREF(ro);
        if (truth < 0) {
            gjp_dlpack_view_release(view);
            return -1;
        }
        readonly = truth;
    }
    if (readonly) {
        gjp_dlpack_view_release(view);
        PyErr_Format(PyExc_ValueError,
                     "%s refuses to mutate an unverified or read-only DLPack v0.8 tensor in place",
                     caller);
        return -1;
    }
    return 0;
}

/* Request a capsule. Writable imports ask for copy=False so a producer that
 * honors it does not hand back an IS_COPIED buffer. TypeError on copy= or
 * max_version= falls through to the older signatures. */
static PyObject *
gjp_dlpack_call_export(PyObject *dlpack_fn, int require_writable)
{
    PyObject *empty_args = PyTuple_New(0);
    PyObject *cap = NULL;
    if (!empty_args)
        return NULL;

    if (require_writable) {
        PyObject *kw = Py_BuildValue("{s:(ii),s:O}", "max_version", 1, 0, "copy", Py_False);
        if (!kw) {
            Py_DECREF(empty_args);
            return NULL;
        }
        cap = PyObject_Call(dlpack_fn, empty_args, kw);
        Py_DECREF(kw);
        if (!cap && PyErr_ExceptionMatches(PyExc_TypeError)) {
            PyErr_Clear();
            kw = Py_BuildValue("{s:(ii)}", "max_version", 1, 0);
            if (!kw) {
                Py_DECREF(empty_args);
                return NULL;
            }
            cap = PyObject_Call(dlpack_fn, empty_args, kw);
            Py_DECREF(kw);
        }
    } else {
        PyObject *kw = Py_BuildValue("{s:(ii)}", "max_version", 1, 0);
        if (!kw) {
            Py_DECREF(empty_args);
            return NULL;
        }
        cap = PyObject_Call(dlpack_fn, empty_args, kw);
        Py_DECREF(kw);
    }
    if (!cap && PyErr_ExceptionMatches(PyExc_TypeError)) {
        PyErr_Clear();
        cap = PyObject_Call(dlpack_fn, empty_args, NULL);
    }
    Py_DECREF(empty_args);
    return cap;
}

static int
gjp_dlpack_acquire_view(PyObject *obj, int require_writable, const char *caller,
                        gjp_dlpack_view *view)
{
    memset(view, 0, sizeof(*view));

    /* Fast device pre-check before minting a DLPack capsule. Compare the
     * device type as a long: truncating to int32_t would accept values such
     * as kDLCPU + 2^32. */
    if (PyObject_HasAttrString(obj, "__dlpack_device__")) {
        PyObject *dev = PyObject_CallMethod(obj, "__dlpack_device__", NULL);
        if (!dev)
            return -1;
        if (!PyTuple_Check(dev) || PyTuple_Size(dev) != 2) {
            Py_DECREF(dev);
            PyErr_SetString(PyExc_TypeError, "__dlpack_device__() did not return a 2-tuple");
            return -1;
        }
        long dev_type = PyLong_AsLong(PyTuple_GetItem(dev, 0));
        if (dev_type == -1 && PyErr_Occurred()) {
            Py_DECREF(dev);
            return -1;
        }
        long dev_id = PyLong_AsLong(PyTuple_GetItem(dev, 1));
        if (dev_id == -1 && PyErr_Occurred()) {
            Py_DECREF(dev);
            return -1;
        }
        Py_DECREF(dev);
        if (dev_type != (long)kDLCPU && dev_type != (long)kDLCUDAHost &&
            dev_type != (long)kDLROCMHost && dev_type != (long)kDLCUDAManaged) {
            PyErr_Format(
                PyExc_ValueError,
                "%s requires host-accessible CPU/pinned tensors; got dl_device=(%ld, %ld). "
                "Move to CPU explicitly first (silent GPU-to-CPU transfers are disabled).",
                caller, dev_type, dev_id);
            return -1;
        }
    }

    PyObject *dlpack_fn = PyObject_GetAttrString(obj, "__dlpack__");
    if (!dlpack_fn) {
        PyErr_SetString(PyExc_TypeError, "object does not implement the __dlpack__ protocol");
        return -1;
    }

    PyObject *cap = gjp_dlpack_call_export(dlpack_fn, require_writable);
    Py_DECREF(dlpack_fn);
    if (!cap)
        return -1;

    if (PyCapsule_IsValid(cap, "dltensor_versioned")) {
        DLManagedTensorVersioned *m =
            (DLManagedTensorVersioned *)PyCapsule_GetPointer(cap, "dltensor_versioned");
        /* DLPack Python spec: rename only. The producer destructor no-ops once
         * the name is no longer "dltensor_versioned"; the consumer calls deleter. */
        if (!m || PyCapsule_SetName(cap, "used_dltensor_versioned") < 0) {
            Py_DECREF(cap);
            return -1;
        }
        Py_DECREF(cap);
        view->v1 = m;
        {
            uint32_t major = m->version.major;
            if (major != (uint32_t)DLPACK_MAJOR_VERSION) {
                gjp_dlpack_view_release(view);
                PyErr_Format(PyExc_ValueError, "unsupported DLPack major version %u",
                             (unsigned)major);
                return -1;
            }
        }
        if (require_writable &&
            ((m->flags & (DLPACK_FLAG_BITMASK_READ_ONLY | DLPACK_FLAG_BITMASK_IS_COPIED)) !=
             0ULL)) {
            int copied = (m->flags & DLPACK_FLAG_BITMASK_IS_COPIED) != 0ULL;
            gjp_dlpack_view_release(view);
            if (copied) {
                PyErr_Format(PyExc_ValueError,
                             "%s cannot mutate a copied DLPack tensor in place", caller);
            } else {
                PyErr_Format(PyExc_ValueError,
                             "%s requires writable DLPack destination buffers", caller);
            }
            return -1;
        }
        if (gjp_dlpack_validate_tensor(&m->dl_tensor, caller, &view->data, &view->len) < 0) {
            gjp_dlpack_view_release(view);
            return -1;
        }
        return 0;
    }

    if (PyCapsule_IsValid(cap, "dltensor")) {
        DLManagedTensor *m = (DLManagedTensor *)PyCapsule_GetPointer(cap, "dltensor");
        if (!m || PyCapsule_SetName(cap, "used_dltensor") < 0) {
            Py_DECREF(cap);
            return -1;
        }
        Py_DECREF(cap);
        view->v0 = m;
        if (gjp_dlpack_validate_tensor(&m->dl_tensor, caller, &view->data, &view->len) < 0) {
            gjp_dlpack_view_release(view);
            return -1;
        }
        if (require_writable && gjp_dlpack_v0_require_mutable(obj, caller, view) < 0)
            return -1;
        return 0;
    }

    Py_DECREF(cap);
    PyErr_SetString(PyExc_TypeError,
                    "__dlpack__() did not return a valid 'dltensor_versioned' or 'dltensor' capsule");
    return -1;
}

/* ---- helpers ---- */
static PyObject *
gjp_set_error(PyObject *module, int status, const char *method)
{
    gjp_module_state *st = gjp_state(module);
    const char *msg = gjp_status_string(status);
    if (!msg)
        msg = "unknown status";
    if (method && method[0])
        return PyErr_Format(st->error, "%s (status=%d, method=%s)", msg, status, method);
    return PyErr_Format(st->error, "%s (status=%d)", msg, status);
}

static int
gjp_parse_method(PyObject *method_obj, const char **method_out, PyObject **method_bytes_out)
{
    *method_bytes_out = NULL;
    if (method_obj == Py_None) {
        *method_out = "";
        return 0;
    }
    if (PyUnicode_Check(method_obj)) {
#if defined(Py_LIMITED_API) && Py_LIMITED_API < 0x030A0000
        /* PyUnicode_AsUTF8 is not in the 3.9 Limited API surface */
        PyObject *bytes = PyUnicode_AsUTF8String(method_obj);
        if (!bytes)
            return -1;
        const char *m = PyBytes_AsString(bytes);
        if (!m) {
            Py_DECREF(bytes);
            return -1;
        }
        *method_bytes_out = bytes;
        *method_out = (strcmp(m, "auto") == 0) ? "" : m;
#else
        const char *m = PyUnicode_AsUTF8(method_obj);
        if (!m)
            return -1;
        *method_out = (strcmp(m, "auto") == 0) ? "" : m;
#endif
        return 0;
    }
    PyErr_SetString(PyExc_TypeError, "method must be str or None");
    return -1;
}

/*
 * rule_dlpack(npts, alpha, beta, method=None) -> (DLPackBuffer, DLPackBuffer)
 * Zero-copy, 64-byte aligned DLPack v1.0 / v0.8 producer.
 */
static PyObject *
gjp_rule_dlpack(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"npts", "alpha", "beta", "method", NULL};
    Py_ssize_t npts_ss = 0;
    double alpha = 0.0, beta = 0.0;
    const char *method = NULL;
    PyObject *method_obj = Py_None;
    PyObject *method_bytes = NULL;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "ndd|O:rule_dlpack", kwlist, &npts_ss, &alpha,
                                     &beta, &method_obj))
        return NULL;

    if (npts_ss <= 0 || npts_ss > (Py_ssize_t)INT_MAX ||
        (size_t)npts_ss > (size_t)PY_SSIZE_T_MAX / sizeof(double)) {
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);
    }

    if (gjp_parse_method(method_obj, &method, &method_bytes) < 0)
        return NULL;

    int npts = (int)npts_ss;
    size_t nbytes = (size_t)npts_ss * sizeof(double);
    double *x = (double *)gjp_aligned64_alloc(nbytes);
    double *w = (double *)gjp_aligned64_alloc(nbytes);
    if (!x || !w) {
        gjp_aligned64_free(x);
        gjp_aligned64_free(w);
        Py_XDECREF(method_bytes);
        return PyErr_NoMemory();
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_jacobi_rule_c(npts, alpha, beta, x, w, method ? method : "");
    Py_END_ALLOW_THREADS

    if (status != GJP_OK) {
        gjp_aligned64_free(x);
        gjp_aligned64_free(w);
        PyObject *err = gjp_set_error(module, status, method && method[0] ? method : "auto");
        Py_XDECREF(method_bytes);
        return err;
    }
    Py_XDECREF(method_bytes);

    gjp_module_state *st = gjp_state(module);
    PyObject *x_buf = gjp_dlpack_buf_new(st->buf_type, x, npts_ss);
    if (!x_buf) {
        gjp_aligned64_free(w);
        return NULL;
    }
    PyObject *w_buf = gjp_dlpack_buf_new(st->buf_type, w, npts_ss);
    if (!w_buf) {
        Py_DECREF(x_buf);
        return NULL;
    }

    PyObject *pair = PyTuple_Pack(2, x_buf, w_buf);
    Py_DECREF(x_buf);
    Py_DECREF(w_buf);
    return pair;
}

/*
 * rule_into_dlpack(npts, alpha, beta, x_out, w_out, method=None) -> None
 * Zero-allocation write directly into caller-owned host-accessible 1-D
 * contiguous writable float64 DLPack buffers (kDLCPU / kDLCUDAHost /
 * kDLROCMHost / kDLCUDAManaged) for pinned async GPU DMA pipelines.
 */
static PyObject *
gjp_rule_into_dlpack(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"npts", "alpha", "beta", "x_out", "w_out", "method", NULL};
    Py_ssize_t npts_ss = 0;
    double alpha = 0.0, beta = 0.0;
    PyObject *x_obj = NULL;
    PyObject *w_obj = NULL;
    PyObject *method_obj = Py_None;
    const char *method = NULL;
    PyObject *method_bytes = NULL;
    gjp_dlpack_view xv, wv;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "nddOO|O:rule_into_dlpack", kwlist, &npts_ss,
                                     &alpha, &beta, &x_obj, &w_obj, &method_obj))
        return NULL;

    if (npts_ss <= 0 || npts_ss > (Py_ssize_t)INT_MAX)
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);

    if (gjp_parse_method(method_obj, &method, &method_bytes) < 0)
        return NULL;

    if (gjp_dlpack_acquire_view(x_obj, 1, "gauss_jacobi_into", &xv) < 0) {
        Py_XDECREF(method_bytes);
        return NULL;
    }
    if (gjp_dlpack_acquire_view(w_obj, 1, "gauss_jacobi_into", &wv) < 0) {
        gjp_dlpack_view_release(&xv);
        Py_XDECREF(method_bytes);
        return NULL;
    }

    if (xv.len != npts_ss || wv.len != npts_ss) {
        Py_ssize_t xlen = xv.len;
        Py_ssize_t wlen = wv.len;
        gjp_dlpack_view_release(&xv);
        gjp_dlpack_view_release(&wv);
        Py_XDECREF(method_bytes);
        PyErr_Format(PyExc_ValueError,
                     "x_out (len=%zd) and w_out (len=%zd) must match npts=%zd",
                     xlen, wlen, npts_ss);
        return NULL;
    }

    /* Reject overlapping output buffers before passing to Fortran */
    {
        uintptr_t xa = (uintptr_t)xv.data;
        uintptr_t wa = (uintptr_t)wv.data;
        uintptr_t span = (uintptr_t)((size_t)npts_ss * sizeof(double));
        if ((xa < wa + span) && (wa < xa + span)) {
            gjp_dlpack_view_release(&xv);
            gjp_dlpack_view_release(&wv);
            Py_XDECREF(method_bytes);
            PyErr_SetString(PyExc_ValueError, "x_out and w_out buffers must not overlap");
            return NULL;
        }
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_jacobi_rule_c((int)npts_ss, alpha, beta, xv.data, wv.data,
                                 method ? method : "");
    Py_END_ALLOW_THREADS

    gjp_dlpack_view_release(&xv);
    gjp_dlpack_view_release(&wv);

    if (status != GJP_OK) {
        PyObject *err = gjp_set_error(module, status, method && method[0] ? method : "auto");
        Py_XDECREF(method_bytes);
        return err;
    }
    Py_XDECREF(method_bytes);
    Py_RETURN_NONE;
}

/*
 * scale_dlpack(nodes, weights, alpha, beta, a, b) -> (DLPackBuffer, DLPackBuffer)
 * Consumes any host-accessible 1-D contiguous float64 __dlpack__ producer
 * directly without mutating inputs or copying through Python bytes.
 */
static PyObject *
gjp_scale_dlpack(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"nodes", "weights", "alpha", "beta", "a", "b", NULL};
    PyObject *nodes_obj = NULL;
    PyObject *weights_obj = NULL;
    double alpha = 0.0, beta = 0.0, a = 0.0, b = 0.0;
    gjp_dlpack_view xv, wv;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "OOdddd:scale_dlpack", kwlist, &nodes_obj,
                                     &weights_obj, &alpha, &beta, &a, &b))
        return NULL;

    if (gjp_dlpack_acquire_view(nodes_obj, 0, "gauss_jacobi_scale", &xv) < 0)
        return NULL;
    if (gjp_dlpack_acquire_view(weights_obj, 0, "gauss_jacobi_scale", &wv) < 0) {
        gjp_dlpack_view_release(&xv);
        return NULL;
    }

    if (xv.len != wv.len) {
        gjp_dlpack_view_release(&xv);
        gjp_dlpack_view_release(&wv);
        PyErr_SetString(PyExc_ValueError, "nodes and weights must have the same length");
        return NULL;
    }
    if (xv.len <= 0) {
        gjp_dlpack_view_release(&xv);
        gjp_dlpack_view_release(&wv);
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);
    }

    Py_ssize_t n = xv.len;
    size_t nbytes = (size_t)n * sizeof(double);
    double *x = (double *)gjp_aligned64_alloc(nbytes);
    double *w = (double *)gjp_aligned64_alloc(nbytes);
    if (!x || !w) {
        gjp_aligned64_free(x);
        gjp_aligned64_free(w);
        gjp_dlpack_view_release(&xv);
        gjp_dlpack_view_release(&wv);
        return PyErr_NoMemory();
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    memcpy(x, xv.data, nbytes);
    memcpy(w, wv.data, nbytes);
    status = gauss_jacobi_scale_c((int)n, alpha, beta, a, b, x, w);
    Py_END_ALLOW_THREADS

    gjp_dlpack_view_release(&xv);
    gjp_dlpack_view_release(&wv);

    if (status != GJP_OK) {
        gjp_aligned64_free(x);
        gjp_aligned64_free(w);
        return gjp_set_error(module, status, NULL);
    }

    gjp_module_state *st = gjp_state(module);
    PyObject *x_buf = gjp_dlpack_buf_new(st->buf_type, x, n);
    if (!x_buf) {
        gjp_aligned64_free(w);
        return NULL;
    }
    PyObject *w_buf = gjp_dlpack_buf_new(st->buf_type, w, n);
    if (!w_buf) {
        Py_DECREF(x_buf);
        return NULL;
    }

    PyObject *pair = PyTuple_Pack(2, x_buf, w_buf);
    Py_DECREF(x_buf);
    Py_DECREF(w_buf);
    return pair;
}

/*
 * rule(npts, alpha, beta, method=None) -> (nodes: list[float], weights: list[float])
 */
static PyObject *
gjp_rule(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"npts", "alpha", "beta", "method", NULL};
    Py_ssize_t npts_ss = 0;
    double alpha = 0.0, beta = 0.0;
    const char *method = NULL;
    PyObject *method_obj = Py_None;
    PyObject *method_bytes = NULL;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "ndd|O:rule", kwlist, &npts_ss, &alpha, &beta,
                                     &method_obj))
        return NULL;

    if (npts_ss <= 0 || npts_ss > (Py_ssize_t)INT_MAX) {
        return gjp_set_error(module, GJP_ERR_NPTS, method);
    }

    if (gjp_parse_method(method_obj, &method, &method_bytes) < 0)
        return NULL;

    int npts = (int)npts_ss;
    double *x = (double *)PyMem_Malloc((size_t)npts * sizeof(double));
    double *w = (double *)PyMem_Malloc((size_t)npts * sizeof(double));
    if (!x || !w) {
        PyMem_Free(x);
        PyMem_Free(w);
        Py_XDECREF(method_bytes);
        return PyErr_NoMemory();
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_jacobi_rule_c(npts, alpha, beta, x, w, method ? method : "");
    Py_END_ALLOW_THREADS

    if (status != GJP_OK) {
        PyMem_Free(x);
        PyMem_Free(w);
        PyObject *err = gjp_set_error(module, status, method && method[0] ? method : "auto");
        Py_XDECREF(method_bytes);
        return err;
    }

    PyObject *x_list = PyList_New(npts);
    PyObject *w_list = PyList_New(npts);
    if (!x_list || !w_list) {
        Py_XDECREF(x_list);
        Py_XDECREF(w_list);
        PyMem_Free(x);
        PyMem_Free(w);
        Py_XDECREF(method_bytes);
        return NULL;
    }

    for (int i = 0; i < npts; i++) {
        PyObject *xv = PyFloat_FromDouble(x[i]);
        PyObject *wv = PyFloat_FromDouble(w[i]);
        if (!xv || !wv) {
            Py_XDECREF(xv);
            Py_XDECREF(wv);
            Py_DECREF(x_list);
            Py_DECREF(w_list);
            PyMem_Free(x);
            PyMem_Free(w);
            Py_XDECREF(method_bytes);
            return NULL;
        }
        if (PyList_SetItem(x_list, i, xv) < 0 || PyList_SetItem(w_list, i, wv) < 0) {
            Py_DECREF(x_list);
            Py_DECREF(w_list);
            PyMem_Free(x);
            PyMem_Free(w);
            Py_XDECREF(method_bytes);
            return NULL;
        }
    }

    PyMem_Free(x);
    PyMem_Free(w);
    Py_XDECREF(method_bytes);

    PyObject *pair = PyTuple_Pack(2, x_list, w_list);
    Py_DECREF(x_list);
    Py_DECREF(w_list);
    return pair;
}

/*
 * scale(nodes, weights, alpha, beta, a, b) -> (nodes, weights) on [a, b].
 * Weights gain ((b-a)/2)**(alpha+beta+1) for (b-t)**alpha * (t-a)**beta.
 */
static PyObject *
gjp_scale(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"nodes", "weights", "alpha", "beta", "a", "b", NULL};
    PyObject *nodes_obj = NULL;
    PyObject *weights_obj = NULL;
    double alpha = 0.0, beta = 0.0, a = 0.0, b = 0.0;
    Py_ssize_t n, nw, i;
    double *x = NULL;
    double *w = NULL;
    int status;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "OOdddd:scale", kwlist, &nodes_obj, &weights_obj,
                                     &alpha, &beta, &a, &b))
        return NULL;

    n = PySequence_Size(nodes_obj);
    nw = PySequence_Size(weights_obj);
    if (n < 0 || nw < 0) {
        PyErr_SetString(PyExc_TypeError, "nodes and weights must be sequences");
        return NULL;
    }
    if (n != nw) {
        PyErr_SetString(PyExc_ValueError, "nodes and weights must have the same length");
        return NULL;
    }
    if (n <= 0 || n > (Py_ssize_t)INT_MAX)
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);

    x = (double *)PyMem_Malloc((size_t)n * sizeof(double));
    w = (double *)PyMem_Malloc((size_t)n * sizeof(double));
    if (!x || !w) {
        PyMem_Free(x);
        PyMem_Free(w);
        return PyErr_NoMemory();
    }

    for (i = 0; i < n; i++) {
        PyObject *xi = PySequence_GetItem(nodes_obj, i);
        PyObject *wi = PySequence_GetItem(weights_obj, i);
        if (!xi || !wi) {
            Py_XDECREF(xi);
            Py_XDECREF(wi);
            PyMem_Free(x);
            PyMem_Free(w);
            return NULL;
        }
        x[i] = PyFloat_AsDouble(xi);
        w[i] = PyFloat_AsDouble(wi);
        Py_DECREF(xi);
        Py_DECREF(wi);
        if (PyErr_Occurred()) {
            PyMem_Free(x);
            PyMem_Free(w);
            return NULL;
        }
    }

    Py_BEGIN_ALLOW_THREADS
    status = gauss_jacobi_scale_c((int)n, alpha, beta, a, b, x, w);
    Py_END_ALLOW_THREADS

    if (status != GJP_OK) {
        PyMem_Free(x);
        PyMem_Free(w);
        return gjp_set_error(module, status, NULL);
    }

    PyObject *x_list = PyList_New(n);
    PyObject *w_list = PyList_New(n);
    if (!x_list || !w_list) {
        Py_XDECREF(x_list);
        Py_XDECREF(w_list);
        PyMem_Free(x);
        PyMem_Free(w);
        return NULL;
    }
    for (i = 0; i < n; i++) {
        PyObject *xv = PyFloat_FromDouble(x[i]);
        PyObject *wv = PyFloat_FromDouble(w[i]);
        if (!xv || !wv) {
            Py_XDECREF(xv);
            Py_XDECREF(wv);
            Py_DECREF(x_list);
            Py_DECREF(w_list);
            PyMem_Free(x);
            PyMem_Free(w);
            return NULL;
        }
        if (PyList_SetItem(x_list, i, xv) < 0 || PyList_SetItem(w_list, i, wv) < 0) {
            Py_DECREF(x_list);
            Py_DECREF(w_list);
            PyMem_Free(x);
            PyMem_Free(w);
            return NULL;
        }
    }
    PyMem_Free(x);
    PyMem_Free(w);
    PyObject *pair = PyTuple_Pack(2, x_list, w_list);
    Py_DECREF(x_list);
    Py_DECREF(w_list);
    return pair;
}

static PyObject *
gjp_status_string_py(PyObject *module, PyObject *args)
{
    int status;
    (void)module;
    if (!PyArg_ParseTuple(args, "i:status_string", &status))
        return NULL;
    const char *msg = gjp_status_string(status);
    if (!msg)
        msg = "unknown status";
    return PyUnicode_FromString(msg);
}

/*
 * rule_buf(npts, alpha, beta, method=None) -> (nodes: bytearray, weights: bytearray)
 * Zero-boxing IEEE-754 binary64 buffer output (Stable ABI + free-threaded safe).
 */
static PyObject *
gjp_rule_buf(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"npts", "alpha", "beta", "method", NULL};
    Py_ssize_t npts_ss = 0;
    double alpha = 0.0, beta = 0.0;
    const char *method = NULL;
    PyObject *method_obj = Py_None;
    PyObject *method_bytes = NULL;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "ndd|O:rule_buf", kwlist, &npts_ss, &alpha,
                                     &beta, &method_obj))
        return NULL;

    if (npts_ss <= 0 || npts_ss > (Py_ssize_t)INT_MAX ||
        (size_t)npts_ss > (size_t)PY_SSIZE_T_MAX / sizeof(double)) {
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);
    }

    if (gjp_parse_method(method_obj, &method, &method_bytes) < 0)
        return NULL;

    int npts = (int)npts_ss;
    Py_ssize_t nbytes = npts_ss * (Py_ssize_t)sizeof(double);
    PyObject *x_ba = PyByteArray_FromStringAndSize(NULL, nbytes);
    PyObject *w_ba = PyByteArray_FromStringAndSize(NULL, nbytes);
    if (!x_ba || !w_ba) {
        Py_XDECREF(x_ba);
        Py_XDECREF(w_ba);
        Py_XDECREF(method_bytes);
        return NULL;
    }

    char *x_raw = PyByteArray_AsString(x_ba);
    char *w_raw = PyByteArray_AsString(w_ba);
    int direct = (((uintptr_t)x_raw % sizeof(double)) == 0) &&
                 (((uintptr_t)w_raw % sizeof(double)) == 0);
    double *x = direct ? (double *)(void *)x_raw : (double *)PyMem_Malloc((size_t)nbytes);
    double *w = direct ? (double *)(void *)w_raw : (double *)PyMem_Malloc((size_t)nbytes);
    if (!x || !w) {
        if (!direct) {
            PyMem_Free(x);
            PyMem_Free(w);
        }
        Py_DECREF(x_ba);
        Py_DECREF(w_ba);
        Py_XDECREF(method_bytes);
        return PyErr_NoMemory();
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_jacobi_rule_c(npts, alpha, beta, x, w, method ? method : "");
    Py_END_ALLOW_THREADS

    if (status != GJP_OK) {
        if (!direct) {
            PyMem_Free(x);
            PyMem_Free(w);
        }
        Py_DECREF(x_ba);
        Py_DECREF(w_ba);
        PyObject *err = gjp_set_error(module, status, method && method[0] ? method : "auto");
        Py_XDECREF(method_bytes);
        return err;
    }

    if (!direct) {
        memcpy(x_raw, x, (size_t)nbytes);
        memcpy(w_raw, w, (size_t)nbytes);
        PyMem_Free(x);
        PyMem_Free(w);
    }
    Py_XDECREF(method_bytes);

    PyObject *pair = PyTuple_Pack(2, x_ba, w_ba);
    Py_DECREF(x_ba);
    Py_DECREF(w_ba);
    return pair;
}

/*
 * scale_buf(nodes_bytes, weights_bytes, alpha, beta, a, b) -> (bytearray, bytearray)
 */
static PyObject *
gjp_scale_buf(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"nodes", "weights", "alpha", "beta", "a", "b", NULL};
    PyObject *nodes_obj = NULL;
    PyObject *weights_obj = NULL;
    double alpha = 0.0, beta = 0.0, a = 0.0, b = 0.0;
    char *x_in = NULL;
    char *w_in = NULL;
    Py_ssize_t x_len = 0, w_len = 0;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "OOdddd:scale_buf", kwlist, &nodes_obj,
                                     &weights_obj, &alpha, &beta, &a, &b))
        return NULL;

    if (!PyBytes_Check(nodes_obj) || !PyBytes_Check(weights_obj)) {
        PyErr_SetString(PyExc_TypeError, "nodes and weights buffers must be bytes");
        return NULL;
    }
    if (PyBytes_AsStringAndSize(nodes_obj, &x_in, &x_len) < 0 ||
        PyBytes_AsStringAndSize(weights_obj, &w_in, &w_len) < 0)
        return NULL;

    if ((x_len % (Py_ssize_t)sizeof(double)) != 0 || (w_len % (Py_ssize_t)sizeof(double)) != 0) {
        PyErr_SetString(PyExc_ValueError, "buffer byte length must be a multiple of sizeof(double)");
        return NULL;
    }
    if (x_len != w_len) {
        PyErr_SetString(PyExc_ValueError, "nodes and weights must have the same length");
        return NULL;
    }

    Py_ssize_t n = x_len / (Py_ssize_t)sizeof(double);
    if (n <= 0 || n > (Py_ssize_t)INT_MAX)
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);

    PyObject *x_ba = PyByteArray_FromStringAndSize(x_in, x_len);
    PyObject *w_ba = PyByteArray_FromStringAndSize(w_in, w_len);
    if (!x_ba || !w_ba) {
        Py_XDECREF(x_ba);
        Py_XDECREF(w_ba);
        return NULL;
    }

    char *x_raw = PyByteArray_AsString(x_ba);
    char *w_raw = PyByteArray_AsString(w_ba);
    int direct = (((uintptr_t)x_raw % sizeof(double)) == 0) &&
                 (((uintptr_t)w_raw % sizeof(double)) == 0);
    double *x = direct ? (double *)(void *)x_raw : (double *)PyMem_Malloc((size_t)x_len);
    double *w = direct ? (double *)(void *)w_raw : (double *)PyMem_Malloc((size_t)w_len);
    if (!x || !w) {
        if (!direct) {
            PyMem_Free(x);
            PyMem_Free(w);
        }
        Py_DECREF(x_ba);
        Py_DECREF(w_ba);
        return PyErr_NoMemory();
    }
    if (!direct) {
        memcpy(x, x_in, (size_t)x_len);
        memcpy(w, w_in, (size_t)w_len);
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_jacobi_scale_c((int)n, alpha, beta, a, b, x, w);
    Py_END_ALLOW_THREADS

    if (status != GJP_OK) {
        if (!direct) {
            PyMem_Free(x);
            PyMem_Free(w);
        }
        Py_DECREF(x_ba);
        Py_DECREF(w_ba);
        return gjp_set_error(module, status, NULL);
    }

    if (!direct) {
        memcpy(x_raw, x, (size_t)x_len);
        memcpy(w_raw, w, (size_t)w_len);
        PyMem_Free(x);
        PyMem_Free(w);
    }

    PyObject *pair = PyTuple_Pack(2, x_ba, w_ba);
    Py_DECREF(x_ba);
    Py_DECREF(w_ba);
    return pair;
}

/*
 * lobatto_dlpack(npts, method=None) -> (DLPackBuffer, DLPackBuffer)
 * Zero-copy, 64-byte aligned DLPack v1.0 / v0.8 producer.
 * Py_BEGIN_ALLOW_THREADS releases the GIL for the Fortran call on both the
 * Stable ABI (Py_LIMITED_API 0x03090000) and free-threaded (Py_GIL_DISABLED) builds.
 */
static PyObject *
gjp_lobatto_dlpack(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"npts", "method", NULL};
    Py_ssize_t npts_ss = 0;
    const char *method = NULL;
    PyObject *method_obj = Py_None;
    PyObject *method_bytes = NULL;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "n|O:lobatto_dlpack", kwlist, &npts_ss,
                                     &method_obj))
        return NULL;

    if (npts_ss < 2 || npts_ss > (Py_ssize_t)INT_MAX ||
        (size_t)npts_ss > (size_t)PY_SSIZE_T_MAX / sizeof(double)) {
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);
    }

    if (gjp_parse_method(method_obj, &method, &method_bytes) < 0)
        return NULL;

    int npts = (int)npts_ss;
    size_t nbytes = (size_t)npts_ss * sizeof(double);
    double *x = (double *)gjp_aligned64_alloc(nbytes);
    double *w = (double *)gjp_aligned64_alloc(nbytes);
    if (!x || !w) {
        gjp_aligned64_free(x);
        gjp_aligned64_free(w);
        Py_XDECREF(method_bytes);
        return PyErr_NoMemory();
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_lobatto_rule_c(npts, x, w, method ? method : "");
    Py_END_ALLOW_THREADS

    if (status != GJP_OK) {
        gjp_aligned64_free(x);
        gjp_aligned64_free(w);
        PyObject *err = gjp_set_error(module, status, method && method[0] ? method : "auto");
        Py_XDECREF(method_bytes);
        return err;
    }
    Py_XDECREF(method_bytes);

    gjp_module_state *st = gjp_state(module);
    PyObject *x_buf = gjp_dlpack_buf_new(st->buf_type, x, npts_ss);
    if (!x_buf) {
        gjp_aligned64_free(w);
        return NULL;
    }
    PyObject *w_buf = gjp_dlpack_buf_new(st->buf_type, w, npts_ss);
    if (!w_buf) {
        Py_DECREF(x_buf);
        return NULL;
    }

    PyObject *pair = PyTuple_Pack(2, x_buf, w_buf);
    Py_DECREF(x_buf);
    Py_DECREF(w_buf);
    return pair;
}

/*
 * lobatto_buf(npts, method=None) -> (nodes: bytearray, weights: bytearray)
 * Zero-boxing IEEE-754 binary64 buffer output (Stable ABI + free-threaded safe).
 */
static PyObject *
gjp_lobatto_buf(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"npts", "method", NULL};
    Py_ssize_t npts_ss = 0;
    const char *method = NULL;
    PyObject *method_obj = Py_None;
    PyObject *method_bytes = NULL;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "n|O:lobatto_buf", kwlist, &npts_ss,
                                     &method_obj))
        return NULL;

    if (npts_ss < 2 || npts_ss > (Py_ssize_t)INT_MAX ||
        (size_t)npts_ss > (size_t)PY_SSIZE_T_MAX / sizeof(double)) {
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);
    }

    if (gjp_parse_method(method_obj, &method, &method_bytes) < 0)
        return NULL;

    int npts = (int)npts_ss;
    Py_ssize_t nbytes = npts_ss * (Py_ssize_t)sizeof(double);
    PyObject *x_ba = PyByteArray_FromStringAndSize(NULL, nbytes);
    PyObject *w_ba = PyByteArray_FromStringAndSize(NULL, nbytes);
    if (!x_ba || !w_ba) {
        Py_XDECREF(x_ba);
        Py_XDECREF(w_ba);
        Py_XDECREF(method_bytes);
        return NULL;
    }

    char *x_raw = PyByteArray_AsString(x_ba);
    char *w_raw = PyByteArray_AsString(w_ba);
    int direct = (((uintptr_t)x_raw % sizeof(double)) == 0) &&
                 (((uintptr_t)w_raw % sizeof(double)) == 0);
    double *x = direct ? (double *)(void *)x_raw : (double *)PyMem_Malloc((size_t)nbytes);
    double *w = direct ? (double *)(void *)w_raw : (double *)PyMem_Malloc((size_t)nbytes);
    if (!x || !w) {
        if (!direct) {
            PyMem_Free(x);
            PyMem_Free(w);
        }
        Py_DECREF(x_ba);
        Py_DECREF(w_ba);
        Py_XDECREF(method_bytes);
        return PyErr_NoMemory();
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_lobatto_rule_c(npts, x, w, method ? method : "");
    Py_END_ALLOW_THREADS

    if (status != GJP_OK) {
        if (!direct) {
            PyMem_Free(x);
            PyMem_Free(w);
        }
        Py_DECREF(x_ba);
        Py_DECREF(w_ba);
        PyObject *err = gjp_set_error(module, status, method && method[0] ? method : "auto");
        Py_XDECREF(method_bytes);
        return err;
    }

    if (!direct) {
        memcpy(x_raw, x, (size_t)nbytes);
        memcpy(w_raw, w, (size_t)nbytes);
        PyMem_Free(x);
        PyMem_Free(w);
    }
    Py_XDECREF(method_bytes);

    PyObject *pair = PyTuple_Pack(2, x_ba, w_ba);
    Py_DECREF(x_ba);
    Py_DECREF(w_ba);
    return pair;
}

/*
 * ends_dlpack(npts, alpha, beta, ends, weights=True)
 *   -> (nodes, weights, one_minus_x, one_plus_x, log_weights, barycentric_weights)
 * ends is a gjp_ends value. Each item is a DLPackBuffer. weights=False returns
 * None in place of the weights: a rule whose weights are above the binary64
 * range has everything else.
 */
static PyObject *
gjp_ends_dlpack(PyObject *module, PyObject *args, PyObject *kwargs)
{
    static char *kwlist[] = {"npts", "alpha", "beta", "ends", "weights", NULL};
    enum { nitems = 6, weights_item = 1 };
    double *v[6] = {NULL, NULL, NULL, NULL, NULL, NULL};
    Py_ssize_t npts_ss = 0;
    double alpha = 0.0, beta = 0.0;
    int ends = GJP_ENDS_NONE;
    int with_weights = 1;
    int i;

    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "nddi|p:ends_dlpack", kwlist, &npts_ss, &alpha,
                                     &beta, &ends, &with_weights))
        return NULL;

    if (npts_ss < 1 || npts_ss > (Py_ssize_t)INT_MAX ||
        (size_t)npts_ss > (size_t)PY_SSIZE_T_MAX / sizeof(double)) {
        return gjp_set_error(module, GJP_ERR_NPTS, NULL);
    }

    for (i = 0; i < nitems; ++i) {
        if (i == weights_item && !with_weights)
            continue;
        v[i] = (double *)gjp_aligned64_alloc((size_t)npts_ss * sizeof(double));
        if (!v[i]) {
            while (i-- > 0)
                gjp_aligned64_free(v[i]);
            return PyErr_NoMemory();
        }
    }

    int status;
    Py_BEGIN_ALLOW_THREADS
    status = gauss_jacobi_ends_c((int)npts_ss, alpha, beta, ends, v[0], v[1], v[2], v[3], v[4],
                                 v[5]);
    Py_END_ALLOW_THREADS

    gjp_module_state *st = gjp_state(module);
    PyObject *out = NULL;
    if (status != GJP_OK)
        gjp_set_error(module, status, NULL);
    else
        out = PyTuple_New(nitems);
    for (i = 0; i < nitems; ++i) {
        if (!out) {
            gjp_aligned64_free(v[i]);
            continue;
        }
        PyObject *item = Py_None;
        if (v[i])
            item = gjp_dlpack_buf_new(st->buf_type, v[i], npts_ss); /* owns v[i], also on error */
        else
            Py_INCREF(item);
        /* PyTuple_SetItem takes the reference, also on error. */
        if (!item || PyTuple_SetItem(out, i, item) < 0)
            Py_CLEAR(out);
    }
    return out;
}

static PyMethodDef gjp_methods[] = {
    {"rule_dlpack", (PyCFunction)gjp_rule_dlpack, METH_VARARGS | METH_KEYWORDS,
     "rule_dlpack(npts, alpha, beta, method=None) -> (DLPackBuffer, DLPackBuffer)\n"
     "Zero-copy 64-byte aligned DLPack v1.0 / v0.8 output for gauss_jacobi_rule_c."},
    {"rule_into_dlpack", (PyCFunction)gjp_rule_into_dlpack, METH_VARARGS | METH_KEYWORDS,
     "rule_into_dlpack(npts, alpha, beta, x_out, w_out, method=None) -> None\n"
     "Zero-allocation write directly into caller-owned host/pinned DLPack buffers."},
    {"scale_dlpack", (PyCFunction)gjp_scale_dlpack, METH_VARARGS | METH_KEYWORDS,
     "scale_dlpack(nodes, weights, alpha, beta, a, b) -> (DLPackBuffer, DLPackBuffer)\n"
     "Zero-copy DLPack consumer/producer scaling via gauss_jacobi_scale_c."},
    {"rule", (PyCFunction)gjp_rule, METH_VARARGS | METH_KEYWORDS,
     "rule(npts, alpha, beta, method=None) -> (nodes, weights)\n"
     "Call gauss_jacobi_rule_c. method None/\"auto\" selects policy."},
    {"rule_buf", (PyCFunction)gjp_rule_buf, METH_VARARGS | METH_KEYWORDS,
     "rule_buf(npts, alpha, beta, method=None) -> (nodes_ba, weights_ba)\n"
     "Zero-boxing binary64 bytearray output for gauss_jacobi_rule_c."},
    {"lobatto_dlpack", (PyCFunction)gjp_lobatto_dlpack, METH_VARARGS | METH_KEYWORDS,
     "lobatto_dlpack(npts, method=None) -> (DLPackBuffer, DLPackBuffer)\n"
     "Zero-copy 64-byte aligned DLPack v1.0 / v0.8 output for gauss_lobatto_rule_c."},
    {"lobatto_buf", (PyCFunction)gjp_lobatto_buf, METH_VARARGS | METH_KEYWORDS,
     "lobatto_buf(npts, method=None) -> (nodes_ba, weights_ba)\n"
     "Zero-boxing binary64 bytearray output for gauss_lobatto_rule_c."},
    {"ends_dlpack", (PyCFunction)gjp_ends_dlpack, METH_VARARGS | METH_KEYWORDS,
     "ends_dlpack(npts, alpha, beta, ends, weights=True) -> 6-tuple of DLPackBuffer\n"
     "Nodes, weights (None with weights=False), 1-x, 1+x, log weights and\n"
     "barycentric weights from gauss_jacobi_ends_c."},
    {"scale", (PyCFunction)gjp_scale, METH_VARARGS | METH_KEYWORDS,
     "scale(nodes, weights, alpha, beta, a, b) -> (nodes, weights)\n"
     "Map [-1, 1] nodes/weights onto [a, b] via gauss_jacobi_scale_c."},
    {"scale_buf", (PyCFunction)gjp_scale_buf, METH_VARARGS | METH_KEYWORDS,
     "scale_buf(nodes_bytes, weights_bytes, alpha, beta, a, b) -> (nodes_ba, weights_ba)\n"
     "Zero-boxing binary64 bytearray scaling via gauss_jacobi_scale_c."},
    {"status_string", gjp_status_string_py, METH_VARARGS, "status_string(status: int) -> str"},
    {NULL, NULL, 0, NULL},
};

/* ---- multi-phase exec ---- */
static int
gjp_mod_exec(PyObject *module)
{
    gjp_module_state *st = gjp_state(module);
    if (!st)
        return -1;

    st->error = PyErr_NewException("gauss_jacobi_quad.GaussJacobiError", PyExc_RuntimeError, NULL);
    if (!st->error)
        return -1;
    /* PyModule_AddObject steals a reference only when it returns 0. On failure
     * the caller still owns the new reference, so drop it here. The module-state
     * reference is taken only after a successful add (Limited API 3.9 has no
     * PyModule_AddObjectRef). */
    if (PyModule_AddObject(module, "GaussJacobiError", st->error) < 0) {
        Py_DECREF(st->error);
        st->error = NULL;
        return -1;
    }
    Py_INCREF(st->error);

    st->buf_type = (PyTypeObject *)PyType_FromSpec(&gjp_dlpack_buf_spec);
    if (!st->buf_type)
        return -1;
    if (PyModule_AddObject(module, "DLPackBuffer", (PyObject *)st->buf_type) < 0) {
        Py_DECREF(st->buf_type);
        st->buf_type = NULL;
        return -1;
    }
    Py_INCREF(st->buf_type);

    if (PyModule_AddIntConstant(module, "GJP_OK", GJP_OK) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_NPTS", GJP_ERR_NPTS) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_ALPHA", GJP_ERR_ALPHA) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_BETA", GJP_ERR_BETA) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_METHOD", GJP_ERR_METHOD) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_BOGAERT_AB", GJP_ERR_BOGAERT_AB) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_BOGAERT_N", GJP_ERR_BOGAERT_N) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_BOUNDS", GJP_ERR_BOUNDS) < 0)
        return -1;
    if (PyModule_AddIntConstant(module, "GJP_ERR_ENDS", GJP_ERR_ENDS) < 0)
        return -1;

    if (PyModule_AddStringConstant(module, "__version__", "0.6.0") < 0)
        return -1;

    return 0;
}

static PyModuleDef_Slot gjp_slots[] = {
    {Py_mod_exec, (void *)gjp_mod_exec},
#if defined(Py_mod_multiple_interpreters) && defined(Py_MOD_MULTIPLE_INTERPRETERS_NOT_SUPPORTED)
    /* PyGILState_Ensure in the DLPack deleter binds the main interpreter. */
    {Py_mod_multiple_interpreters, Py_MOD_MULTIPLE_INTERPRETERS_NOT_SUPPORTED},
#endif
#if defined(Py_mod_gil) && defined(Py_MOD_GIL_NOT_USED)
    /* Free-threaded full-API builds only (not available under Limited API). */
    {Py_mod_gil, Py_MOD_GIL_NOT_USED},
#endif
    {0, NULL},
};

static struct PyModuleDef gjp_module = {
    PyModuleDef_HEAD_INIT,
    "gauss_jacobi_quad._core",
    "CPython extension: GaussJacobiQuad via ISO_C_BINDING + DLPack v1.0 (Stable ABI + free-threaded)",
    sizeof(gjp_module_state),
    gjp_methods,
    gjp_slots,
    gjp_traverse,
    gjp_clear,
    gjp_free,
};

PyMODINIT_FUNC
PyInit__core(void)
{
    return PyModuleDef_Init(&gjp_module);
}
