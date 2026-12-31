# Python extension for GaussJacobiQuad

CPython **extension** for [GaussJacobiQuad](https://github.com/HaoZeke/GaussJacobiQuad).

- Calls **ISO_C_BINDING** entry `gauss_jacobi_rule_c` (same ABI as the C library)
- **Stable ABI** (`Py_LIMITED_API` 3.9 -> one `cp39-abi3` manylinux wheel for 3.9+ GIL, including 3.14)
- **Free-threaded** wheels (`cp313t`, `cp314t`, full C API + `Py_MOD_GIL_NOT_USED`): separate ABI, distinct from abi3
- **Multi-phase** module init (Python Enhancement Proposal (PEP) 489)
- Heap exception type via `PyErr_NewException` (dynamic type)
- Wheel embeds the Fortran/C kernels (meson-python + gfortran)

## Why use `gauss-jacobi-quad`?

Direct speed and accuracy replacement for `scipy.special.roots_legendre`,
`scipy.special.roots_jacobi`, and `numpy.polynomial.legendre.leggauss` backed
by modern Fortran O(n) kernels and `rgsafemath` v0.6.0 certified single instruction,
multiple data (SIMD) and error-free transformation (EFT) math:

- O(n) scaling: 39 times faster than SciPy at `n = 64` (6.5 us), 1,316 times at
  `n = 1024` (30.9 us vs 40.7 ms; 4,537 times vs NumPy `leggauss`), and **131,000 times**
  at `n = 65536` (0.90 ms vs 118 s) on an Intel Xeon Platinum 8358. General Jacobi
  is **2.6 to 78 times** faster than `roots_jacobi` across the measured grid.
- DLPack v1.0 + explicit GPU placement + GIL release: CPU consumers are a
  zero-copy view of writable `float64` NumPy, PyTorch, or `jax` memory. Pinned
  CUDA and ROCm host buffers (`kDLCUDAHost`, `kDLROCMHost`, `kDLCUDAManaged`)
  are filled in place. `device="cuda"` and CuPy perform one explicit
  host-to-device copy. Fortran solves on the CPU and never copies
  device memory back to the host implicitly. The GIL is released across the solve
  (**97 times faster** than 8-thread SciPy on 64-rule `n = 1024` batches; native
  free-threaded `cp313t` / `cp314t` wheels).
- Tighter weights and safe interval scaling: weights sit 3,800 times closer to
  40-digit `mpmath` than SciPy for Legendre at `n = 64`, and 4,800,000 times closer
  at `(256, 80, 1)`. The `gauss_jacobi_scale` routine stays finite where naive
  float64 scaling underflows to zero or overflows to `Inf`.
- Radau and Lobatto rules for every weight, with `1 - x` and `1 + x` free of
  cancellation, the logarithms of the weights and barycentric weights.

Full tables, interactive ASV dashboard, and reproduction script:
[Why GaussJacobiQuad?](https://gjq.rgoswami.me/explanation_benchmarks.html) |
[Interactive ASV benchmarks](https://gjq.rgoswami.me/bench/)
(`scripts/bench_compare.py`).

## Install

```bash
pip install gauss-jacobi-quad
```

Building from source requires `gfortran`, `openblas`/`lapack`, `meson`, `ninja`.

## Usage

```python
from gauss_jacobi_quad import gauss_jacobi, gauss_jacobi_dlpack, gauss_jacobi_into
from gauss_jacobi_quad import gauss_jacobi_ends, gauss_lobatto, gauss_radau

x, w = gauss_jacobi(32, 0.0, 0.0)                 # auto (zero-copy DLPack v1.0 -> NumPy)
x, w = gauss_jacobi(40, 0.5, 0.5, method="glr")
x, w = gauss_radau(8, end="right")                # +1 is a node
x, w = gauss_lobatto(9, 0.5, 0.5)                 # -1 and +1 are nodes
r = gauss_jacobi_ends(16, 300.0, 0.0, "left")     # r.log_weights, r.one_minus_x, ...
xb, wb = gauss_jacobi_dlpack(1024, 0.0, 0.0)      # raw 64-byte aligned DLPackBuffer pair
# import torch
# xt, wt = gauss_jacobi(1024, 0.5, 0.5, xp=torch, device="cuda")  # explicit host-to-device
# x_pin = torch.empty(1024, dtype=torch.float64, pin_memory=True)
# w_pin = torch.empty(1024, dtype=torch.float64, pin_memory=True)
# gauss_jacobi_into(1024, 0.5, 0.5, x_pin, w_pin) # zero-alloc write into kDLCUDAHost
```

No `GJP_CINTERP` needed for the extension wheel.

## License

Massachusetts Institute of Technology (MIT) license.
