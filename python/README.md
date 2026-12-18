# gauss-jacobi-quad

CPython **extension** for [GaussJacobiQuad](https://github.com/HaoZeke/GaussJacobiQuad).

- Calls **ISO_C_BINDING** entry `gauss_jacobi_rule_c` (same ABI as the C library)
- **Stable ABI** (`Py_LIMITED_API` 3.9 → one `cp39-abi3` manylinux wheel for 3.9+ GIL, including 3.14)
- **Free-threaded** wheels (`cp313t`, `cp314t`, full C API + `Py_MOD_GIL_NOT_USED`) — separate ABI, cannot share abi3
- **Multi-phase** module init (PEP 489)
- Heap exception type via `PyErr_NewException` (dynamic type)
- Wheel embeds the Fortran/C kernels (meson-python + gfortran)

## Why use `gauss-jacobi-quad`?

Drop-in speed and accuracy upgrade over `scipy.special.roots_legendre`,
`scipy.special.roots_jacobi`, and `numpy.polynomial.legendre.leggauss` backed
by modern Fortran O(n) kernels and `rgsafemath` v0.6.0 certified SIMD/EFT math:

- **O(n) scaling**: 52.5x faster than SciPy at `n = 64` (1.8 us), 1,209x at
  `n = 1024` (13.3 us vs 16.0 ms; 4,229x vs NumPy `leggauss`), and **112,789x**
  at `n = 65536` (0.53 ms vs 59.4 s). General Jacobi is **5.5x to 191x** faster
  than `roots_jacobi` across the measured grid, and **34x to 191x** when
  `alpha=beta=0.5`.
- **DLPack v1.0 + explicit GPU placement + GIL release**: CPU consumers are a
  zero-copy view of writable `float64` NumPy, PyTorch, or JAX memory. Pinned
  CUDA and ROCm host buffers (`kDLCUDAHost`, `kDLROCMHost`, `kDLCUDAManaged`)
  are filled in place. `device="cuda"` and CuPy perform one explicit
  host-to-device copy. Fortran solves on the CPU and does not silently copy
  device memory back to the host. The GIL is released across the solve
  (**143x faster** than 8-thread SciPy on 64-rule `n = 1024` batches; native
  free-threaded `cp313t` / `cp314t` wheels).
- **Tighter weights & safe interval scaling**: up to 3,750x tighter weights vs
  40-digit `mpmath` on Legendre and 316x tighter at `(256, 80, 1)`, plus
  `gauss_jacobi_scale` that stays finite where naive float64 scaling underflows
  to zero or overflows to `Inf`.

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

x, w = gauss_jacobi(32, 0.0, 0.0)                 # auto (zero-copy DLPack v1.0 -> NumPy)
x, w = gauss_jacobi(40, 0.5, 0.5, method="glr")
xb, wb = gauss_jacobi_dlpack(1024, 0.0, 0.0)      # raw 64-byte aligned DLPackBuffer pair
# import torch
# xt, wt = gauss_jacobi(1024, 0.5, 0.5, xp=torch, device="cuda")  # explicit host-to-device
# x_pin = torch.empty(1024, dtype=torch.float64, pin_memory=True)
# w_pin = torch.empty(1024, dtype=torch.float64, pin_memory=True)
# gauss_jacobi_into(1024, 0.5, 0.5, x_pin, w_pin) # zero-alloc write into kDLCUDAHost
```

No `GJP_CINTERP` needed for the extension wheel.

## License

MIT
