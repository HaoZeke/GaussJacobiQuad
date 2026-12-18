# gauss-jacobi-quad

Rust bindings for [GaussJacobiQuad](https://github.com/HaoZeke/GaussJacobiQuad):
Gauss-Jacobi quadrature nodes and weights via the **C ABI** of `libgjp_cinterp`
(Fortran kernels). This crate does **not** reimplement the math.

## Install

```toml
[dependencies]
gauss-jacobi-quad = "0.4"
```

Build the native library first (from the GaussJacobiQuad repo):

```bash
meson setup bbdir -Dfcoarray=single
meson compile -C bbdir
export GJP_CINTERP=$PWD/bbdir/libgjp_cinterp.so
export LD_LIBRARY_PATH=$PWD/bbdir:$LD_LIBRARY_PATH
```

## Usage

```rust
use gauss_jacobi_quad::{gauss_jacobi, Method};

let (x, w) = gauss_jacobi(32, 0.0, 0.0, Method::Auto)?;
let (x, w) = gauss_jacobi(40, 0.5, 0.5, Method::Glr)?;
```

## Zero-copy `dlpack` feature (`dlpk`)

Enable `--features dlpack` to export nodes and weights as zero-copy DLPack v1.0
CPU tensors (`dlpk::DLPackTensor`) via `gauss_jacobi_dlpack`,
`gauss_jacobi_into_dlpack` (zero-allocation direct write into caller-owned
`kDLCPU`/`kDLCUDAHost`/`kDLROCMHost`/`kDLCUDAManaged` buffers),
`gauss_jacobi_scale_dlpack`, and pure-Rust `vec_to_dlpack` (interoperates with
PyTorch, JAX, CuPy, NumPy, and C/C++ consumers without copying).

## Pure-Rust `spectral` feature

Enable `--no-default-features --features spectral` for pure-Rust Clenshaw-Curtis,
DCT-I/DST-I, compensated Clenshaw (`comp_clenshaw`), and certified exponential
enclosure/panel integrators backed by `rgsafemath-core` v0.6.0 (no native
Fortran library required).

## Why `gauss-jacobi-quad`?

- Recorded `scripts/bench_compare.py` medians are for the Python extension over
  this C ABI (AMD Ryzen 9 9950X, SciPy 1.18.1, NumPy 2.5.5). The script does
  not print a separate C-ABI timer. Gauss-Legendre `GJQ(auto)`: 1.80 us at
  `n = 64`, 13.26 us at `n = 1024`, and 526.60 us at `n = 65536`, against SciPy
  `roots_legendre` 94.65 us, 16026.94 us, and 59394066.72 us. NumPy `leggauss`
  and Golub-Welsch `dsteqr` are timed through `n = 1024` (509.61 us and
  56054.16 us; 206.53 us and 503344.78 us). General Jacobi
  (`alpha = beta = 0.5`): 1.29 us vs SciPy 44.16 us at `n = 32`, and 327.42 us
  vs 62568.35 us at `n = 2048`. The script prints `baseline/GJQ` on each row.
  It does not time general Jacobi at `n = 65536`.
- Overflow/underflow-safe interval scaling (`gauss_jacobi_scale`) and certified
  primitives via `rgsafemath` v0.6.0.
- Benchmarks, user stories, and live ASV dashboard:
  [gjq.rgoswami.me/explanation_benchmarks.html](https://gjq.rgoswami.me/explanation_benchmarks.html)
  and
  [gjq.rgoswami.me/bench/](https://gjq.rgoswami.me/bench/).

## License

MIT
