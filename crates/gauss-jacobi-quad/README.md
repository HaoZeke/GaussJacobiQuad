# gauss-jacobi-quad

Rust bindings for [GaussJacobiQuad](https://github.com/HaoZeke/GaussJacobiQuad):
Gauss–Jacobi quadrature nodes and weights via the **C ABI** of `libgjp_cinterp`
(Fortran kernels). This crate does **not** reimplement the math.

## Install

```toml
[dependencies]
gauss-jacobi-quad = "0.3"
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

- Native O(n) Gauss-Legendre (0.94 us at `n = 64`, 12.1 us at `n = 1024`,
  0.54 ms at `n = 65536` via C ABI) and general Gauss-Jacobi (10.1 ms at
  `n = 65536`), up to 112,789x faster than O(n^2) eigensolver-based libraries.
- Overflow/underflow-safe interval scaling (`gauss_jacobi_scale`) and certified
  primitives via `rgsafemath` v0.6.0.
- Benchmarks, user stories, and live ASV dashboard:
  [gjq.rgoswami.me/explanation_benchmarks.html](https://gjq.rgoswami.me/explanation_benchmarks.html) ·
  [gjq.rgoswami.me/bench/](https://gjq.rgoswami.me/bench/).

## License

MIT
