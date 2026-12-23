# gauss-jacobi-quad

Quadrature rules for the weight `(1-x)^alpha (1+x)^beta` on `[-1, 1]`, from
[GaussJacobiQuad](https://github.com/HaoZeke/GaussJacobiQuad). The crate has two
independent parts:

| Feature | Needs | Contents |
|---|---|---|
| `spectral` | nothing but Rust | Module `rules`: Gauss, Radau and Lobatto rules, barycentric interpolation. Clenshaw-Curtis panels, DCT-I and DST-I, certified exponential integrals |
| `native` (default) | `libgjp_cinterp` | Every method of the Fortran library by name, rules with chosen ends, interval scaling |
| `dlpack` | | Nodes and weights as DLPack v1.0 tensors, on top of either part |

## Rules in Rust

```bash
cargo add gauss-jacobi-quad --no-default-features --features spectral
```

```rust
use gauss_jacobi_quad::rules::{
    gauss_jacobi, gauss_lobatto, gauss_radau, lagrange_cardinals, RadauEnd,
};

let gauss = gauss_jacobi(32, 0.5, -0.5)?;
let radau = gauss_radau(8, 0.0, 0.0, RadauEnd::Left)?;
let lobatto = gauss_lobatto(9, 0.0, 0.0)?;
let integral: f64 = lobatto.nodes.iter().zip(&lobatto.weights).map(|(x, w)| w * x.exp()).sum();

// Interpolation from the nodes of the rule to x = 0.3.
let c = lagrange_cardinals(&lobatto.nodes, &lobatto.barycentric_weights, 0.3)?;
```

- `gauss_legendre`, `gauss_jacobi`, `gauss_radau`, `gauss_lobatto`, and
  `gauss_jacobi_ends` for a choice of the fixed ends at run time.
- A `JacobiRule` has the nodes and weights, the distances `1 - x` and `1 + x`
  without cancellation, the logarithms of the weights and the barycentric weights.
- `gauss_jacobi_ends_log` gives the logarithms alone, for exponents whose weights
  leave the range of `f64`.
- `barycentric_weights` and `lagrange_cardinals` interpolate from any nodes.

Every node, weight and distance is a double-double value that is rounded once. The
tests compare them with 60-digit references.

## Bindings to the library

```bash
cargo add gauss-jacobi-quad
```

Build the library first, in a checkout of GaussJacobiQuad:

```bash
meson setup bbdir -Dfcoarray=single
meson compile -C bbdir
export GJP_CINTERP=$PWD/bbdir/libgjp_cinterp.so
export LD_LIBRARY_PATH=$PWD/bbdir:$LD_LIBRARY_PATH
```

```rust
use gauss_jacobi_quad::{gauss_jacobi, gauss_jacobi_ends, Ends, Method};

let (x, w) = gauss_jacobi(1000, 0.0, 0.0, Method::Auto)?;
let (x, w) = gauss_jacobi(40, 0.5, 0.5, Method::Glr)?;
let radau = gauss_jacobi_ends(8, 0.0, 0.0, Ends::Left)?;
```

`gauss_jacobi_scale` maps a rule to another interval, and `gauss_lobatto` takes a
method name for the Legendre weight.

## DLPack

`vec_to_dlpack` turns a vector into a tensor without a copy, with or without the
library. With `native`, `gauss_jacobi_dlpack`, `gauss_lobatto_dlpack` and
`gauss_jacobi_scale_dlpack` return tensors, and `gauss_jacobi_into_dlpack` writes
into a tensor of the caller on the host (`kDLCPU`, `kDLCUDAHost`, `kDLROCMHost`,
`kDLCUDAManaged`).

## More

- [Methods](https://gjq.rgoswami.me/explanation_methods.html) and the policy of
  `Method::Auto`
- [Accuracy](https://gjq.rgoswami.me/howto_accuracy.html): measured errors for up to
  10,000 nodes
- [Timings](https://gjq.rgoswami.me/explanation_benchmarks.html)

## License

MIT
