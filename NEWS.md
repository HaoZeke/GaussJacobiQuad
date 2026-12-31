0.6.6 (2026-12-30)

# Features

- The library now pins `rgsafemath` 0.25 across Cargo and the Meson wrap. Spectral elementary math routes through `rgsafemath-core`, and Clippy enforces the disallowed-methods check.


0.6.5 (2026-12-30)

# Bugfixes

- Build the coarray tests against the same rgsafemath sources as the serial tests. Each run must exit successfully and report the requested image count.


0.6.4 (2026-12-29)

# Bugfixes

- The Fortran test and install commands find the same rgsafemath module,
  archives and shared library as the Meson build.

# Improved Documentation

- Code tooltips wrap long declarations and identifiers inside the popup bounds on
  narrow screens.
- The statistics badge sits beside the navigation tree so readers can open it
  at tablet widths.
  Long source filenames and module names wrap in page titles on small screens.
- The statistics page shows visits to the published source and API pages
  under their own addresses, including the long names Doxygen generates.

# Misc

- The Fortran rules and Rust spectral routines use rgsafemath 0.20.3.
  The coarray test image takes its arithmetic release from the Meson wrap.


0.6.3 (2026-12-28)

# Improved Documentation

- On a tablet the search field fits next to the tabs. Where the labels need more room, the search field moves below them.
  The benchmark tabs wrap so that you can reach every chart without scrolling sideways.
  If the charts fail to load, the help page links to the tables and the benchmark index.
- The benchmark dashboard now includes the manual's reading controls and links to usage and citation data. The badges on those two pages open the corresponding SciMap reports.


0.6.2 (2026-12-25)

# Misc

- Policy, stats, PyPI verification, and release SBOM workflows adopt the pinned shared definitions in `stackhands/.github` `v0.1.0`, CI runs the Sollya quadrature certification script, and `CITATION.cff` states the bare SemVer version without a `v` prefix.


0.6.1 (2026-12-24)

# Improved Documentation

- The source comments of the `gw` and `algo665_dc` kernels and of the expansion for a ratio of gamma functions give the DOI of each paper. The secular solver follows LAPACK Working Note 89, not 73.

# Misc

- The `spectral` feature of the `gauss-jacobi-quad` crate accepts `rgsafemath-core` 0.12 beside 0.11. The functions it calls return the same bits in both versions, and so do the rules.


0.6.0 (2026-12-23)

# Features

- The Rust crate computes rules without the Fortran library: with the feature `spectral`, `rules::gauss_legendre`, `gauss_jacobi`, `gauss_radau`, `gauss_lobatto`, `gauss_jacobi_ends` and `gauss_jacobi_ends_log` return a `JacobiRule` whose nodes and weights are double-double values rounded once, and `rules::barycentric_weights` and `rules::lagrange_cardinals` interpolate from any nodes. With the feature `native`, `gauss_jacobi_ends` and `gauss_jacobi_ends_log` call the library, and `Method::Gst` selects its new method. `Method` is an exhaustive enum and `Gst` is a new variant of it: a `match` on `Method` without a wildcard needs an arm for it.
- The f2py signature file `gjquadpy.pyf` binds the C interface: `gauss_jacobi_rule` with every method, `gauss_lobatto_rule`, `gauss_jacobi_ends` and `gauss_jacobi_scale`. A status other than 0 raises `ValueError` with the attribute `status`. It builds against an installed library with `python -m numpy.f2py -c gjquadpy.pyf --dep gjp_cinterp`; before, it needed the module files of the build tree and had three methods without a status. `gjquadpy.gaussjacobiquadccompat.gauss_jacobi_rec_c(npts, alpha, beta)` is now `gjquadpy.gauss_jacobi_rule(npts, alpha, beta, "rec")`.
- `gauss_jacobi_ends` computes the Gauss, Radau and Lobatto rules of any Jacobi weight. On request it returns `1-x`, `1+x`, the logarithms of the weights and the barycentric weights next to the nodes and weights. It is in Fortran (also `gauss_radau_rule`, and `alpha`, `beta` in `gauss_lobatto_rule`), in C (`gauss_jacobi_ends_c`, with the status `GJP_ERR_ENDS`) and in Python (also `gauss_radau`, and `alpha`, `beta` in `gauss_lobatto`). A logarithm is finite where its weight overflows or underflows.
- `gauss_jacobi_rule` and `gauss_jacobi_batch_caf` take an optional `ierr`. With it a failure is a status and does not stop the program. A method whose iteration does not converge gives status 7 in Fortran, C, Python and Rust; before, `gw`, `algo665` and `algo665_dc` stopped the calling program.
- `gst` is a new method for every weight and order. The fourth-order iteration of Gil, Segura and Temme needs no starting values, and its time grows linearly with `n`. Nodes and weights are double-double values rounded once: no relative error in the manual's table is above 1.1e-16. `auto` takes `gst` for every weight except Legendre's.
  `bogaert` takes every number of nodes, and `auto` takes every Legendre rule from it. The rules with up to 47 nodes are stored: 0.5 us in place of 6.8 us for 8 nodes and 17 us for 16 nodes in 0.5.1. The status 6 (`GJP_ERR_BOGAERT_N`) is no longer returned.
  With `alpha = beta = 0.5` the largest relative error of a weight at `n = 1000` is 1.0e-16 (3.2e-13 in 0.5.1), and `auto` takes 0.14 ms for 128 nodes (0.60 ms) and 0.52 ms for 512 nodes (8.9 ms) on a Xeon Platinum 8358. Small rules for other weights than Legendre's cost more: 2 to 10 us for up to 6 nodes (0.6 to 3 us). For unequal exponents the same holds up to about 48 nodes: 31 us (18 us) for 16 nodes with `alpha = -0.5, beta = 0.3`.

# Bugfixes

- `gjp_quad`, `gjp_quad_rec`, `gjp_quad_gw` and `gjp_quad_algo665` read every digit of the number of nodes. They took the first four, so `10000` gave the rule with 1000 nodes.
- `rec`, `rec_caf`, `glr`, `glr_caf` and `auto` return every node once. Each node is finished in double-double, and the sign changes of the recurrence count the nodes below it. Before, a rule could contain a wrong node with status 0: with both exponents close to -1 (all of them at `n = 64, alpha = beta = -1 + 1e-10`), where the recurrence overflows binary64 (`rec` at `n = 1000, alpha = -0.9504, beta = 500`), and for exponents above 1e8 (`rec` and `glr` at `n = 5, alpha = beta = 1e9`, a node off by 3e-5). Exponents up to 1e60 are computed. `auto` takes `algo665` above that; `rec`, `glr` and `gst` return status 7.
- `scripts/export_single.py` puts every module after those it uses and no longer needs `fortdepend`. It failed for `gjp_gw` and `gjp_algo665`.
- `sturm` and `sturm_caf` iterate until a node is within the backward error of the matrix. They stopped early: a node was off by 2.7e-7 for `n = 5000, alpha = beta = 1`, and a weight by 2 % for `n = 10000, alpha = beta = -0.5`. A small weight comes from two factorizations that meet at the largest entry of the eigenvector, so it keeps its relative accuracy.
  `algo665_dc` and `algo665_dc_caf` return nodes within 4e-15. They lost digits in the rows of the eigenvectors: a node was off by 1.6e-11 at `n = 512, alpha = beta = 100`, and a weight by 3e-8 of the largest one at `n = 1000, alpha = 0, beta = 300`.

# Improved Documentation

- Every page of the manual names its own address in `rel="canonical"` and `og:url`, and the site has a `favicon.ico`.
- The manual has the errors of every method against 60-digit rules, for 20 orders from 1 to 10000 and 18 pairs of exponents. `scripts/error_table.py` measures them and `docs/error_table.csv` has all results. The page on methods compares them with the published algorithms and cites those.
- The manual uses Atkinson Hyperlegible Next. The navigation and theme controls fit a narrow phone screen, and the Antics badge opens the manual's traffic report.
  The citation page links to the release metadata for this build and keeps a single outline for heading navigation.
- `CITATION.cff`, the readme and the manual give the DOI of all archived versions, [10.5281/zenodo.8285111](https://doi.org/10.5281/zenodo.8285111). The former one names version 0.1.0.

# Deprecations and Removals

- The image `ghcr.io/haozeke/gaussjacobiquad-caf` is published under the tag `sha-<commit>` only, and the summary of the run has its digest. The tag `latest` stays at the image of 0.5.1.

# Misc

- Meson compiles with `-fno-semantic-interposition` where the compiler has the option. gfortran then inlines public procedures of a module in the shared library.
- The `spectral` feature of the `gauss-jacobi-quad` crate requires `rgsafemath-core` 0.11.0. `clenshaw_curtis_panel`, `direct_cosine_synthesize`, `direct_sine_synthesize`, `piecewise_exponential_panel`, `ChirpMap::forward` and the rates of a `ChirpGrid` can differ from 0.5.1 by rounding, by at most 3.1e-16 of the largest entry of a result in a comparison of 36,000 values.


0.5.1 (2026-12-19)

# Bugfixes

- Double-double Jacobi weight evaluation (`gjp_jacobi_weights` / `gjp_jacobi_dd_eval`) removes the weight loss near negative-beta endpoints (such as uranium Dirac `beta = -0.5179`) and the Fortran `intent(in)`/`intent(out)` aliasing under `-O3`.
- Guard the `n = 1` Golub-Welsch `DSTEQR` workspace against a zero-sized array, and evaluate `sturm_weight` in log space with scaled Sturm bisection bounds for extreme `alpha + beta`.

# Improved Documentation

- Upgraded API and user documentation to doxyYoda v0.3.1 with a degree-5 Gauss-Legendre logo, hero artwork, an Open Graph social card, and a Snapper badge.


0.5.0 (2026-12-18)

# Features

- Gauss-Lobatto-Legendre nodes and weights (`gauss_lobatto`) are available for any order n >= 2 across Fortran, the C ABI, Python (including DLPack), and Rust.

# Improved Documentation

- Upgraded API and user documentation to doxyYoda v0.3.0 with WCAG AA Fog-over-Fen tokens, an On-This-Page scroll-spy TOC, Doxygen 1.18 mobile navigation drawer, custom geometric SVG logo and favicon, SEO/JSON-LD metadata, zero Doxygen 1.18 warnings, fixed Zenodo badge DOI link, and a back-to-docs link on the `/bench/` ASV dashboard.

# Misc

- Added `meson.override_dependency('gaussjacobiquad', gaussjacobiquad_dep)`, gated standalone apps/tests behind `not meson.is_subproject()` for clean downstream Meson wrap embedding, and appended `pthread`/`dl`/`m` to `fpm.toml` link flags for static `librgsafemath.a` portability on older glibc sysroots.


0.4.2 (2026-12-17)

# Bugfixes

- Fix `gauss_jacobi_scale` on NumPy `< 2.1` (Python 3.9 `cp39-abi3` wheel) when scaling read-only NumPy arrays or mixed `DLPackBuffer` + sequence inputs (`BufferError` fallback to `scale_buf` + writable coercion).


0.4.1 (2026-12-17)

# Bugfixes

- Harden DLPack v1.0: IS_COPIED and v0.8 write guards, NumPy < 2.3 writable coverage for xp=np and device="cpu", subinterpreter and finalization safety, capsule spec compliance, thread-safe factor_hpow, a Rust isize::MAX check, and 32-bit overflow guards.

# Misc

- Publish the Rust crate through crates.io OIDC Trusted Publishing in .github/workflows/publish.yml, guard force-pushes to asv-results, and fix docs and benchmark consistency.


0.4.0 (2026-12-17)

# Features

- Add zero-copy DLPack v1.0 / v0.8 support across C (`GaussJacobiQuadDLPack.h`), CPython (`DLPackBuffer`, `gauss_jacobi_dlpack`, `gauss_jacobi_into`, `gauss_jacobi_scale_dlpack`, Array API `xp=` and explicit `device=` placement, CUDA/ROCm pinned host direct writes, and explicit rejection of silent GPU-to-CPU copies), and Rust (`--features dlpack` via `dlpk`).
- Upgrade `rgsafemath` to `v0.6.0` across Meson (`subprojects/rgsafemath.wrap`), Rust (`rgsafemath-core = "0.6.0"`), and Docker CAF CI, and remove redundant intermediate copy arrays in `GaussJacobiQuadCCompat.f90`.

# Improved Documentation

- Unify all Org-mode guides and API references into a single Doxygen (`doxyYoda`) site (`docs/scripts/export_doxygen_pages.py`), add user stories and head-to-head speed/accuracy benchmarks (`docs/orgmode/explanation/benchmarks.org`), and publish an interactive `asv-tachyon` benchmark dashboard at `/bench/` with `asv-perch` PR comments.


0.3.0 (2026-12-17)

# Features

- Accelerate `gauss_jacobi_scale` on non-integer powers with a double-double Ziv EFT pre-filter while preserving exact binary64 ties-to-even rounding and fallback to 1280-bit arithmetic on near-ties, extreme exponents, and subnormals.
- Integrate `rgsafemath` (`v0.5.3`) directly across the Fortran quadrature kernels (`sincospi_certified_slice`, `exp_certified_slice`, `blue_norm2`, `safe_givens`, `sum2`, `dot2`) via Meson (`subprojects/rgsafemath.wrap` or pkg-config) and `fpm` (`external-modules = ["rgsafemath"]`), with no duplicated pure-Fortran reimplementation.
- Upgrade `bogaert` to true O(n) iteration-free 4-term Gauss-Legendre node and weight asymptotics, `glr` to an O(n) 3-term Jacobi ODE Taylor march from the center root with Halley polish and Sturm sign-variation safeguarding, `rec` to precomputed-recurrence tiled Halley iterations with Sturm safeguarding, `algo665_dc` to O(n^2)-time / O(n)-space Cuppen-Gu-Eisenstat divide-and-conquer, centered Stirling odd-power log-gamma weight ratios through M^-9, and recalibrate `select_method_auto` with Pareto-optimal thresholds fitted from paired timing and 35-digit mpmath sweeps.
- Wire the pure-Rust `spectral` feature in `gauss-jacobi-quad` to `rgsafemath-core` v0.5.3 (`Sum2`, `dot2`, `comp_clenshaw`, `sinhc_pair_certified`, `sincospi_certified_slice`, `cospi_certified_slice`, `exp_certified`, `phi1_certified`, `phi2_certified`, `ln1p_certified`, `log_sum_exp_certified`).

# Improved Documentation

- Document the `rgsafemath` dependency, updated `select_method_auto` Pareto thresholds, and the O(n) Bogaert and GLR algorithms across the Org-mode docs and crate README.


0.2.11 (2026-12-14)

# Bugfixes

- Fixed `glr_caf` nodes for large order and for large Jacobi parameters. Newton starts from the Hale-Townsend cosine guess. When the larger parameter exceeds 10, a Sturm count rejects a neighbour zero and bisection restores that index.
- The Python package version matches the release. A version bump rewrites pyproject.toml and the Python version strings as PEP 440, the gauss-jacobi-quad crate as SemVer, and tbump.toml current as the release triple.

# Improved Documentation

- Added a weekly refresh of public download counts, the Zenodo archive total, and a summary chart on the usage page.
- The API and guide share the gjq.rgoswami.me address, searchable method references and a download summary.


0.2.8 (2026-12-08)

# Bugfixes

- Synchronized `gauss-jacobi-quad` crate version in `Cargo.toml`/`Cargo.lock`, added `liblapacke-dev` to PyPI sdist workflow, updated pinned GitHub Actions SHAs, and fixed version-parse test.


0.2.7 (2026-12-08)

# Features

- Add a sweep that reports max relative node and weight errors for each quadrature algorithm. ([#6](https://github.com/HaoZeke/GaussJacobiQuad/issues/6))
- Map Gauss-Jacobi nodes and weights from [-1, 1] onto an arbitrary interval [a, b]. ([#10](https://github.com/HaoZeke/GaussJacobiQuad/issues/10))
- Nodes on [a, b] are one ties-to-even binary64 rounding of (b-a)/2 * x + (a+b)/2. Weights are one ties-to-even binary64 rounding of w * H**(alpha+beta+1), where H is the binary64 half-width fl((b-a)/2) and a flushed H is 2**-1075. A non-finite scaled node or weight is GJP_ERR_BOUNDS (status 7) and leaves both buffers unchanged. ([#10](https://github.com/HaoZeke/GaussJacobiQuad/issues/10))
- Added a single file exporter for external libraries, which concatenates required files into one and updates the headers accordingly. ([#10](https://github.com/HaoZeke/GaussJacobiQuad/issues/10))
- The installed C header `gjp_version.h` defines `GJP_VERSION_MAJOR`, `GJP_VERSION_MINOR`, `GJP_VERSION_PATCH`, `GJP_VERSION_STRING`, and `GJP_VERSION`. The Fortran module `gjp_version` exposes the same values and `gjp_get_version`, and is installed under `include/gaussjacobiquad/<compiler-id>-<compiler-version>/`. ([#33](https://github.com/HaoZeke/GaussJacobiQuad/issues/33))

# Misc

- Release engineering now uses cocogitto (`cog`) for semver/tags and towncrier for `NEWS.md`; see `docs/release.md`. ([#32](https://github.com/HaoZeke/GaussJacobiQuad/issues/32))
- Meson now installs `libGaussJacobiQuad`; the previous library name `libGaussJacobiQaud` was a typo. ([#34](https://github.com/HaoZeke/GaussJacobiQuad/issues/34))
- Migrated Sphinx documentation to Org-mode only and updated GitHub Actions artifact pins.


# 0.2.6 (2026-07-09)

## Packaging

- Actually ship free-threaded **cp314t** wheels (cibuildwheel 3.2.1); GIL path
  remains one `cp39-abi3` wheel covering 3.9–3.14. (ft_314_ship)

## Bug fixes

- CI: pin GIL Python 3.12 for abi3 package tests; isolate ctypes `PYTHONPATH`
  so extension tests are not shadowed by `interfaces/PyInterface`. (ci_py_iso)
- Docs CI: use official pandoc (conda pandoc hung on `methods.org`); Doxygen
  without bibtex/graphviz stalls; narrative export via Python subprocess. (ci_docs)

# 0.2.5 (2026-07-09)

## Packaging

- Free-threaded wheels for **3.14t** as well as 3.13t; GIL path remains one
  `cp39-abi3` wheel (covers 3.9–3.14). (ft_314)
- CI: install extension for package tests; link LAPACKE; fix docs artifact
  action; CAF Nix env gcc/gfortran conflict. (ci_green)

# 0.2.4 (2026-07-09)

## Features

- Real multi-image CAF for the new methods: `bogaert_caf` (half-node partition),
  `glr_caf` (independent k-th starters + Newton, not broadcast-only), CAF-aware
  `auto` (`num_images()>1` → `*_caf`), and batch support for sturm/glr/bogaert.
  (caf_new_methods)

## Documentation

- Diátaxis docs synced for CAF method table, auto multi-image policy, method
  names, Fortran/Python API, and Stable ABI + free-threaded packaging. (docs_caf)

# 0.2.3 (2026-07-08)

## Packaging

- Ship **both** tracks: one Stable ABI wheel (`cp39-abi3`) for CPython 3.9+ GIL
  builds, **and** free-threaded wheels (`cp313t`, full C API + `Py_MOD_GIL_NOT_USED`).
  Free-threaded is a separate ABI and cannot share abi3. (stable_abi_ft)

# 0.2.2 (2026-07-08)

## Packaging

- Build the CPython extension against the **Stable ABI** (`Py_LIMITED_API` 3.9 /
  meson `limited_api: '3.9'`). (stable_abi)

# 0.2.1 (2026-07-08)

## Features

- Ship a real CPython extension wheel (`gauss_jacobi_quad._core`) over the ISO_C_BINDING C ABI (`gauss_jacobi_rule_c`): multi-phase init (PEP 489), heap `GaussJacobiError` in module state. Root meson-python packaging; no `GJP_CINTERP` required for the installed wheel. (c_py_extension)
- Add ASV benchmark campaign on PRs (`Benchmark PR` + `asv-perch` commenter), with wall-time and SciPy `max|Δx|` trackers. (asv_pr)

## Bug fixes

- Fix `glr` for high α,β: Bessel-endpoint first-root starter + left-root guard (was skipping the leftmost zero and lagging by one index vs SciPy). (glr_high_ab)

# 0.2.0 (2026-07-08)

## Features

- Add Bogaert Legendre asymptotics (`bogaert`), Glaser–Liu–Rokhlin-style Prüfer+Newton (`glr`/`glr_caf`), and a single public entry `gauss_jacobi_rule` with optional method / `auto` selection via `select_method_auto`. (bogaert_glr_auto)
- Improve C/C++ ergonomics (`gauss_jacobi_rule_c` with status codes and auto method) and Python bindings over the C ABI. (c_py_bindings)
- Add Coarray batch API `gauss_jacobi_batch_caf` so independent rules for rec, gw, and algo665 are partitioned across images (multi-image speedup for eigensolve methods). (caf_batch)
- Add Coarray Fortran path `rec_caf`: partition independent recurrence Newton nodes across images and gather with coarrays (`this_image` / `num_images` / `sync all`). Build with `-fcoarray=single` (or multi-image CAF when available). (caf_rec)
- Add crates.io Rust crate `gauss-jacobi-quad` and packaging CI for PyPI OIDC publish. (rust_pypi_packages)
- Add `sturm` / `sturm_caf` Golub–Welsch paths: Sturm bisection of the Jacobi tridiagonal plus inverse iteration, with Coarray ownership over eigenvalue indices (CAF-friendly alternative to sequential `imtqlx`). (sturm)
- Add SymPy-based accuracy matrix (`scripts/sympy_accuracy.py`) covering all single-image methods across mild, high-α/β, Legendre, and auto regimes. (sympy_accuracy)
- Added a variant of algorithm 665, refactored into gjp_common to
  accentuate similarities between 665 and standard GW (7.algo665)


0.1.0 (2023-08-26)

### Features

- Added a CLI for validating against SciPy
- Added an ISO_C_BINDING compatible interface and a C header
- Added an f2py generated wrapper for Python interoperability
- Implemented the Golub-Welsch algorithm with newer LAPACK routines
- Wrote a CLI for obtaining formatted results from SymPy

### Improved Documentation

- Added benchmarks and a discussion on the interfaces (#8)

### Misc

-
