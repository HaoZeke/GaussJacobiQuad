# Multi-image coarray toolchain image (nix + dockerTools)

Reproducible **gfortran + `mpich` + OpenCoarrays** stack for GaussJacobiQuad
Coarray Fortran (CAF) via `rec_caf`. OpenMPI is **not** used: OpenCoarrays
refuses OpenMPI with gfortran >= 14.

## Packages (flake)

| Attr | What |
|------|------|
| `.#opencoarrays` | `libcaf_mpi` + `caf` / `cafrun` against nixpkgs `mpich` |
| `.#tools` | Full env: gfortran, mpich, OpenCoarrays, fpm, openblas, pytest |
| `.#oci` | Open Container Initiative (OCI) image (`docker load < result`) |
| `.#oci-stream` | Stream script: `./result | docker load` |
| `.#devShells.default` | Interactive multi-image CAF shell |

## Build locally (needs Nix flakes)

```bash
cd docker/caf
# library only
nix build .#opencoarrays -L

# multi-image smoke (num_images=2)
nix build .#checks.x86_64-linux.opencoarrays-probe -L   # or: nix flake check

# Docker image
nix build .#oci -o gjp-caf-image
docker load < gjp-caf-image
docker run --rm -v "$PWD/../..":/work -w /work \
  ghcr.io/haozeke/gaussjacobiquad-caf:latest \
  bash docker/caf/ci-entrypoint.sh
```

From the repository root, run the same checks in the development shell.
Meson builds the C and Fortran archives from the rgsafemath wrap. The fpm
driver reuses those archives and the compiler's module directory.

```bash
nix develop ./docker/caf -c bash docker/caf/ci-entrypoint.sh
nix develop ./docker/caf -c sh ci/fpm.sh bbdir-caf run gjp_bench_caf \
  --runner "cafrun -n 4" -- single rec_caf 4096 0.5 0.5 3 1
```

## CI

Workflow `.github/workflows/caf_multiimage.yml`:

1. Installs Nix on `ubuntu-latest`
2. Builds `docker/caf#oci` and loads it into Docker **or** uses `nix develop` /
   `nix shell` for the same toolchain
3. Builds GaussJacobiQuad with `-fcoarray=lib` + OpenCoarrays link flags
4. Runs `fpm test`, then compares single rules and batches on two, three and four images. Each driver must report the requested image count and exit successfully.

Once those driver checks pass on `main`, the CI workflow also pushes this OCI
image to `ghcr.io/haozeke/gaussjacobiquad-caf` under the tag `sha-<commit>`, the
first seven digits of the commit. The summary of the run has the digest to pull
it by:

```bash
docker pull ghcr.io/haozeke/gaussjacobiquad-caf@sha256:<digest>
```

No tag follows `main`: `latest` in the registry is the image of 0.5.1.

## Why this layout

- **`mpich`**, not OpenMPI, for gfortran CAF multi-image
- Recipe lives in-tree so CI and developers share one toolchain definition
- `dockerTools.buildLayeredImage` = pure Nix OCI (no host Dockerfile stages)

## Quirks

- OpenCoarrays **refuses OpenMPI** with gfortran >= 14; this flake hard-wires **`mpich`**.
- Release **2.10.2** is too old for gfortran >= 15 CAF ABI; `opencoarrays.nix` pins
  commit `74a5d0a` (post-2.10.2) which provides `caf_get_from_remote` / accessor registration.
- nixpkgs package name `fpm` is the **Ruby** packaging tool: this flake packages
  **fortran-lang fpm** as `fortran-fpm` / `fpm` on `PATH` via `fortran-fpm.nix`.
- OCI `buildEnv` must not list packages that re-export the same files: do **not**
  add `gcc` or `binutils` next to `gfortran` (shared `ld.bfd`), and do **not**
  add a separate `lapack` next to `openblas` (shared `liblapack.so.3`).
