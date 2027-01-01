project('gaussjacobiquad', ['c', 'fortran'],
       version: '0.6.6',
  default_options : [
    'warning_level=everything',
    'buildtype=release',
  ])
# warning_level=everything: gfortran level 3+ adds -fimplicit-none.
# CI and wheels override -Dwarning_level=1.

_args = [] # Extra arguments
_deps = [] # Dependencies
_py_pkg = get_option('python_package')

# Languages / compilers
cc = meson.get_compiler('c')
_fc = meson.get_compiler('fortran')
fs = import('fs')

# Coarray Fortran for rec_caf (this_image / num_images / coarrays).
# Override with -Dfcoarray=lib when linking OpenCoarrays multi-image.
_caf_mode = get_option('fcoarray')
if _fc.get_id() == 'gcc'
  _args += '-fcoarray=' + _caf_mode
endif

# Safe per-TU HPC flags: never use -ffast-math or -ffinite-math-only because
# ieee_is_finite and EFT rounding rely on strict IEEE-754 semantics.
# The objects are position independent, and without -fno-semantic-interposition
# gfortran does not inline a public procedure of the same module.
_hpc_args = []
if get_option('buildtype') != 'debug'
  _hpc_args = _fc.get_supported_arguments([
    '-fno-math-errno',
    '-fno-trapping-math',
    '-fno-semantic-interposition',
    '-ftree-vectorize',
    '-fvect-cost-model=dynamic',
  ])
endif
_eft_args = _fc.get_supported_arguments(['-ffp-contract=off'])

# ---------------------- Dependencies
# Unified LP64 BLAS/LAPACK backend selection shared across GaussJacobiQuad,
# featom, and rgpot. auto prefers FlexiBLAS (one runtime-switchable LP64
# wrapper over BLAS/LAPACK), then OpenBLAS, then Netlib lapack+blas, then
# MKL. Explicit values are strict and never fall back to a second BLAS.
_blas_req = get_option('blas_backend')
_blas_backend = ''
_blas_deps = []

if _blas_req == 'flexiblas' or _blas_req == 'auto'
  _fb = dependency('flexiblas', required: false)
  if not _fb.found()
    _fb = cc.find_library('flexiblas', required: false)
  endif
  if _fb.found()
    _blas_deps = [_fb]
    _blas_backend = 'flexiblas'
  elif _blas_req == 'flexiblas'
    error('blas_backend=flexiblas requested, but libflexiblas was not found')
  endif
endif

if _blas_backend == '' and (_blas_req == 'openblas' or _blas_req == 'auto')
  _ob = dependency('openblas', required: false)
  if not _ob.found()
    _ob = cc.find_library('openblas', required: false)
  endif
  if _ob.found()
    _blas_deps = [_ob]
    _blas_backend = 'openblas'
  elif _blas_req == 'openblas'
    error('blas_backend=openblas requested, but libopenblas was not found')
  endif
endif

if _blas_backend == '' and (_blas_req == 'netlib' or _blas_req == 'auto')
  _lapack = dependency('lapack', required: false)
  _blas = dependency('blas', required: false)
  if _lapack.found()
    _blas_deps = [_lapack]
    if _blas.found()
      _blas_deps += _blas
    endif
    _blas_backend = 'netlib'
  else
    _lapack_lib = cc.find_library('lapack', required: false)
    if _lapack_lib.found()
      _blas_deps = [_lapack_lib]
      _blas_lib = cc.find_library('blas', required: false)
      if _blas_lib.found()
        _blas_deps += _blas_lib
      endif
      _blas_backend = 'netlib'
    elif _blas_req == 'netlib'
      error('blas_backend=netlib requested, but liblapack was not found')
    endif
  endif
endif

if _blas_backend == '' and (_blas_req == 'mkl' or _blas_req == 'auto')
  _mkl = dependency('mkl-dynamic-lp64-seq', required: false)
  if not _mkl.found()
    _mkl = dependency('mkl-sdl', required: false)
  endif
  if _mkl.found()
    _blas_deps = [_mkl]
    _blas_backend = 'mkl'
  elif _blas_req == 'mkl'
    error('blas_backend=mkl requested, but mkl-dynamic-lp64-seq/mkl-sdl was not found')
  endif
endif

if _blas_backend == ''
  error('No LP64 BLAS/LAPACK backend found (tried flexiblas, openblas, netlib, mkl)')
endif
_deps += _blas_deps

# Prefer LAPACKE_dsteqr when exported by the chosen BLAS/LAPACK backend.
# Otherwise bind the native Fortran DSTEQR routine directly from the chosen
# backend so FlexiBLAS builds without LAPACKE never pull a secondary
# liblapacke -> libblas/libopenblas DT_NEEDED backdoor. Only probe separate
# liblapacke for Netlib when Fortran dsteqr is unavailable.
_gjp_f77_dsteqr_probe = '''
program probe_dsteqr
  implicit none
  integer, parameter :: dp = kind(0.d0)
  real(dp) :: d(1), e(1), z(1, 1), w(1)
  integer :: info
  interface
    subroutine dsteqr(compz, n, d, e, z, ldz, work, info)
      implicit none
      integer, parameter :: dp = kind(0.d0)
      character(len=1), intent(in) :: compz
      integer, intent(in) :: n, ldz
      integer, intent(out) :: info
      real(dp), intent(inout) :: d(*), e(*), z(ldz, *), work(*)
    end subroutine dsteqr
  end interface
  d = 0.0_dp
  e = 0.0_dp
  z = 0.0_dp
  w = 0.0_dp
  call dsteqr('N', 0, d, e, z, 1, w, info)
end program probe_dsteqr
'''

if cc.has_function('LAPACKE_dsteqr', dependencies: _blas_deps)
  _gjp_lapack_src = 'src/gjp_lapack.f90'
  _gjp_lapack_abi = 'lapacke'
elif _fc.links(
  _gjp_f77_dsteqr_probe,
  dependencies: _blas_deps,
  name: 'Fortran dsteqr in ' + _blas_backend,
)
  _gjp_lapack_src = 'meson/gjp_lapack_fortran.f90'
  _gjp_lapack_abi = 'fortran'
elif _blas_backend == 'netlib'
  _lapacke = dependency('lapacke', required: false)
  if not _lapacke.found()
    _lapacke = cc.find_library('lapacke', required: true)
  endif
  _deps += _lapacke
  _gjp_lapack_src = 'src/gjp_lapack.f90'
  _gjp_lapack_abi = 'lapacke'
else
  error(
    'Selected BLAS/LAPACK backend "' + _blas_backend
    + '" exports neither LAPACKE_dsteqr nor Fortran dsteqr',
  )
endif

# Require the same arithmetic floor for both halves of the Fortran interface.
_rg_min = '>=0.25.0'
_rg_dep = dependency('rgsafemath', version: _rg_min, required: false)
_rg_f90_dep = dependency('rgsafemath_f90', version: _rg_min, required: false)
if not _rg_dep.found() or not _rg_f90_dep.found()
  _rg_sp = subproject(
    'rgsafemath',
    default_options: [
      'build_tests=false',
      'build_fortran=true',
      'with_highway=disabled',
      'with_par=false',
      'werror=false',
    ],
    required: true,
  )
  _rg_dep = _rg_sp.get_variable('rgsafemath_dep')
  _rg_f90_dep = _rg_sp.get_variable('rgsafemath_f90_dep')
endif
_rg_deps = [_rg_dep, _rg_f90_dep]
_args += _fc.get_supported_arguments(['-Wno-missing-include-dirs'])

# C executables still link with cc even when link_language is fortran.
# libgfortran then needs libquadmath from the gfortran private libdir.
_qm = run_command(_fc, '-print-file-name=libquadmath.so', check: false)
if _qm.returncode() == 0
  _qm_path = _qm.stdout().strip()
  if fs.is_absolute(_qm_path) and fs.exists(_qm_path)
    _deps += cc.find_library('quadmath', dirs: [fs.parent(_qm_path)], required: false)
  endif
endif

summary({
  'BLAS backend': _blas_backend,
  'LAPACK dsteqr ABI': _gjp_lapack_abi,
  'rgsafemath': _rg_dep.version(),
}, section: 'Dependencies')

# Constants, types and double-double arithmetic, compiled with
# -ffp-contract=off. TwoSum has no multiplies and TwoProd calls C fma, so
# the error terms are also exact in an fpm build, which has no such flag.
# With it the remaining binary64 sums of products give the same bits in
# every build.
_gjp_eft_sources = files(
  'src/gjp_constants.f90',
  'src/gjp_types.f90',
  'src/gjp_dd.f90',
  'src/gjp_common.f90',
)

# Fortran compute kernels (compiled with safe vectorization flags)
_gjp_kernel_sources = files(
  'src/gjp_images.f90',
  'src/gjp_gst.f90',
  'src/gjp_ends.f90',
  'src/gjp_refine.f90',
  'src/gjp_rec.f90',
  'src/gjp_glr.f90',
  _gjp_lapack_src,
  'src/gjp_imtqlx.f90',
  'src/gjp_imtqlx_dc.f90',
  'src/gjp_gw.f90',
  'src/gjp_algo665.f90',
  'src/gjp_sturm.f90',
  'src/gjp_legendre_table.f90',
  'src/gjp_bogaert.f90',
  'src/gjp_auto.f90',
  'src/gjp_methods.f90',
  'src/gjp_lobatto.f90',
  'src/gjp_caf.f90',
)

# ---------------------- Native library / apps / C ABI (skip install when packaging wheel)
if not _py_pkg
  # C header is generated. The Fortran module is src/gjp_version.f90 so fpm
  # (no configure_file) and meson compile the same constants.
  # Packing matches tblite: 10000*major + 100*minor + patch, each in 0..99.
  _py = find_program('python3', required: true)
  _gjp_parsed = run_command(
    _py,
    files('scripts/parse_gjp_version.py'),
    '--check-fortran',
    files('src/gjp_version.f90'),
    meson.project_version(),
    check: true,
  )
  _gjp_nums = _gjp_parsed.stdout().strip().split()
  _gjp_major = _gjp_nums[0]
  _gjp_minor = _gjp_nums[1]
  _gjp_patch = _gjp_nums[2]
  _gjp_ver_data = configuration_data()
  _gjp_ver_data.set('GJP_VERSION_MAJOR', _gjp_major)
  _gjp_ver_data.set('GJP_VERSION_MINOR', _gjp_minor)
  _gjp_ver_data.set('GJP_VERSION_PATCH', _gjp_patch)
  _gjp_ver_data.set('GJP_VERSION_STRING', meson.project_version())
  _is_sub = meson.is_subproject()

  gjp_version_h = configure_file(
    input: 'interfaces/CInterface/gjp_version.h.in',
    output: 'gjp_version.h',
    configuration: _gjp_ver_data,
    install: not _is_sub,
    install_dir: get_option('includedir'),
  )
  # Compiler-specific, same layout tblite uses for installed .mod files.
  _mod_sub = meson.project_name() + '/' + _fc.get_id() + '-' + _fc.version()

  gjp_eft = static_library(
    'gjp_eft',
    sources: _gjp_eft_sources,
    fortran_args: _args + _hpc_args + _eft_args,
    dependencies: _deps + _rg_deps,
    pic: true,
    install: false,
  )

  gjp_kernels = static_library(
    'gjp_kernels',
    sources: _gjp_kernel_sources,
    link_with: [gjp_eft],
    include_directories: gjp_eft.private_dir_include(),
    fortran_args: _args + _hpc_args,
    dependencies: _deps + _rg_deps,
    pic: true,
    install: false,
  )

  # GaussJacobiQuad.f90 contains exact Ziv EFT TwoSum/TwoProd scaling and
  # ieee_is_finite checks, so compile it with -ffp-contract=off.
  gjplib = library(
    'GaussJacobiQuad',
    sources: files('src/GaussJacobiQuad.f90', 'src/gjp_version.f90'),
    link_whole: [gjp_eft, gjp_kernels],
    include_directories: [gjp_eft.private_dir_include(), gjp_kernels.private_dir_include()],
    fortran_args: _args + _eft_args,
    dependencies: _deps + _rg_deps,
    install: not _is_sub,
  )

  _gjp_mod_inc = [
    gjplib.private_dir_include(),
    gjp_kernels.private_dir_include(),
    gjp_eft.private_dir_include(),
  ]

  gaussjacobiquad_dep = declare_dependency(
    link_with: gjplib,
    # .mod files are written to the library private build dirs. Export both
    # directories so a subproject consumer can `use GaussJacobiQuad` or helpers.
    include_directories: _gjp_mod_inc,
    dependencies: _deps + _rg_deps,
  )
  meson.override_dependency('gaussjacobiquad', gaussjacobiquad_dep)

  if not _is_sub
  test_dep_mod = executable('test_dep_mod',
    sources: files('test/test_dep_mod.f90'),
    dependencies: gaussjacobiquad_dep,
    fortran_args: _args,
    link_language: 'fortran',
  )
  test('dep_mod', test_dep_mod)

  # Tracked install so `ninja uninstall` removes gjp_version.mod. The copy
  # also lands in the build root, which the uninstalled pkg-config file
  # already searches via -I${prefix}.
  _gjp_version_mod = custom_target(
    'gjp_version_mod',
    input: gjplib,
    output: 'gjp_version.mod',
    command: [_py, files('scripts/install_gjp_mod.py'), '--stage', '@INPUT@', '@OUTPUT@'],
    install: true,
    install_dir: get_option('includedir') / _mod_sub,
    build_by_default: true,
  )

  # ---------------------- Applications

  gjp_quad = executable('gjp_quad',
                        sources: [
                          'app/gjp_quad.f90',
                        ],
                        include_directories: _gjp_mod_inc,
                        fortran_args: _args,
                        link_with: [gjplib],
                        dependencies: _deps,
                        link_language: 'fortran',
                        install: true,
  )

  gjp_quad_rec = executable('gjp_quad_rec',
                        sources: [
                          'app/gjp_quad_rec.f90',
                        ],
                        include_directories: _gjp_mod_inc,
                        fortran_args: _args,
                        link_with: [gjplib],
                        dependencies: _deps,
                        link_language: 'fortran',
                        install: true,
  )

  gjp_quad_gw = executable('gjp_quad_gw',
                        sources: [
                          'app/gjp_quad_gw.f90',
                        ],
                        include_directories: _gjp_mod_inc,
                        fortran_args: _args,
                        link_with: [gjplib],
                        dependencies: _deps,
                        link_language: 'fortran',
                        install: true,
  )

  gjp_quad_algo665 = executable('gjp_quad_algo665',
                        sources: [
                          'app/gjp_quad_algo665.f90',
                        ],
                        include_directories: _gjp_mod_inc,
                        fortran_args: _args,
                        link_with: [gjplib],
                        dependencies: _deps,
                        link_language: 'fortran',
                        install: true,
  )

  # ---------------------- Interfaces (C/C++ ABI)

  # Install public C headers
  install_headers(
    'interfaces/CInterface/GaussJacobiQuadCInterp.h',
    'interfaces/CInterface/GaussJacobiQuadDLPack.h',
  )

  gjp_cinterp = library('gjp_cinterp',
                        sources: [
                          'src/GaussJacobiQuadCCompat.f90',
                          'interfaces/CInterface/GaussJacobiQuadCInterp.c',
                          'interfaces/CInterface/GaussJacobiQuadDLPack.c',
                        ],
                        include_directories: [
                          include_directories('interfaces/CInterface'),
                        ] + _gjp_mod_inc,
                        fortran_args: _args,
                        link_with: [gjplib],
                        dependencies: _deps,
                        install: true,
  )

  # Header dir and the installed module dir. subdirs '.' is ${includedir}
  # (gjp_version.h). _mod_sub is the gjp_version.mod directory.
  # libraries: puts -lGaussJacobiQuad on Libs. gjp_get_version is defined in
  # that library; a shared -lgjp_cinterp does not resolve it.
  pkg = import('pkgconfig')
  pkg.generate(
    gjp_cinterp,
    name: 'gjp_cinterp',
    description: 'GaussJacobiQuad C ABI (gauss_jacobi_rule_c)',
    version: meson.project_version(),
    filebase: 'gjp_cinterp',
    libraries: gjplib,
    subdirs: ['.', _mod_sub],
    variables: {'moduledir': '${includedir}/' + _mod_sub},
    uninstalled_variables: {'moduledir': '${prefix}'},
  )

  c_cli_gjpq = executable('c_cli_gjpq',
                         sources: [
                           'interfaces/CInterface/c_cli_gjpq.c',
                         ],
                         include_directories: include_directories('interfaces/CInterface'),
                         link_with: [gjp_cinterp],
                         dependencies: _deps,
                         link_language: 'fortran',
                         install: true,
  )

  test_c_rule = executable('test_c_rule',
                          sources: [
                            'interfaces/CInterface/test_c_rule.c',
                          ],
                          include_directories: include_directories('interfaces/CInterface'),
                          link_with: [gjp_cinterp],
                          dependencies: _deps,
                          link_language: 'fortran',
                          install: false,
  )
  test('c_rule', test_c_rule)

  test_scale = executable('test_scale_interval',
                         sources: ['test/test_scale_interval.f90'],
                         include_directories: _gjp_mod_inc,
                         fortran_args: _args,
                         link_with: [gjplib],
                         dependencies: _deps,
                         link_language: 'fortran',
                         install: false,
  )
  test('scale_interval', test_scale)

  test_dd_weights = executable('test_dd_weights',
    sources: ['test/test_dd_weights.f90'],
    include_directories: _gjp_mod_inc,
    fortran_args: _args,
    link_with: [gjplib],
    dependencies: _deps,
    link_language: 'fortran',
    install: false,
  )
  test('dd_weights', test_dd_weights, timeout: 180)

  test_dd = executable('test_dd',
    sources: ['test/test_dd.f90'],
    include_directories: _gjp_mod_inc,
    fortran_args: _args,
    link_with: [gjplib],
    dependencies: _deps,
    link_language: 'fortran',
    install: false,
  )
  test('dd', test_dd)

  # Both read the rounded 60-digit rules of scripts/make_reference_rules.py.
  _gjp_references = files('test/data/reference_rules.csv')
  foreach _name, _limit : {'reference_rules': 180, 'rule_family': 60}
    _reference_test = executable('test_' + _name,
      sources: ['test/reference_data.f90', 'test/test_' + _name + '.f90'],
      include_directories: _gjp_mod_inc,
      fortran_args: _args,
      link_with: [gjplib],
      dependencies: _deps,
      link_language: 'fortran',
      install: false,
    )
    test(_name, _reference_test, args: _gjp_references, timeout: _limit)
  endforeach

  test_glr_caf_large = executable('test_glr_caf_large',
    sources: ['test/test_glr_caf_large.f90'],
    include_directories: _gjp_mod_inc,
    fortran_args: _args,
    link_with: [gjplib],
    dependencies: _deps,
    link_language: 'fortran',
    install: false,
  )
  test('glr_caf_large', test_glr_caf_large, timeout: 180)

  test_c_version = executable('test_c_version',
    sources: ['interfaces/CInterface/test_c_version.c', gjp_version_h],
    c_args: [
      '-DEXPECT_MAJOR=' + _gjp_major,
      '-DEXPECT_MINOR=' + _gjp_minor,
      '-DEXPECT_PATCH=' + _gjp_patch,
      '-DEXPECT_STRING="' + meson.project_version() + '"',
    ],
  )
  test('c_version', test_c_version)

  test_gjp_version = executable('test_gjp_version',
    sources: 'interfaces/CInterface/test_gjp_version.f90',
    include_directories: _gjp_mod_inc,
    fortran_args: _args,
    link_with: [gjplib],
    dependencies: _deps,
    link_language: 'fortran',
  )
  test('fortran_version', test_gjp_version, args: [
    _gjp_major, _gjp_minor, _gjp_patch, meson.project_version(),
  ])

  test('version_parse', _py, args: [files('test/test_gjp_version_parse.py')])
  test('version_agree', _py, args: [files('test/test_gjp_version_agree.py')])
  _sh = find_program('sh')
  test(
    'pkgconfig_c_consumer',
    _sh,
    args: [files('ci/test_pkgconfig_consumer.sh'), meson.current_build_dir()],
  )
  # `meson test` builds test executables only. The uninstalled .pc
  # reads gjp_version.mod from the build root, so stage it first.
  test(
    'pkgconfig_uninstalled_mod',
    _sh,
    args: [files('ci/test_pkgconfig_uninstalled_mod.sh'), meson.current_build_dir()],
    depends: _gjp_version_mod,
  )
  # Clean fpm install must ship gjp_version.mod and link a consumer.
  test(
    'fpm_install_version',
    _sh,
    args: [files('ci/test_fpm_install_version.sh'), meson.current_build_dir()],
    timeout: 900,
  )
  # Wheel config (pyproject.toml -Dpython_package=true) must compile gjp_version.
  test(
    'python_package_compile',
    _sh,
    args: [files('ci/test_python_package_compile.sh')],
    timeout: 900,
    is_parallel: false,
  )
  endif
endif

# ---------------------- CPython extension (meson-python / PyPI)
# Self-contained module: links Fortran kernels + C ABI into one .so (no GJP_CINTERP).
if _py_pkg
  py = import('python').find_installation(pure: false)
  py_dep = py.dependency()
  py_deps = [py_dep] + _deps + _rg_deps
  # gfortran runtime when the C linker drives the shared object
  _gfrt = cc.find_library('gfortran', required: false)
  if _gfrt.found()
    py_deps += _gfrt
  endif
  _qm = cc.find_library('quadmath', required: false)
  if _qm.found()
    py_deps += _qm
  endif
  _m = cc.find_library('m', required: false)
  if _m.found()
    py_deps += _m
  endif

  gjp_eft_py = static_library(
    'gjp_eft_py',
    sources: _gjp_eft_sources,
    fortran_args: _args + _hpc_args + _eft_args,
    dependencies: _deps + _rg_deps,
    pic: true,
    install: false,
  )

  gjp_kernels_py = static_library(
    'gjp_kernels_py',
    sources: _gjp_kernel_sources,
    link_with: [gjp_eft_py],
    include_directories: gjp_eft_py.private_dir_include(),
    fortran_args: _args + _hpc_args,
    dependencies: _deps + _rg_deps,
    pic: true,
    install: false,
  )

  # Same module the native library adds beside _gjp_kernel_sources. The facade
  # uses gjp_version, so a wheel that omits it fails with gjp_version.mod missing.
  _ext_sources = files(
    'python/src/gauss_jacobi_quad/_core.c',
    'interfaces/CInterface/GaussJacobiQuadCInterp.c',
    'interfaces/CInterface/GaussJacobiQuadDLPack.c',
    'src/GaussJacobiQuadCCompat.f90',
    'src/GaussJacobiQuad.f90',
    'src/gjp_version.f90',
  )

  # Free-threaded CPython is a different ABI: full C API + Py_mod_gil, not abi3.
  _py_is_ft = run_command(
    py, '-c',
    'import sysconfig; v = sysconfig.get_config_var("Py_GIL_DISABLED"); print(1 if str(v) == "1" else 0)',
    check: true,
  ).stdout().strip() == '1'

  if _py_is_ft
    py.extension_module(
      '_core',
      sources: _ext_sources,
      link_whole: [gjp_eft_py, gjp_kernels_py],
      include_directories: [
        include_directories('interfaces/CInterface'),
        gjp_eft_py.private_dir_include(),
        gjp_kernels_py.private_dir_include(),
      ],
      dependencies: py_deps,
      fortran_args: _args + _eft_args,
      c_args: ['-DGJP_FULL_API=1'],
      install: true,
      subdir: 'gauss_jacobi_quad',
      link_language: 'fortran',
    )
  else
    py.extension_module(
      '_core',
      sources: _ext_sources,
      link_whole: [gjp_eft_py, gjp_kernels_py],
      include_directories: [
        include_directories('interfaces/CInterface'),
        gjp_eft_py.private_dir_include(),
        gjp_kernels_py.private_dir_include(),
      ],
      dependencies: py_deps,
      fortran_args: _args + _eft_args,
      # Stable ABI: one abi3 wheel for CPython >= 3.9 (see Py_LIMITED_API in _core.c)
      limited_api: '3.9',
      install: true,
      subdir: 'gauss_jacobi_quad',
      link_language: 'fortran',
    )
  endif


  py.install_sources(
    [
      'python/src/gauss_jacobi_quad/__init__.py',
      'python/src/gauss_jacobi_quad/cli.py',
    ],
    pure: false,
    subdir: 'gauss_jacobi_quad',
  )
endif
