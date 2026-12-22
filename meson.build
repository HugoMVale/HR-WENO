project(
  'hrweno',
  'fortran',
  version: '0.2.0',
  license: 'MIT',
  meson_version: '>=1.1',
  default_options: [
    'buildtype=release',
    'fortran_std=none',
  ],
)

fc = meson.get_compiler('fortran')

# Compiler flags
if fc.get_id() == 'gcc'
  add_project_arguments('-std=f2018', '-Wno-unused-dummy-argument', language: 'fortran')
  # Meson does not add run-time checks to debug builds
  if get_option('buildtype') == 'debug'
    add_project_arguments('-fcheck=bounds', language: 'fortran')
  endif
else
  warning('Compiler is @0@. If the build fails, try using the GCC compiler.'.format(fc.get_id()))
endif

# Library
hrweno_lib = static_library(
  meson.project_name(),
  sources: files(
    'src/hrweno_kinds.f90',
    'src/hrweno_status.f90',
    'src/hrweno_weno.f90',
    'src/hrweno_tvdode.f90',
    'src/hrweno_fluxes.f90',
    'src/hrweno_grids.f90',
  ),
)

hrweno_dep = declare_dependency(
  link_with: hrweno_lib,
  include_directories: hrweno_lib.private_dir_include(),
)

# Examples
if get_option('build_examples')
  subdir('example')
endif

# Tests
if get_option('build_tests')
  subdir('test')
endif
