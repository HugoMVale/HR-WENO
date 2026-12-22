testdrive_dep = dependency('test-drive', fallback: ['test-drive', 'testdrive_dep'],
  default_options: ['default_library=static'])
tester = executable('tester', files('main.f90', 'test_fluxes.f90', 'test_grid.f90',
  'test_hrweno.f90', 'test_status.f90', 'test_tvdode.f90'),
  dependencies: [hrweno_dep, testdrive_dep])
foreach s : ['tvdode', 'hrweno', 'fluxes', 'grid', 'status']
  test(s, tester, args: s)
endforeach
