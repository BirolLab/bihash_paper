project('bihash_benchmark', 'cpp', 'c',
        version : '1.0.0',
        license : 'GPL-3',
        default_options : [ 'cpp_std=c++17', 'buildtype=release', 'optimization=2', 'warning_level=2' ])

openmp_dep = dependency('openmp')
compiler = meson.get_compiler('cpp')

btllib_prefix = get_option('btllib_prefix')
if btllib_prefix != ''
  extra_compile_args = [ '-isystem', btllib_prefix / 'include' ]
  btllib_dep = compiler.find_library('btllib', dirs : [ btllib_prefix / 'lib' ])
  rpath_dir = btllib_prefix / 'lib'
else
  extra_compile_args = []
  btllib_dep = compiler.find_library('btllib')
  rpath_dir = ''
endif

add_project_arguments('-Wno-implicit-fallthrough', '-Wno-vla', language : 'cpp')
add_project_arguments('-Wno-implicit-function-declaration', language : 'c')

src_files = [
  'bihash_benchmark.cpp',
  'city.cc',
  'MurmurHash2.cpp',
  'xxhash.c'
]

executable('bihash_benchmark',
  src_files,
  cpp_args : extra_compile_args,
  c_args : extra_compile_args,
  dependencies : [ openmp_dep, btllib_dep ],
  build_rpath : rpath_dir,
  install_rpath : rpath_dir,
  install : true
)