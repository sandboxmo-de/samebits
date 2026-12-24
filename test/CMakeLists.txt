# samebits's tests. On the host they run under ctest. For the Wii (devkitPro's Wii.cmake) only the
# determinism digest is built, with its fx and f64 sections when those are on, as a DOL;
# scripts/run_wii.sh runs it in Dolphin.

if(NINTENDO_WII)
  add_executable(samebits_determinism_wii wii/wii_main.c determinism.c)
  target_link_libraries(samebits_determinism_wii PRIVATE samebits)
  ogc_create_dol(samebits_determinism_wii)
  return()
endif()

function(sb_test name)
  add_executable(${name} ${ARGN})
  target_link_libraries(${name} PRIVATE samebits)
  set_target_properties(${name} PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
  add_test(NAME ${name} COMMAND ${name})
endfunction()

# The names carry the library's, so a project that builds several libraries' tests has no clashes.
sb_test(sb_test_trig test_trig.c)
sb_test(sb_test_exp test_exp.c)
sb_test(sb_test_determinism test_determinism.c determinism.c)
sb_test(sb_test_version test_version.c)
# ops: the header-only operations, and its integer half in a file that has no floating point
sb_test(sb_test_ops test_ops.c test_ops_int.c)
# the full error sweep takes a few seconds; give slow emulated runs room
set_tests_properties(sb_test_trig sb_test_exp sb_test_determinism PROPERTIES TIMEOUT 1200)

# fx (SB_FX=ON, the default): every input against the correctly rounded digests, and the
# properties the header promises.
if(SB_FX)
  sb_test(sb_test_fx fx/test_fx.c)
endif()

# f64 (SB_F64=ON, the default): the generator's cases to the bit, the special values, the exact
# results and the symmetries.
if(SB_F64)
  sb_test(sb_test_f64 f64/test_f64.c)
  # the timing against the C library, built but not one of the tests
  add_executable(sb_bench_f64 f64/bench_f64.c)
  target_link_libraries(sb_bench_f64 PRIVATE samebits)
  set_target_properties(sb_bench_f64 PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON)
endif()

# C++: every source compiled as C++ into its own library, and a C++ program against it.
include(CheckLanguage)
check_language(CXX)
if(CMAKE_CXX_COMPILER)
  enable_language(CXX)
  set(cxx_sources "")
  foreach(src ${SB_SOURCES})
    get_filename_component(stem ${src} NAME_WE)
    set(wrapper "${CMAKE_CURRENT_BINARY_DIR}/cxx/${stem}.cpp")
    file(WRITE "${wrapper}.tmp" "#include \"${PROJECT_SOURCE_DIR}/${src}\"\n")
    configure_file("${wrapper}.tmp" "${wrapper}" COPYONLY)
    list(APPEND cxx_sources "${wrapper}")
  endforeach()
  add_library(samebits_cxx STATIC ${cxx_sources})
  target_include_directories(samebits_cxx PUBLIC ${PROJECT_SOURCE_DIR}/include PRIVATE ${PROJECT_SOURCE_DIR}/src)
  target_compile_options(samebits_cxx PUBLIC ${SB_FP_FLAGS})
  if(SB_FX)
    target_compile_definitions(samebits_cxx PUBLIC SB_FX=1)
  endif()
  if(SB_F64)
    target_compile_definitions(samebits_cxx PUBLIC SB_F64=1)
  endif()
  set_target_properties(samebits_cxx PROPERTIES CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
  if(NOT MSVC)
    target_compile_options(samebits_cxx PRIVATE -Wall -Wextra -Wpedantic)
  endif()
  if(SB_LIBM)
    target_link_libraries(samebits_cxx PUBLIC ${SB_LIBM})
  endif()
  add_executable(sb_test_cxx test_cxx.cpp)
  target_link_libraries(sb_test_cxx PRIVATE samebits_cxx)
  set_target_properties(sb_test_cxx PROPERTIES CXX_STANDARD 11)
  add_test(NAME sb_test_cxx COMMAND sb_test_cxx)
else()
  message(STATUS "samebits: no C++ compiler; sb_test_cxx not built")
endif()
