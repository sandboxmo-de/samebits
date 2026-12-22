cmake_minimum_required(VERSION 3.16)
# the version is SB_VERSION in include/samebits/samebits.h
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/include/samebits/samebits.h" sb_version_line REGEX "^#define SB_VERSION \"")
string(REGEX REPLACE "^#define SB_VERSION \"([0-9.]+)\".*" "\\1" sb_version "${sb_version_line}")
project(samebits VERSION ${sb_version} LANGUAGES C)

# The results are only the same everywhere when no compiler fuses a multiply and an add
# (include/samebits/samebits.h). The flag is PUBLIC, so code that links samebits gets it too:
# anything that inlines or reimplements this arithmetic then rounds the same way.
if(MSVC AND NOT CMAKE_C_COMPILER_ID MATCHES "Clang")
  # MSVC contracts only under /fp:contract or /fp:fast, which /fp:precise leaves off
  set(SB_FP_FLAGS /fp:precise)
elseif(MSVC)
  set(SB_FP_FLAGS /clang:-ffp-contract=off)
else()
  set(SB_FP_FLAGS -ffp-contract=off)
endif()

set(SB_SOURCES
  src/trig.c
  src/exp.c
  src/version.c)

# fx: sine, cosine and 2^x in 16.16 fixed point, integer arithmetic only (include/samebits/fx.h),
# for builds with no floating point. It's about 2.5 KB of tables and code, and from a static
# library it's only linked into programs that call it.
option(SB_FX "Build the fx module (16.16 fixed-point sine, cosine and 2^x)" ON)
if(SB_FX)
  list(APPEND SB_SOURCES src/fx/fx.c)
endif()

# f64: sin, cos, tan, their inverses, exp, exp2, log, log2 and pow in double precision, for any
# double (include/samebits/f64.h).
option(SB_F64 "Build the f64 module (double-precision elementary functions)" ON)
if(SB_F64)
  list(APPEND SB_SOURCES
    src/f64/f64_trig.c
    src/f64/f64_atan.c
    src/f64/f64_exp.c)
endif()

# GCC may merge byte reads into a wider load at an odd address; Broadway traps on a float load
# there and Dolphin doesn't.
if(NINTENDO_WII)
  add_compile_options(-mstrict-align)
endif()

add_library(samebits STATIC ${SB_SOURCES})
target_include_directories(samebits PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(samebits PUBLIC ${SB_FP_FLAGS})
# A faster square root for the Wii with sqrtf's exact results (src/root.h). Off until root_check has passed on a console:
# in Dolphin it has.
option(SB_WII_ROOT "Wii: work out square roots from the processor's estimate" OFF)
if(SB_WII_ROOT)
  target_compile_definitions(samebits PRIVATE SB_WII_ROOT=1)
endif()
if(SB_FX)
  target_compile_definitions(samebits PUBLIC SB_FX=1)
endif()
if(SB_F64)
  target_compile_definitions(samebits PUBLIC SB_F64=1)
endif()
set_target_properties(samebits PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
if(NOT MSVC)
  target_compile_options(samebits PRIVATE -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion)
endif()
# sqrtf is the only libm function samebits calls; some platforms keep it in libm
find_library(SB_LIBM m)
if(SB_LIBM)
  target_link_libraries(samebits PUBLIC ${SB_LIBM})
endif()
add_library(samebits::samebits ALIAS samebits)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(SB_TESTS_DEFAULT ON)
else()
  set(SB_TESTS_DEFAULT OFF)
endif()
option(SB_BUILD_TESTS "Build samebits's tests" ${SB_TESTS_DEFAULT})

if(SB_BUILD_TESTS)
  enable_testing()
  add_subdirectory(test)
endif()
