# Aero-S build file

# -----------------------------------------------------------------------------
# Fortran flags
# -----------------------------------------------------------------------------
enable_language(Fortran)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  # AN: Aero-S require version 10+ as we need to pass the allow-argument-mismatch
  # flag.
  if(CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "10.0")
      message(FATAL_ERROR
          "gfortran >= 10.0 is required for -fallow-argument-mismatch. "
          "Found: gfortran ${CMAKE_Fortran_COMPILER_VERSION}. "
          "Please load a newer compiler (e.g. 'module load GCCCore-XX.X.X').")
  endif()
  set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fallow-argument-mismatch")
else()
    message(WARNING
        "Non-GNU Fortran compiler detected (${CMAKE_Fortran_COMPILER_ID}). "
        "-fallow-argument-mismatch will not be added.")
endif()

# -----------------------------------------------------------------------------
# C++ flags
# -----------------------------------------------------------------------------
# AN: GCC 15+ rejects the undeclared get_ext_fConst() in the never-instantiated
# NewmarkWorkVec::operator=. Drop this once the accessor is added upstream.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU"
   AND CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL "15.0")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-template-body")
endif()

# -----------------------------------------------------------------------------
# Aero-S variables which can be used to specify your custom libraries.
# -----------------------------------------------------------------------------
# Zoltan library
# set(ZOLTAN_INCLUDE_PATH "/path/to/ZOLTAN/include/")
# set(ZOLTAN_SRC_PATH "/path/to/ZOLTAN/src")
# set(ZOLTAN_LIBRARY "/path/to/libzoltan.a") 
#
# Spooles library
# set(SPOOLES_INCLUDE_PATH "/path/to/SPOOLES/include/")
# set(SPOOLES_spooles_LIBRARY "/path/to/spooles.a")
# set(SPOOLES_spoolesMT_LIBRARY "/path/to/spoolesMT.a")
#
# BLACS and SCALAPACK library
# set(BLACS_blacs_LIBRARY "/path/to/libblacs.a")
# set(BLACS_Cinit_LIBRARY "/path/to/libcinit.a")
# set(SCALAPACK_LIBRARY "/path/to/libscalapack.a")

set(USE_CHOLMOD OFF)
set(USE_PARDISO OFF)
set(TRY_ACME OFF)

# -----------------------------------------------------------------------------
# Call Aero-S CMakeLists
# -----------------------------------------------------------------------------
add_subdirectory(
  "${PROJECT_SOURCE_DIR}/src/solvers/aeros" 
  "${CMAKE_BINARY_DIR}/aeros-build"
)

# AN: Aero-S regression tests require Python 2.
get_property(AEROS_TESTS DIRECTORY "${PROJECT_SOURCE_DIR}/src/solvers/aeros"
  PROPERTY TESTS)
set_tests_properties(${AEROS_TESTS}
  DIRECTORY "${PROJECT_SOURCE_DIR}/src/solvers/aeros"
  PROPERTIES DISABLED TRUE)

# -----------------------------------------------------------------------------
# Change output directory and install target 
# -----------------------------------------------------------------------------
set_target_properties(femexecutable
  PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}
)

#add_executable(aeros ALIAS femexecutable)

if(CMAKE_BUILD_TYPE STREQUAL "Debug")
  set(AEROS_OUTPUT_NAME "aeros.debug")
else()
  set(AEROS_OUTPUT_NAME "aeros")
endif()

install(PROGRAMS
  ${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/${AEROS_OUTPUT_NAME}
  DESTINATION ${CMAKE_INSTALL_BINDIR}
  COMPONENT aeros
  RENAME aeros
)
