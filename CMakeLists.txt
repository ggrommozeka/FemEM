cmake_minimum_required(VERSION 3.5...3.28)

project(MFEM_GTest_Example LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD          20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS        OFF)

if(NOT CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${CMAKE_SOURCE_DIR}/install" CACHE PATH "Installation prefix" FORCE)
endif()

set(CMAKE_INSTALL_RPATH "$ORIGIN/../lib;$ORIGIN")
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
set(CMAKE_EXPORT_COMPILE_COMMANDS TRUE)

# ────────────────────────────────────────────────
# Find GoogleTest
# ────────────────────────────────────────────────
message(STATUS "Looking for GoogleTest ...")

set(GTest_DIR "" CACHE PATH "Path to the GoogleTest install prefix or cmake config directory")

if(GTest_DIR)
    find_package(GTest REQUIRED
        HINTS "${GTest_DIR}"
              "${GTest_DIR}/lib/cmake/GTest"
              "${GTest_DIR}/cmake"
        NO_DEFAULT_PATH
    )
else()
    find_package(GTest REQUIRED)
endif()

message(STATUS "Found GoogleTest in: ${GTest_DIR}")

# ────────────────────────────────────────────────
# Find MPI
# ────────────────────────────────────────────────
message(STATUS "Looking for MPI ...")
find_package(MPI REQUIRED COMPONENTS C CXX)
message(STATUS "Found MPI: ${MPI_CXX_FOUND} (C=${MPI_C_FOUND})")

# ────────────────────────────────────────────────
# MFEM + MUMPS + HYPRE в ТВОЁМ стиле (только /opt/ пути)
# ────────────────────────────────────────────────
set(MFEM_PREFIX     "/opt/mfem")
set(MUMPS_PREFIX    "/opt/mumps")
set(HYPRE_PREFIX    "/opt/hypre")
set(METIS_PREFIX    "/opt/metis")
set(PARMETIS_PREFIX "/opt/parmetis")
set(GKLIB_PREFIX    "/opt/gklib")
set(SCALAPACK_PREFIX    "/opt/scalapack")
set(PETSC_PREFIX    "/opt/petsc")
set(SLEPC_PREFIX    "/opt/slepc")


# ====================== MFEM_LIBRARY ======================
add_library(MFEM_LIBRARY INTERFACE)

target_include_directories(MFEM_LIBRARY
    INTERFACE ${MFEM_PREFIX}/include/
    INTERFACE ${MFEM_PREFIX}/include/mfem/linalg
    INTERFACE ${MFEM_PREFIX}/include/mfem/general
    INTERFACE ${HYPRE_PREFIX}/include
    INTERFACE ${PETSC_PREFIX}/include
    INTERFACE ${SLEPC_PREFIX}/include
)

target_link_directories(MFEM_LIBRARY
    INTERFACE ${MFEM_PREFIX}/lib
    INTERFACE ${MFEM_PREFIX}/lib64
    INTERFACE ${HYPRE_PREFIX}/lib
    INTERFACE ${HYPRE_PREFIX}/lib64
    INTERFACE ${METIS_PREFIX}/lib          # ← добавлено
    INTERFACE ${METIS_PREFIX}/lib64
    INTERFACE ${PARMETIS_PREFIX}/lib       # ← добавлено
    INTERFACE ${PARMETIS_PREFIX}/lib64
    INTERFACE ${GKLIB_PREFIX}/lib          # ← добавлено
    INTERFACE ${GKLIB_PREFIX}/lib64
    INTERFACE ${PETSC_PREFIX}/lib
    INTERFACE ${SLEPC_PREFIX}/lib
)

target_link_libraries(MFEM_LIBRARY INTERFACE
    libmfem.so
    -lHYPRE
    -lparmetis
    -lmetis
    -lGKlib
    -lpetsc
    -lslepc
)

# ====================== MUMPS_LIBRARY ======================
add_library(MUMPS_LIBRARY INTERFACE)

target_include_directories(MUMPS_LIBRARY
    INTERFACE ${MUMPS_PREFIX}/include
    INTERFACE ${MUMPS_PREFIX}/lib
    INTERFACE ${MUMPS_PREFIX}/lib64
)

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_link_directories(MUMPS_LIBRARY
        INTERFACE ${MUMPS_PREFIX}/lib
        INTERFACE ${MUMPS_PREFIX}/lib64
        INTERFACE ${METIS_PREFIX}/lib          # ← добавлено
        INTERFACE ${METIS_PREFIX}/lib64
        INTERFACE ${PARMETIS_PREFIX}/lib       # ← добавлено
        INTERFACE ${PARMETIS_PREFIX}/lib64
        INTERFACE ${GKLIB_PREFIX}/lib
        INTERFACE ${GKLIB_PREFIX}/lib64
        INTERFACE ${SCALAPACK_PREFIX}/lib
        INTERFACE /opt/openmpi/lib             # ← для всех -lmpi_usempif08 и т.д.
        INTERFACE /usr/lib
        INTERFACE /usr/lib64
        INTERFACE /usr/lib/x86_64-linux-gnu    # ← для -lscalapack, -lopenblas и т.п.
    )

    target_link_libraries(MUMPS_LIBRARY INTERFACE
        libdmumps.so libsmumps.so libcmumps.so libzmumps.so
        libmumps_common.so
        libmetis.so -lparmetis -lpord -lscalapack
        -lopenblas -lm -lstdc++ -ldl -lmpi_usempif08
        -lmpi_usempi_ignore_tkr -lmpi_mpifh -lmpi -lgfortran -lm
        -lgfortran -lm -lgcc_s -lquadmath -lpthread -lquadmath
        -lstdc++ -ldl -fopenmp
    )
endif()

# ────────────────────────────────────────────────
# Executable
# ────────────────────────────────────────────────
add_executable(mfem_test
    src/test/test.cpp
)

target_include_directories(mfem_test PRIVATE src/test)

target_link_libraries(mfem_test 
    PRIVATE 
        MFEM_LIBRARY
        MUMPS_LIBRARY
        MPI::MPI_CXX
        GTest::gtest_main
)

enable_testing()
add_test(NAME MFEM_Unit_Tests COMMAND mfem_test)

# Post-build DLLs (Windows) — без изменений
if(MSYS OR MINGW OR WIN32)
    # ... твой старый блок ...
endif()