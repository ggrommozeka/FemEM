cmake_minimum_required(VERSION 3.5...3.28)

project(MFEM_GTest_Example LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD          20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS        OFF)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${CMAKE_SOURCE_DIR}/install" CACHE PATH "" FORCE)
endif()

set(CMAKE_INSTALL_RPATH "$ORIGIN/../lib")
set(CMAKE_BUILD_WITH_INSTALL_RPATH FALSE)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH FALSE)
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
# Пути до зависимостей (переопределяются через -D)
# ────────────────────────────────────────────────
set(MFEM_PREFIX      "/opt/mfem"       CACHE PATH "Path to MFEM")
set(MUMPS_PREFIX     "/opt/mumps"      CACHE PATH "Path to MUMPS")
set(HYPRE_PREFIX     "/opt/hypre"      CACHE PATH "Path to HYPRE")
set(METIS_PREFIX     "/opt/metis"      CACHE PATH "Path to METIS")
set(PARMETIS_PREFIX  "/opt/parmetis"   CACHE PATH "Path to ParMETIS")
set(GKLIB_PREFIX     "/opt/gklib"      CACHE PATH "Path to GKlib")
set(SCALAPACK_PREFIX "/opt/scalapack"  CACHE PATH "Path to ScaLAPACK")
set(PETSC_PREFIX     "/opt/petsc"      CACHE PATH "Path to PETSc")
set(SLEPC_PREFIX     "/opt/slepc"      CACHE PATH "Path to SLEPc")
set(OPENMPI_PREFIX   "/opt/openmpi"    CACHE PATH "Path to OpenMPI")
set(OPENBLAS_PREFIX  "/opt/openblas"   CACHE PATH "Path to OpenBLAS")

set(INSTALL_LIB_DIRS
    ${MFEM_PREFIX}/lib
    ${HYPRE_PREFIX}/lib
    ${MUMPS_PREFIX}/lib
    ${METIS_PREFIX}/lib
    ${PARMETIS_PREFIX}/lib
    ${GKLIB_PREFIX}/lib
    ${PETSC_PREFIX}/lib
    ${SLEPC_PREFIX}/lib
    ${SCALAPACK_PREFIX}/lib
    ${OPENBLAS_PREFIX}/lib
    ${OPENMPI_PREFIX}/lib
)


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
    INTERFACE ${HYPRE_PREFIX}/lib
    INTERFACE ${METIS_PREFIX}/lib
    INTERFACE ${PARMETIS_PREFIX}/lib
    INTERFACE ${GKLIB_PREFIX}/lib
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
        INTERFACE ${METIS_PREFIX}/lib
        INTERFACE ${PARMETIS_PREFIX}/lib
        INTERFACE ${GKLIB_PREFIX}/lib
        INTERFACE ${SCALAPACK_PREFIX}/lib
        INTERFACE ${OPENMPI_PREFIX}/lib
        INTERFACE ${OPENBLAS_PREFIX}/lib
        INTERFACE /usr/lib
        INTERFACE /usr/lib/x86_64-linux-gnu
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
# Debug: вывод всех префиксов
# ────────────────────────────────────────────────
message(STATUS "MFEM_PREFIX      = ${MFEM_PREFIX}")
message(STATUS "MUMPS_PREFIX     = ${MUMPS_PREFIX}")
message(STATUS "HYPRE_PREFIX     = ${HYPRE_PREFIX}")
message(STATUS "METIS_PREFIX     = ${METIS_PREFIX}")
message(STATUS "PARMETIS_PREFIX  = ${PARMETIS_PREFIX}")
message(STATUS "GKLIB_PREFIX     = ${GKLIB_PREFIX}")
message(STATUS "SCALAPACK_PREFIX = ${SCALAPACK_PREFIX}")
message(STATUS "PETSC_PREFIX     = ${PETSC_PREFIX}")
message(STATUS "SLEPC_PREFIX     = ${SLEPC_PREFIX}")
message(STATUS "OPENMPI_PREFIX   = ${OPENMPI_PREFIX}")
message(STATUS "OPENBLAS_PREFIX  = ${OPENBLAS_PREFIX}")

set(CMAKE_BUILD_RPATH
    "${MFEM_PREFIX}/lib"
    "${HYPRE_PREFIX}/lib"
    "${METIS_PREFIX}/lib"
    "${PARMETIS_PREFIX}/lib"
    "${GKLIB_PREFIX}/lib"
    "${PETSC_PREFIX}/lib"
    "${SLEPC_PREFIX}/lib"
    "${MUMPS_PREFIX}/lib"
    "${SCALAPACK_PREFIX}/lib"
    "${OPENBLAS_PREFIX}/lib"
    "${OPENMPI_PREFIX}/lib"
)

# ────────────────────────────────────────────────
# Tests: each test is a separate executable, built from its own .cpp
# file in its own folder. Test folders are grouped by the type of the
# simulated structure: RectangularWaveguide, CoaxialWaveguide,
# TEMWaveguide, Microstrip and Coplanar. CoaxialWaveguide and
# TEMWaveguide are still empty placeholders.
# Result files (CSV, plots, VTK collections) are written by the tests
# into the folder where the test source lives (TEST_SOURCE_DIR).
# Tests are run directly, e.g. ./<test_name>, without mpirun
# (MPI is initialised in singleton mode inside main()).
# ────────────────────────────────────────────────
set(FEMEM_SOURCES
    src/femem/model/impl/AttributeModel.cpp
    src/femem/discretization/impl/NedelecH1.cpp
    src/femem/formulation/impl/PortCutoffFormulation.cpp
    src/femem/formulation/impl/PortMixedFormulation.cpp
    src/femem/solver/impl/SlepcShiftInvert.cpp
    src/femem/solver/impl/MumpsComplex.cpp
    src/femem/solver/impl/PortSolver.cpp
    src/femem/post/impl/FieldRecovery.cpp
    src/femem/post/impl/ModeFilter.cpp
    src/femem/post/impl/ModeTracker.cpp
    src/femem/post/impl/Normalization.cpp
    src/femem/post/impl/Impedance.cpp
    src/femem/post/impl/Exporter.cpp
)

add_library(femem STATIC ${FEMEM_SOURCES})

target_include_directories(femem
    PUBLIC
        ${CMAKE_SOURCE_DIR}/src
)

target_link_libraries(femem
    PUBLIC
        MFEM_LIBRARY
        MUMPS_LIBRARY
        MPI::MPI_CXX
)

set(TEST_CPP_SOURCES
    src/test/RectangularWaveguide/complex_eigenvalues_wr90_lossless/complex_eigenvalues_wr90_lossless.cpp
    src/test/RectangularWaveguide/part_filled_port_extract/part_filled_port_extract.cpp
    src/test/RectangularWaveguide/part_filled_waveguide_sparam/part_filled_waveguide_sparam.cpp
    src/test/RectangularWaveguide/rectangular_waveguide_te10/rectangular_waveguide_te10.cpp
    src/test/RectangularWaveguide/rectangular_waveguide_te10_sweep/rectangular_waveguide_te10_sweep.cpp
    src/test/RectangularWaveguide/tm11_field_ratio/tm11_field_ratio.cpp
    src/test/Microstrip/microstrip_characteristic_impedance/microstrip_characteristic_impedance.cpp
    src/test/Coplanar/cpw_characteristic_impedance/cpw_characteristic_impedance.cpp
    src/test/CoaxialWaveguide/coax_tem_impedance/coax_tem_impedance.cpp
    src/test/femem/gamma_sheet/gamma_sheet.cpp
    src/test/slau/solve_3x3_system/solve_3x3_system.cpp
    src/test/slau/eigen_test/eigen_test.cpp
    src/test/slau/hypre_test/hypre_test.cpp
)

enable_testing()

foreach(_test_source IN LISTS TEST_CPP_SOURCES)
    get_filename_component(_test_dir "${_test_source}" DIRECTORY)
    get_filename_component(_test_dir "${_test_dir}" ABSOLUTE)
    get_filename_component(_test_name "${_test_dir}" NAME)

    add_executable(${_test_name} "${_test_source}")

    target_include_directories(${_test_name}
        PRIVATE
            src/test
    )

    # The test knows its own folder (TEST_SOURCE_DIR) and the project
    # scripts (TEST_SCRIPTS_DIR), so it leaves its results right next
    # to itself.
    target_compile_definitions(${_test_name}
        PRIVATE
            "TEST_SOURCE_DIR=\"${_test_dir}\""
            "TEST_SCRIPTS_DIR=\"${CMAKE_SOURCE_DIR}/scripts\""
            "TEST_PROJECT_DIR=\"${CMAKE_SOURCE_DIR}\""
    )

    target_link_libraries(${_test_name}
        PRIVATE
            femem
            MFEM_LIBRARY
            MUMPS_LIBRARY
            MPI::MPI_CXX
            GTest::gtest_main
    )

    add_test(NAME ${_test_name} COMMAND ${_test_name}
        WORKING_DIRECTORY "${_test_dir}"
    )

    install(TARGETS ${_test_name} DESTINATION bin)
endforeach()

# The air-filled part-filled sweep compares |S| with the CSV written by
# the TE10 sweep. CTest lists part_filled first, so depend on the sweep
# or the comparison reads a missing or stale file and is skipped.
set_tests_properties(part_filled_waveguide_sparam PROPERTIES
    DEPENDS rectangular_waveguide_te10_sweep
)

foreach(_libdir IN LISTS INSTALL_LIB_DIRS)
    if(EXISTS ${_libdir})
        install(CODE "
            file(GLOB _files \"${_libdir}/lib*.so*\")
            foreach(_f IN LISTS _files)
                file(COPY \${_f} DESTINATION \"\${CMAKE_INSTALL_PREFIX}/lib\")
            endforeach()
        ")
    endif()
endforeach()

install(CODE "
    execute_process(
        COMMAND python3 \"${CMAKE_SOURCE_DIR}/cmake/patch_rpath.py\" \"\${CMAKE_INSTALL_PREFIX}/lib\"
    )
")

# Post-build DLLs (Windows) — без изменений
if(MSYS OR MINGW OR WIN32)
    # ... твой старый блок ...
endif()
