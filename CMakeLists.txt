cmake_minimum_required(VERSION 3.21)

project(FemEM LANGUAGES C CXX Fortran)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${CMAKE_SOURCE_DIR}/install" CACHE PATH "" FORCE)
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# One prefix (or a short list) locates every dependency. On MSYS2 the
# UCRT64/MINGW64 prefix holds the pacman libraries and is added when the
# caller did not already pass it.
if(MINGW AND DEFINED ENV{MINGW_PREFIX})
    list(FIND CMAKE_PREFIX_PATH "$ENV{MINGW_PREFIX}" _femem_mingw_index)
    if(_femem_mingw_index LESS 0)
        list(APPEND CMAKE_PREFIX_PATH "$ENV{MINGW_PREFIX}")
    endif()
endif()

# FindMPI looks at MPI_HOME before CMAKE_PREFIX_PATH. Point it at the first
# prefix that actually contains mpicc so a user does not export MPI_HOME.
if(NOT DEFINED ENV{MPI_HOME})
    foreach(_femem_prefix IN LISTS CMAKE_PREFIX_PATH)
        if(EXISTS "${_femem_prefix}/bin/mpicc")
            set(ENV{MPI_HOME} "${_femem_prefix}")
            break()
        endif()
    endforeach()
endif()

# pkg-config modules (PETSc, SLEPc) are resolved from the same prefixes.
set(_femem_pkg_dirs "")
foreach(_femem_prefix IN LISTS CMAKE_PREFIX_PATH)
    foreach(_femem_pkg IN ITEMS lib/pkgconfig lib64/pkgconfig share/pkgconfig)
        if(EXISTS "${_femem_prefix}/${_femem_pkg}")
            list(APPEND _femem_pkg_dirs "${_femem_prefix}/${_femem_pkg}")
        endif()
    endforeach()
endforeach()
if(_femem_pkg_dirs)
    list(JOIN _femem_pkg_dirs ":" _femem_pkg_joined)
    set(ENV{PKG_CONFIG_PATH} "${_femem_pkg_joined}:$ENV{PKG_CONFIG_PATH}")
endif()

# Every dependency shared library lives in one lib directory, and each of
# those libraries records that directory in its own RUNPATH. The executables
# record it too, which removes the old copy-and-patch_rpath install step.
set(_femem_rpath "")
foreach(_femem_prefix IN LISTS CMAKE_PREFIX_PATH)
    foreach(_femem_lib IN ITEMS lib lib64)
        if(EXISTS "${_femem_prefix}/${_femem_lib}")
            list(APPEND _femem_rpath "${_femem_prefix}/${_femem_lib}")
        endif()
    endforeach()
endforeach()
if(UNIX AND NOT APPLE AND NOT MINGW AND _femem_rpath)
    # CMake's own RPATH pass records an empty directory for every plain -l
    # flag (libm, libgfortran, ...), and ld treats that as the working
    # directory. Skip it and set the one real directory ourselves.
    set(CMAKE_SKIP_RPATH TRUE)
    foreach(_femem_dir IN LISTS _femem_rpath)
        add_link_options("LINKER:-rpath,${_femem_dir}")
    endforeach()
endif()

set(CMAKE_EXPORT_COMPILE_COMMANDS TRUE)

find_package(MPI REQUIRED COMPONENTS C CXX Fortran)
find_package(PkgConfig REQUIRED)

# Static PETSc (the MSYS2 recipe) needs the private link line.
if(MINGW)
    pkg_check_modules(PETSc REQUIRED petsc)
    pkg_check_modules(SLEPc REQUIRED slepc)
else()
    pkg_check_modules(PETSc REQUIRED IMPORTED_TARGET petsc)
    pkg_check_modules(SLEPc REQUIRED IMPORTED_TARGET slepc)
endif()

find_package(MUMPS REQUIRED)
find_package(yaml-cpp CONFIG REQUIRED)
find_package(GTest CONFIG REQUIRED)
find_package(MFEM CONFIG REQUIRED)

if(TARGET mfem)
    set(FEMEM_MFEM mfem)
elseif(TARGET MFEM::mfem)
    set(FEMEM_MFEM MFEM::mfem)
else()
    message(FATAL_ERROR "MFEMConfig did not export an mfem target")
endif()

if(TARGET yaml-cpp::yaml-cpp)
    set(FEMEM_YAML yaml-cpp::yaml-cpp)
elseif(TARGET yaml-cpp)
    set(FEMEM_YAML yaml-cpp)
else()
    message(FATAL_ERROR "yaml-cpp did not export a target")
endif()

# Libraries METIS does not record as NEEDED. Linking them here puts them on
# the executable so GKlib symbols inside libmetis.so resolve, including when
# the dynamic loader only honours the executable RPATH.
foreach(_femem_extra IN ITEMS GKlib metis parmetis HYPRE)
    find_library(FEMEM_${_femem_extra}_LIBRARY NAMES ${_femem_extra})
endforeach()

set(FEMEM_SOURCES
    src/femem/model/impl/AttributeModel.cpp
    src/femem/discretization/impl/NedelecH1.cpp
    src/femem/formulation/impl/PortCutoffFormulation.cpp
    src/femem/formulation/impl/PortMixedFormulation.cpp
    src/femem/solver/impl/SlepcShiftInvert.cpp
    src/femem/solver/impl/MumpsComplex.cpp
    src/femem/solver/impl/PortSolver.cpp
    src/femem/solver/impl/FullwaveSolver.cpp
    src/femem/project/Project.cpp
    src/femem/project/TerminalPaths.cpp
    src/femem/post/impl/FieldRecovery.cpp
    src/femem/post/impl/ModeFilter.cpp
    src/femem/post/impl/ModeTracker.cpp
    src/femem/post/impl/Normalization.cpp
    src/femem/post/impl/Impedance.cpp
    src/femem/post/impl/Exporter.cpp
)

# MinGW g++ -std=c++20 defines __STRICT_ANSI__, which hides M_PI.
if(MINGW)
    add_compile_definitions(_USE_MATH_DEFINES)
endif()

add_library(femem STATIC ${FEMEM_SOURCES})

target_include_directories(femem PUBLIC "${CMAKE_SOURCE_DIR}/src")

# GNU ld scans a static archive once. MFEM's interface already pulls PETSc
# and MS-MPI in, so SLEPc's PETSc references and HYPRE's MPI references are
# left behind that first copy. Rescanning is limited to the MINGW static stack.
if(MINGW)
    target_link_libraries(femem PUBLIC "-Wl,--start-group")
endif()

target_link_libraries(femem PUBLIC ${FEMEM_MFEM} MUMPS::MUMPS MPI::MPI_CXX ${FEMEM_YAML})

if(MINGW)
    target_include_directories(femem PUBLIC ${PETSc_INCLUDE_DIRS} ${SLEPc_INCLUDE_DIRS})
    target_compile_options(femem PUBLIC ${PETSc_CFLAGS_OTHER} ${SLEPc_CFLAGS_OTHER})
    target_link_libraries(femem PUBLIC ${PETSc_STATIC_LINK_LIBRARIES} ${SLEPc_STATIC_LINK_LIBRARIES})
else()
    target_link_libraries(femem PUBLIC PkgConfig::PETSc PkgConfig::SLEPc)
endif()

foreach(_femem_extra IN ITEMS GKlib metis parmetis HYPRE)
    if(FEMEM_${_femem_extra}_LIBRARY)
        target_link_libraries(femem PUBLIC "${FEMEM_${_femem_extra}_LIBRARY}")
    endif()
endforeach()

if(MINGW)
    target_link_libraries(femem PUBLIC "-Wl,--end-group")
    # libpetsc.a is emitted before libslepc.a and outside the group above,
    # because MFEM already pulls it in and CMake keeps that first copy.
    # SLEPc's Lanczos code calls MatCreateNormalHermitian, which nothing
    # else references, so the linker never extracts that PETSc object.
    target_link_options(femem PUBLIC "LINKER:--undefined=MatCreateNormalHermitian")
endif()

enable_testing()

# One BLAS thread. Several OpenBLAS threads inside a single-rank MFEM run
# change nothing about the tolerances and avoid oversubscription under ctest.
set(FEMEM_TEST_ENV "OPENBLAS_NUM_THREADS=1" "OMP_NUM_THREADS=1")

# Pacman's msmpi package does not ship msmpi.dll. The Windows loader finds it
# in the Microsoft MPI runtime directory, which a UCRT64 shell does not put
# on PATH.
set(FEMEM_MSMPI_BIN "")
if(MINGW)
    foreach(_femem_msmpi_candidate
        "C:/MicrosoftMPI/Bin"
        "C:/Program Files/Microsoft MPI/Bin"
        "C:/Program Files (x86)/Microsoft MPI/Bin"
        "C:/Windows/System32")
        if(EXISTS "${_femem_msmpi_candidate}/msmpi.dll")
            set(FEMEM_MSMPI_BIN "${_femem_msmpi_candidate}")
            break()
        endif()
    endforeach()
    if(NOT FEMEM_MSMPI_BIN)
        message(WARNING
            "msmpi.dll was not found. Install the Microsoft MPI runtime "
            "(msmpisetup.exe) and reconfigure before running ctest.")
    endif()
endif()

function(femem_test_env _name)
    set_tests_properties(${_name} PROPERTIES ENVIRONMENT "${FEMEM_TEST_ENV}")
    if(FEMEM_MSMPI_BIN)
        set_property(TEST ${_name} APPEND PROPERTY
            ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:${FEMEM_MSMPI_BIN}")
    endif()
endfunction()

add_executable(run_project src/test/project/run_project.cpp)
target_link_libraries(run_project PRIVATE femem)
target_include_directories(run_project PRIVATE src)

add_executable(export_projects src/tools/export_projects.cpp)
target_link_libraries(export_projects PRIVATE femem)
target_include_directories(export_projects PRIVATE src)

install(TARGETS femem run_project export_projects
    ARCHIVE DESTINATION lib
    LIBRARY DESTINATION lib
    RUNTIME DESTINATION bin
)

set(FEMEM_PROJECTS
    wr90_te10
    wr90_sweep
    wr90_modes
    part_filled_slab
    part_filled_clone
    part_filled_extract
    microstrip
    cpw
    coax_tem
    tm11
)
foreach(_project IN LISTS FEMEM_PROJECTS)
    add_test(
        NAME project_${_project}
        COMMAND run_project "${CMAKE_SOURCE_DIR}/projects/${_project}/project.yaml"
    )
    set_tests_properties(project_${_project} PROPERTIES TIMEOUT 1800)
    femem_test_env(project_${_project})
endforeach()

# Each small test is its own executable. Result files are written next to
# the test source (TEST_SOURCE_DIR). MPI is initialised inside main(); the
# tests are not launched with mpirun. The sources define main(), so they
# link GTest::gtest rather than GTest::gtest_main.
set(TEST_CPP_SOURCES
    src/test/femem/gamma_sheet/gamma_sheet.cpp
    src/test/slau/solve_3x3_system/solve_3x3_system.cpp
    src/test/slau/eigen_test/eigen_test.cpp
    src/test/slau/hypre_test/hypre_test.cpp
)

foreach(_test_source IN LISTS TEST_CPP_SOURCES)
    get_filename_component(_test_dir "${_test_source}" DIRECTORY)
    get_filename_component(_test_dir "${_test_dir}" ABSOLUTE)
    get_filename_component(_test_name "${_test_dir}" NAME)

    add_executable(${_test_name} "${_test_source}")
    target_include_directories(${_test_name} PRIVATE src/test)
    target_compile_definitions(${_test_name}
        PRIVATE
            "TEST_SOURCE_DIR=\"${_test_dir}\""
            "TEST_SCRIPTS_DIR=\"${CMAKE_SOURCE_DIR}/scripts\""
            "TEST_PROJECT_DIR=\"${CMAKE_SOURCE_DIR}\""
    )
    target_link_libraries(${_test_name} PRIVATE femem GTest::gtest)
    add_test(NAME ${_test_name} COMMAND ${_test_name} WORKING_DIRECTORY "${_test_dir}")
    set_tests_properties(${_test_name} PROPERTIES TIMEOUT 600)
    femem_test_env(${_test_name})
    install(TARGETS ${_test_name} RUNTIME DESTINATION bin)
endforeach()
