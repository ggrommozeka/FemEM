# Find MUMPS (dmumps, zmumps, and the common/PORD libraries).
#
# Searches CMAKE_PREFIX_PATH. Creates the interface target MUMPS::MUMPS,
# which carries the MUMPS libraries plus ScaLAPACK, OpenBLAS, and
# MPI::MPI_Fortran when those are found. FindMPI must run before this module.

find_path(MUMPS_INCLUDE_DIR NAMES dmumps_c.h PATH_SUFFIXES include)

set(_mumps_required_libs dmumps zmumps mumps_common)
set(_mumps_optional_libs smumps cmumps pord)

foreach(_name IN LISTS _mumps_required_libs _mumps_optional_libs)
    string(TOUPPER "${_name}" _upper)
    find_library(MUMPS_${_upper}_LIBRARY NAMES ${_name})
endforeach()

find_library(MUMPS_SCALAPACK_LIBRARY NAMES scalapack)
find_library(MUMPS_BLAS_LIBRARY NAMES openblas)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(
    MUMPS
    REQUIRED_VARS MUMPS_INCLUDE_DIR MUMPS_DMUMPS_LIBRARY MUMPS_ZMUMPS_LIBRARY MUMPS_MUMPS_COMMON_LIBRARY
)

if(MUMPS_FOUND AND NOT TARGET MUMPS::MUMPS)
    add_library(MUMPS::MUMPS INTERFACE IMPORTED)
    target_include_directories(MUMPS::MUMPS INTERFACE "${MUMPS_INCLUDE_DIR}")

    set(_mumps_libs
        "${MUMPS_DMUMPS_LIBRARY}"
        "${MUMPS_ZMUMPS_LIBRARY}"
        "${MUMPS_SMUMPS_LIBRARY}"
        "${MUMPS_CMUMPS_LIBRARY}"
        "${MUMPS_MUMPS_COMMON_LIBRARY}"
        "${MUMPS_PORD_LIBRARY}"
        "${MUMPS_SCALAPACK_LIBRARY}"
        "${MUMPS_BLAS_LIBRARY}"
    )
    list(FILTER _mumps_libs EXCLUDE REGEX "-NOTFOUND$")

    set(_mumps_static FALSE)
    foreach(_lib IN LISTS _mumps_libs)
        if(_lib MATCHES "\\.a$")
            set(_mumps_static TRUE)
        endif()
    endforeach()

    if(_mumps_static)
        target_link_libraries(MUMPS::MUMPS INTERFACE "-Wl,--start-group" ${_mumps_libs} "-Wl,--end-group")
    else()
        target_link_libraries(MUMPS::MUMPS INTERFACE ${_mumps_libs})
    endif()

    if(TARGET MPI::MPI_Fortran)
        target_link_libraries(MUMPS::MUMPS INTERFACE MPI::MPI_Fortran)
    endif()
    if(CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES)
        target_link_libraries(MUMPS::MUMPS INTERFACE ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
    endif()
    find_package(Threads)
    if(TARGET Threads::Threads)
        target_link_libraries(MUMPS::MUMPS INTERFACE Threads::Threads)
    endif()
endif()
