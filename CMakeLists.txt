cmake_minimum_required(VERSION 3.16)

project(dtrek
    LANGUAGES C CXX
    DESCRIPTION "d*TREK X-ray diffraction data processing suite"
)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(GNUInstallDirs)

option(BUILD_GUI "Build legacy X11/Motif GUI targets (DTDISPLAY, DTPROCESS, DTCOLLECT)" OFF)
option(ENABLE_CBF "Enable full CBFlib support (miniCBF byte-offset is always built-in)" OFF)
option(ENABLE_OPENMP "Enable OpenMP support when available" ON)
option(BUILD_TESTING "Build and register CTest smoke and unit tests" ON)

# Honor active Conda/Mamba environment (e.g. dtrek-dev) automatically if present
if(DEFINED ENV{CONDA_PREFIX} AND NOT "$ENV{CONDA_PREFIX}" STREQUAL "")
    list(APPEND CMAKE_PREFIX_PATH "$ENV{CONDA_PREFIX}")
    message(STATUS "Detected active CONDA_PREFIX: $ENV{CONDA_PREFIX}")
endif()

# Ensure built and installed binaries resolve both internal libraries and linked
# external/Conda shared libraries (HDF5, ZMQ, LZ4, CBFlib) without LD_LIBRARY_PATH.
set(CMAKE_INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
foreach(_prefix IN LISTS CMAKE_PREFIX_PATH)
    if(EXISTS "${_prefix}/lib")
        list(APPEND CMAKE_BUILD_RPATH "${_prefix}/lib")
        link_directories("${_prefix}/lib")
    endif()
endforeach()

find_package(Threads REQUIRED)

set(DTREK_HAS_OPENMP FALSE)
if(ENABLE_OPENMP)
    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        set(DTREK_HAS_OPENMP TRUE)
        message(STATUS "OpenMP enabled: ${OpenMP_CXX_VERSION}")
    else()
        message(STATUS "OpenMP not found; continuing with C++17 std::thread parallelism")
    endif()
endif()

# Optional external LZ4 (falls back to built-in bounds-checked LZ4 decoder when absent)
find_path(LZ4_INCLUDE_DIR NAMES lz4.h)
find_library(LZ4_LIBRARY NAMES lz4)
if(LZ4_INCLUDE_DIR AND LZ4_LIBRARY)
    set(DTREK_HAS_LZ4 TRUE)
    message(STATUS "LZ4 found: ${LZ4_LIBRARY} (headers: ${LZ4_INCLUDE_DIR})")
else()
    set(DTREK_HAS_LZ4 FALSE)
    message(STATUS "LZ4 dev headers/library not found; using built-in LZ4 block codec")
endif()

# Optional HDF5 for native Eiger *_master.h5 datasets (auto-enabled when found)
find_package(HDF5 COMPONENTS C QUIET)
set(_DEFAULT_ENABLE_HDF5 OFF)
if(HDF5_FOUND)
    set(_DEFAULT_ENABLE_HDF5 ON)
endif()
option(ENABLE_HDF5 "Enable native Eiger HDF5 (*_master.h5) support" ${_DEFAULT_ENABLE_HDF5})
if(ENABLE_HDF5)
    if(NOT HDF5_FOUND)
        find_package(HDF5 COMPONENTS C REQUIRED)
    endif()
    message(STATUS "Eiger HDF5 support enabled (HDF5 ${HDF5_VERSION})")
else()
    message(STATUS "Eiger HDF5 support disabled (HDF5 not found or ENABLE_HDF5=OFF)")
endif()

# Optional ZeroMQ for live Eiger Simplon stream consumption (auto-enabled when found)
find_path(ZMQ_INCLUDE_DIR NAMES zmq.h)
find_library(ZMQ_LIBRARY NAMES zmq)
set(_DEFAULT_ENABLE_EIGER_STREAM OFF)
if(ZMQ_INCLUDE_DIR AND ZMQ_LIBRARY)
    set(_DEFAULT_ENABLE_EIGER_STREAM ON)
endif()
option(ENABLE_EIGER_STREAM "Enable live Eiger ZeroMQ stream consumer" ${_DEFAULT_ENABLE_EIGER_STREAM})
if(ENABLE_EIGER_STREAM)
    if(NOT ZMQ_INCLUDE_DIR OR NOT ZMQ_LIBRARY)
        message(FATAL_ERROR
            "ENABLE_EIGER_STREAM=ON but libzmq (zmq.h / libzmq) was not found. "
            "Set ZMQ_INCLUDE_DIR and ZMQ_LIBRARY or configure with -DENABLE_EIGER_STREAM=OFF.")
    endif()
    message(STATUS "Eiger ZeroMQ stream enabled: ${ZMQ_LIBRARY} (headers: ${ZMQ_INCLUDE_DIR})")
else()
    message(STATUS "Eiger ZeroMQ live transport disabled (libzmq not found or ENABLE_EIGER_STREAM=OFF); protocol decoder still built")
endif()

# Optional full CBFlib support (miniCBF byte-offset is always compiled in)
if(ENABLE_CBF)
    find_path(CBF_INCLUDE_DIR NAMES cbf.h PATH_SUFFIXES cbflib)
    find_library(CBF_LIBRARY NAMES cbf)
    if(NOT CBF_INCLUDE_DIR OR NOT CBF_LIBRARY)
        message(FATAL_ERROR
            "ENABLE_CBF=ON but CBFlib was not found. "
            "Set CBF_INCLUDE_DIR and CBF_LIBRARY or configure with -DENABLE_CBF=OFF.")
    endif()
    message(STATUS "CBFlib enabled: ${CBF_LIBRARY} (headers: ${CBF_INCLUDE_DIR})")
endif()

add_subdirectory(DTTREK)

# Install user-facing scripts and runtime documentation/data files
if(EXISTS "${CMAKE_SOURCE_DIR}/scripts/dtplot.py")
    install(PROGRAMS "${CMAKE_SOURCE_DIR}/scripts/dtplot.py"
        DESTINATION "${CMAKE_INSTALL_BINDIR}"
    )
endif()

if(EXISTS "${CMAKE_SOURCE_DIR}/ACKNOWLEDGEMENTS")
    install(FILES "${CMAKE_SOURCE_DIR}/ACKNOWLEDGEMENTS"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/dtrek"
    )
endif()

if(EXISTS "${CMAKE_SOURCE_DIR}/README.md")
    install(FILES "${CMAKE_SOURCE_DIR}/README.md"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/dtrek"
    )
endif()

if(BUILD_GUI)
    message(STATUS "BUILD_GUI=ON: legacy X11/Motif GUI targets are not yet migrated to CMake.")
endif()

if(BUILD_TESTING)
    enable_testing()

    add_executable(test_core_socket tests/test_core_socket.cpp)
    target_link_libraries(test_core_socket PRIVATE dtrek_core Threads::Threads)
    add_test(NAME core_socket_loopback COMMAND test_core_socket)

    add_executable(test_minicbf tests/test_minicbf.cpp)
    target_link_libraries(test_minicbf PRIVATE dtrek_core Threads::Threads)
    add_test(NAME minicbf_codec_and_reader COMMAND test_minicbf)

    add_executable(test_eiger tests/test_eiger.cpp)
    target_link_libraries(test_eiger PRIVATE dtrek_core Threads::Threads)
    add_test(NAME eiger_codec_header_hdf5_stream COMMAND test_eiger)

    add_executable(test_threading_and_stream
        tests/test_threading_and_stream.cpp
        DTTREK/DTMainRanker.cpp
        DTTREK/DTMainFind.cpp
        DTTREK/DTMainIndex.cpp
        DTTREK/DTMainRefine.cpp
        DTTREK/DTMainExtractHeader.cpp
    )
    target_link_libraries(test_threading_and_stream PRIVATE dtrek_algos dtrek_core Threads::Threads)
    add_test(NAME threading_isolation_and_stream_pipeline COMMAND test_threading_and_stream)

    add_executable(test_integrate_parallel tests/test_integrate_parallel.cpp)
    target_link_libraries(test_integrate_parallel PRIVATE dtrek_algos dtrek_core Threads::Threads)
    add_test(
        NAME integrate_parallel_chunks
        COMMAND test_integrate_parallel $<TARGET_FILE:dtintegrate>
    )
    set_tests_properties(integrate_parallel_chunks PROPERTIES TIMEOUT 120)

    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_test(
            NAME dtplot_log_visualizer
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_dtplot.py
        )
    endif()

    set(DTREK_CLI_SMOKE_TARGETS
        dtfind
        dtranker
        dtrank
        dtstream
        dtindex
        dtrefine
        dtpredict
        dtintegrate
        dtprofit
        dtscaleaverage
        dtextractheader
        dtheaderedit
        dtstrategy
        dtmultistrategy
        dtcell
        dtreflnmerge
        dtcorrect
    )

    foreach(target_name IN LISTS DTREK_CLI_SMOKE_TARGETS)
        if(target_name STREQUAL "dtheaderedit")
            # dtheaderedit is interactive (reads stdin); feed EOF so it prints banner & exits cleanly
            add_test(
                NAME cli_help_${target_name}
                COMMAND /bin/sh -c "\"$<TARGET_FILE:${target_name}>\" < /dev/null"
            )
            set_tests_properties(cli_help_${target_name} PROPERTIES
                TIMEOUT 15
                PASS_REGULAR_EXPRESSION "dtheaderedit:.*Enter input image name"
            )
        else()
            add_test(
                NAME cli_help_${target_name}
                COMMAND $<TARGET_FILE:${target_name}> -help
            )
            set_tests_properties(cli_help_${target_name} PROPERTIES
                TIMEOUT 15
                PASS_REGULAR_EXPRESSION "(Usage:|usage:|Copyright|dt[a-z]+|OPTIONS|Options|help)"
            )
        endif()
    endforeach()
endif()
