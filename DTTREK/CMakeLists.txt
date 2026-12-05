# Core d*TREK library (headless C++17)

set(DTREK_CORE_SOURCES
    Cimage.cpp
    CGonioMask.cpp
    CGonioShadow.cpp
    Cimage_header.cpp
    dskio.cpp
    Cstring.cpp
    Cscan.cpp
    CCommandLine.cpp
    Cgoniometer.cpp
    Cnonunf.cpp
    ImagePool.cpp
    BitmapRLE.cpp
    Crotation.cpp
    Cwavelength.cpp
    dtrekvec.cpp
    Creflnlist.cpp
    ResoBins.cpp
    Crefln.cpp
    Cspacegroup.cpp
    Cspatial.cpp
    CIceRingLocator.cpp
    CBeamData.cpp
    CBackground.cpp
    CExperimentalStrategy.cpp
    Cspacegroup_check.cpp
    Ccrystal.cpp
    dtreksys.cpp
    Cstat.cpp
    dtsvd.cpp
    CCellReduce.cpp
    CImageWait.cpp
    Csource.cpp
    Cdetector.cpp
    C3Ddata.cpp
    dtreklogic.cpp
    dtarray.cpp
    DTMain.cpp
    DTCoreSocket.cpp
    DevErrCode.cpp
    CinterpMesh.cpp
    CSphericalHarmonic.cpp
    CScanBitmap.cpp
    Cprofit2D.cpp
    # Built-in detector format decoders (MSCOBJS + miniCBF + Eiger)
    raxis.cpp
    bs.cpp
    marccd.cpp
    dip2030.cpp
    adscccd.cpp
    medoptics.cpp
    brandeisccd.cpp
    marip.cpp
    pck.c
    winbmp.cpp
    hipic.cpp
    minicbf.cpp
    EigerCodec.cpp
    EigerJson.cpp
    EigerMetadata.cpp
    EigerHdf5.cpp
    EigerStream.cpp
)

if(ENABLE_CBF)
    list(APPEND DTREK_CORE_SOURCES cbfdtrek.cpp)
endif()

# Preserve legacy per-source definitions & optimization constraints
set_source_files_properties(C3Ddata.cpp CCellReduce.cpp PROPERTIES
    COMPILE_DEFINITIONS "LESSMEM"
)
# Legacy Makefile warning: dtsvd.o breaks under -O2; force -O1 until verified.
set_source_files_properties(dtsvd.cpp PROPERTIES
    COMPILE_OPTIONS "-O1"
)

add_library(dtrek_core STATIC ${DTREK_CORE_SOURCES})

target_include_directories(dtrek_core PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
)

target_compile_definitions(dtrek_core PUBLIC
    NEW_IOS
    LINUX
    BINARY_NOT_BIN
    NO_MFC
    _GNU_SOURCE
    NO_X_WINDOWS
    _MT
)

if(DTREK_HAS_LZ4)
    target_compile_definitions(dtrek_core PUBLIC DTREK_HAS_LZ4=1)
    target_include_directories(dtrek_core PUBLIC ${LZ4_INCLUDE_DIR})
    target_link_libraries(dtrek_core PUBLIC ${LZ4_LIBRARY})
endif()

if(ENABLE_HDF5)
    target_compile_definitions(dtrek_core PUBLIC DTREK_HAS_HDF5=1)
    target_include_directories(dtrek_core PUBLIC ${HDF5_INCLUDE_DIRS})
    target_link_libraries(dtrek_core PUBLIC ${HDF5_C_LIBRARIES})
endif()

if(ENABLE_EIGER_STREAM)
    target_compile_definitions(dtrek_core PUBLIC DTREK_HAS_ZMQ=1)
    target_include_directories(dtrek_core PUBLIC ${ZMQ_INCLUDE_DIR})
    target_link_libraries(dtrek_core PUBLIC ${ZMQ_LIBRARY})
endif()

if(ENABLE_CBF)
    target_compile_definitions(dtrek_core PUBLIC ENABLE_CBF DTREK_CBF=1)
    target_include_directories(dtrek_core PUBLIC ${CBF_INCLUDE_DIR})
    target_link_libraries(dtrek_core PUBLIC ${CBF_LIBRARY})
endif()

if(DTREK_HAS_OPENMP)
    target_compile_definitions(dtrek_core PUBLIC DTREK_HAS_OPENMP=1)
    target_link_libraries(dtrek_core PUBLIC OpenMP::OpenMP_CXX)
endif()

target_link_libraries(dtrek_core PUBLIC
    Threads::Threads
    m
)

# Shared algorithm modules used across multiple CLI targets
set(DTREK_ALGO_SOURCES
    Cfind.cpp
    Cindex.cpp
    CEyeballIndex.cpp
    Cpredict.cpp
    Crefine.cpp
    Cintegrate.cpp
    Cscaleaverage.cpp
    Cscale.cpp
    Cstrategy.cpp
    StrategyScans.cpp
    Claue.cpp
    Cabsence.cpp
    DTCoreTclParam.cpp
    Cinterp.cpp
    DTMainRank.cpp
    EigerStreamPipeline.cpp
    IntegrateParallel.cpp
)

set_source_files_properties(Cintegrate.cpp PROPERTIES
    COMPILE_DEFINITIONS "LESSMEM"
)
set_source_files_properties(Cscaleaverage.cpp Cscale.cpp PROPERTIES
    COMPILE_DEFINITIONS "DISTOR_ONLY"
)

add_library(dtrek_algos STATIC ${DTREK_ALGO_SOURCES})
target_link_libraries(dtrek_algos PUBLIC dtrek_core)

# Priority CLI executables

add_executable(dtfind
    dtfind.cpp
    DTMainFind.cpp
)
target_link_libraries(dtfind PRIVATE dtrek_algos dtrek_core)

add_executable(dtrank
    dtrank.cpp
)
target_link_libraries(dtrank PRIVATE dtrek_algos dtrek_core)

add_executable(dtranker
    dtranker.cpp
    DTMainRanker.cpp
    DTMainFind.cpp
    DTMainIndex.cpp
    DTMainRefine.cpp
    DTMainExtractHeader.cpp
)
target_link_libraries(dtranker PRIVATE dtrek_algos dtrek_core)

add_executable(dtstream
    dtstream.cpp
)
target_link_libraries(dtstream PRIVATE dtrek_algos dtrek_core)

add_executable(dtindex
    dtindex.cpp
    DTMainIndex.cpp
)
target_link_libraries(dtindex PRIVATE dtrek_algos dtrek_core)

add_executable(dtrefine
    dtrefine.cpp
    DTMainRefine.cpp
)
target_link_libraries(dtrefine PRIVATE dtrek_algos dtrek_core)

add_executable(dtpredict
    dtpredict.cpp
    DTMainPredict.cpp
)
target_link_libraries(dtpredict PRIVATE dtrek_algos dtrek_core)

# dtprofit_main object (dtprofit.cpp compiled with -DNO_DTPROFIT_MAIN for dtintegrate)
add_library(dtprofit_no_main OBJECT dtprofit.cpp)
target_compile_definitions(dtprofit_no_main PRIVATE NO_DTPROFIT_MAIN)
target_link_libraries(dtprofit_no_main PRIVATE dtrek_core)

add_executable(dtintegrate
    dtintegrate.cpp
    DTMainIntegrate.cpp
    DTMainProfit.cpp
    $<TARGET_OBJECTS:dtprofit_no_main>
)
target_compile_definitions(dtintegrate PRIVATE LESSMEM)
target_link_libraries(dtintegrate PRIVATE dtrek_algos dtrek_core)

add_executable(dtprofit
    dtprofit.cpp
    DTMainProfit.cpp
)
target_link_libraries(dtprofit PRIVATE dtrek_algos dtrek_core)

add_executable(dtscaleaverage
    dtscaleaverage.cpp
    DTMainScaleAverage.cpp
)
target_compile_definitions(dtscaleaverage PRIVATE DISTOR_ONLY)
target_link_libraries(dtscaleaverage PRIVATE dtrek_algos dtrek_core)

add_executable(dtextractheader
    dtextractheader.cpp
    DTMainExtractHeader.cpp
)
target_link_libraries(dtextractheader PRIVATE dtrek_algos dtrek_core)

add_executable(dtheaderedit
    dtheaderedit.cpp
    DTMainHeaderEdit.cpp
)
target_link_libraries(dtheaderedit PRIVATE dtrek_algos dtrek_core)

add_executable(dtstrategy
    dtstrategy.cpp
    DTMainStrategy.cpp
)
target_link_libraries(dtstrategy PRIVATE dtrek_algos dtrek_core)

add_executable(dtmultistrategy
    dtmultistrategy.cpp
    DTMainMultiStrategy.cpp
    DTMainStrategy.cpp
)
target_link_libraries(dtmultistrategy PRIVATE dtrek_algos dtrek_core)

set_source_files_properties(dtcell.cpp PROPERTIES
    COMPILE_DEFINITIONS "CCELL_DEFINE_DATA"
)
add_executable(dtcell
    dtcell.cpp
    DTMainCell.cpp
)
target_link_libraries(dtcell PRIVATE dtrek_algos dtrek_core)

add_executable(dtreflnmerge
    dtreflnmerge.cpp
    DTMainReflnMerge.cpp
)
target_link_libraries(dtreflnmerge PRIVATE dtrek_algos dtrek_core)

# dtcorrect preserves the legacy split defines:
# DTMainCalibrate.cpp with -DDISTOR_ONLY, dtcalibrate.cpp & Ccalibrate.cpp with -DCORRECT_ONLY
add_library(dtcorrect_main_obj OBJECT DTMainCalibrate.cpp)
target_compile_definitions(dtcorrect_main_obj PRIVATE DISTOR_ONLY)
target_link_libraries(dtcorrect_main_obj PRIVATE dtrek_core)

add_executable(dtcorrect
    dtcalibrate.cpp
    Ccalibrate.cpp
    $<TARGET_OBJECTS:dtcorrect_main_obj>
)
target_compile_definitions(dtcorrect PRIVATE CORRECT_ONLY)
target_link_libraries(dtcorrect PRIVATE dtrek_algos dtrek_core)

# Install core libraries and all built CLI executables
set(DTREK_INSTALL_EXECUTABLES
    dtfind
    dtrank
    dtranker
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

install(TARGETS
    dtrek_core
    dtrek_algos
    ${DTREK_INSTALL_EXECUTABLES}
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
)
