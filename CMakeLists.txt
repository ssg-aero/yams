cmake_minimum_required(VERSION 3.17.0)

set(CMAKE_INCLUDE_CURRENT_DIR ON)

project(yams VERSION 0.2.1 LANGUAGES CXX)

#
# c++ conf
#
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS ON)
set(CMAKE_INCLUDE_CURRENT_DIR ON)
# #

include(GNUInstallDirs)

message("-- CMake install prefix: " ${CMAKE_INSTALL_PREFIX})
message("  -> binaries: " ${CMAKE_INSTALL_BINDIR})
message("  -> libs: " ${CMAKE_INSTALL_LIBDIR})
message("  -> includes: " ${CMAKE_INSTALL_INCLUDEDIR})
#
# set output dirs (vs is a pain)
#
function(SET_OUT_DIR REQUIRED_ARG)
    list(GET ARGV 0 TARGET_NAME)
    list(GET ARGV 1 OUT_DIR)
    message(${TARGET_NAME})
    message(${OUT_DIR})
    foreach( OUTPUTCONFIG ${CMAKE_CONFIGURATION_TYPES} )
        string( TOUPPER ${OUTPUTCONFIG} OUTPUTCONFIG )
        set_property(TARGET ${TARGET_NAME} PROPERTY RUNTIME_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${OUT_DIR} )
        set_property(TARGET ${TARGET_NAME} PROPERTY LIBRARY_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${OUT_DIR} )
        set_property(TARGET ${TARGET_NAME} PROPERTY ARCHIVE_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${OUT_DIR} )
    endforeach( OUTPUTCONFIG CMAKE_CONFIGURATION_TYPES )
endfunction()

# Paths
file(TO_CMAKE_PATH ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR} lib_dir)
file(TO_CMAKE_PATH ${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR} bin_dir)
include_directories(${CMAKE_CURRENT_SOURCE_DIR})
include_directories(${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_INCLUDEDIR})
link_directories(${lib_dir})
link_directories(${bin_dir})


# Eigen
find_package (Eigen3 REQUIRED NO_MODULE)
# include_directories(${EIGEN3_INCLUDE_DIR})
# Silence C++23 deprecation warnings from Eigen (float_denorm_style)
# add_definitions(-D_SILENCE_CXX23_DENORM_DEPRECATION_WARNING)
# libIGES
# include_directories(${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_INCLUDEDIR}/iges/)
find_package(libIGES REQUIRED)
# gbs, by its CMake package: GBS::gbs (its headers, with Eigen, Boost and TBB),
# the only dependency of yams::api, and GBS::render (gbs-render, with VTK), for
# the executable, the Python module and the tests. Its include directories come
# with these targets.
find_package(GBS 0.7 CONFIG REQUIRED)
#
# xtensors
#
# set(XTENSOR_USE_XSIMD BOOL:ON)
# find_package(xtl REQUIRED)
# find_package(xtensor REQUIRED)
# find_package(xsimd REQUIRED)
# add_definitions(-DXTENSOR_USE_XSIMD)
# SolverKernels::Simd (simdkernels.h): with YAMS_SIMD its kernels are computed
# several points at a time with xsimd; without, they are scalar loops and no
# dependency is added. YAMS_SIMD_AVX2 builds everything here for AVX2 and FMA
# (4 doubles at a time instead of 2): for this machine's use, not for a
# package (an older CPU ends on an illegal instruction). The compiler is then
# told not to contract a product and a sum into one operation, so that the
# code outside the kernels rounds as it does without the option.
option(YAMS_SIMD "Build SolverKernels::Simd with xsimd" OFF)
option(YAMS_SIMD_AVX2 "With YAMS_SIMD: build for AVX2 and FMA (the CPU must support them): not for packages" OFF)
if(YAMS_SIMD)
    find_package(xsimd REQUIRED)
    add_compile_definitions(YAMS_SIMD)
    link_libraries(xsimd)
    if(YAMS_SIMD_AVX2)
        if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang" AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
            add_compile_options(/arch:AVX2 /clang:-ffp-contract=off) # clang-cl
        elseif(MSVC)
            add_compile_options(/arch:AVX2) # (/fp:precise, its default, does not contract)
        else()
            add_compile_options(-mavx2 -mfma -ffp-contract=off)
        endif()
    endif()
elseif(YAMS_SIMD_AVX2)
    message(FATAL_ERROR "YAMS_SIMD_AVX2 needs YAMS_SIMD")
endif()
# Python Dev
find_package (
    Python3 COMPONENTS 
        Interpreter 
        Development
)
message("Python3_SITELIB:" ${Python3_SITELIB})
#
# VTK
#
# Listing components explicitly so CMake doesn't try to validate every
# imported target. conda-forge vtk-base 9.6 ships a VTK-targets.cmake that
# references VTK::IOFFMPEG (separate optional package), and a bare
# find_package(VTK REQUIRED) fails configure when that lib is absent.
find_package(
    VTK REQUIRED
    COMPONENTS
        CommonCore
        CommonColor
        CommonDataModel
        FiltersCore
        FiltersSources
        InteractionStyle
        RenderingCore
        RenderingAnnotation
        RenderingFreeType
        RenderingContext2D
        RenderingContextOpenGL2
        RenderingOpenGL2
        ViewsContext2D
        ChartsCore
        IOXML
        Python
        WrappingPythonCore
)
if(LINUX)
    # add_definitions(-D__TBB_show_deprecation_message_task_H))
    find_package(TBB REQUIRED)
endif()
# the MSVC options of MSVC-built packages, for the GNU command line of clang++
# on Windows
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/MsvcImportedOptions.cmake)

if(${BUILD_TESTS})
    enable_testing()
    add_subdirectory(tests)
endif()

if(${BUILD_PYTHON_BINDING})
    add_subdirectory(python)
endif()

add_executable(
    yams
    yams.cpp
)
target_link_libraries(
    yams 
    ${VTK_LIBRARIES}
    # xtensor 
    # xtensor::optimize 
    # xtensor::use_xsimd
    GBS::render
    iges
    TBB::tbb
    Eigen3::Eigen
    libIGES::iges
)

vtk_module_autoinit(
    TARGETS yams
    MODULES ${VTK_LIBRARIES}
)
# the demonstration executable: not in the packages (the recipes turn it off)
option(YAMS_INSTALL_DEMO "Install the yams demonstration executable" ON)
if(YAMS_INSTALL_DEMO)
    install(TARGETS yams)
endif()

#
# yams::api, the header-only solver core (meridionalapi.h, no VTK), for C++
# applications such as Turbo Blade Forge:
#   find_package(yams 0.2 CONFIG REQUIRED)
#   target_link_libraries(app PRIVATE yams::api)
#   #include <meridionalapi.h>
# The headers keep their names (#include <curvaturesolver.h>,
# <gas/gasModel.h>): they are installed in their own include/yams directory,
# which only yams::api exposes.
# It links GBS::gbs only: neither VTK nor gbs-render, so none of the MSVC
# options of the VTK targets (cmake/MsvcImportedOptions.cmake) reaches its
# users.
#
include(CMakePackageConfigHelpers)

add_library(yams_api INTERFACE)
add_library(yams::api ALIAS yams_api)
set_target_properties(yams_api PROPERTIES EXPORT_NAME api)
target_include_directories(yams_api INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/yams>
)
target_compile_features(yams_api INTERFACE cxx_std_23)
# (CMAKE_DL_LIBS: blademodels.h loads the blade models plugin)
target_link_libraries(yams_api INTERFACE GBS::gbs ${CMAKE_DL_LIBS})
# (YAMS_SIMD is this build's: an application of the installed yams::api that
# wants xsimd's kernels defines YAMS_SIMD and links xsimd itself)
if(YAMS_SIMD)
    target_compile_definitions(yams_api INTERFACE $<BUILD_INTERFACE:YAMS_SIMD>)
    target_link_libraries(yams_api INTERFACE $<BUILD_INTERFACE:xsimd>)
endif()

# meridionalapi.h and streamtube.h (the stream tubes of a meridional result
# and the blade-to-blade case along one, namespace yams::api too), the headers
# they include, and no other: the VTK ones (gridreader.h, plots.h, ...) and
# the experimental ones are not part of yams::api. A header added to their
# includes must be added here: the consumer test of the conda-forge recipe
# compiles both from the installed headers only.
set(YAMS_API_HEADERS
    blademodels.h
    curvaturemethod.h
    curvaturesolver.h
    datastorage.h
    diffop.h
    eqcurvaturesolver.h
    gridmetrics.h
    meridionalapi.h
    meridionalsolvercase.h
    meshtools.h
    parallel.h
    simdkernels.h
    solvercasetools.h
    streamtube.h
)
# the ones in a subdirectory, which they keep (#include <gas/gasModel.h>)
set(YAMS_API_SUBDIR_HEADERS
    baldeToBlade/bladeToBladeCurvatureSolver.h
    gas/gasModel.h
    matrix/tridiagonal.h
)

option(YAMS_INSTALL_DEV "Install yams::api: its headers and the CMake package" ON)
if(YAMS_INSTALL_DEV)
    install(FILES ${YAMS_API_HEADERS} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/yams)
    foreach(header IN LISTS YAMS_API_SUBDIR_HEADERS)
        get_filename_component(header_dir ${header} DIRECTORY)
        install(FILES ${header} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/yams/${header_dir})
    endforeach()
    install(TARGETS yams_api EXPORT yamsTargets)
    set(YAMS_CMAKE_DIR ${CMAKE_INSTALL_LIBDIR}/cmake/yams)
    install(EXPORT yamsTargets NAMESPACE yams:: DESTINATION ${YAMS_CMAKE_DIR})
    configure_package_config_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/cmake/yamsConfig.cmake.in
        ${CMAKE_CURRENT_BINARY_DIR}/yamsConfig.cmake
        INSTALL_DESTINATION ${YAMS_CMAKE_DIR}
    )
    # 0.x: a minor version may change the API
    write_basic_package_version_file(
        ${CMAKE_CURRENT_BINARY_DIR}/yamsConfigVersion.cmake
        COMPATIBILITY SameMinorVersion
        ARCH_INDEPENDENT
    )
    install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/yamsConfig.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/yamsConfigVersion.cmake
        DESTINATION ${YAMS_CMAKE_DIR}
    )
endif()

# the benchmarks of the solver (bench/), after yams::api, which they link
option(BUILD_BENCH "Build the benchmarks of the solver (bench/)" OFF)
if(BUILD_BENCH)
    add_subdirectory(bench)
endif()
