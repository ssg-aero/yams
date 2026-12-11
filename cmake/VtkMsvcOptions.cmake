# A VTK built with MSVC (conda-forge win-64) exports MSVC options on some of
# its imported targets with no compiler condition (VTK's third parties test the
# compiler when VTK is built, not when it is used): -utf-8 on VTK::fmt, and
# /permissive- since VTK 9.7. A compiler with a GNU command line on Windows
# (conda-forge clang++) then gets them on every file linking VTK: it reads
# -utf-8 as `-u tf-8` and /permissive- as a missing input file.
#
# For such a compiler, drop the options written the MSVC way (/option, and
# -utf-8) from the interface of VTK's imported targets. MSVC (cl) and clang-cl
# keep them. Included right after find_package(VTK).
if(WIN32 AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "GNU")
    get_directory_property(_yams_imported IMPORTED_TARGETS)
    foreach(_yams_target IN LISTS _yams_imported)
        if(NOT _yams_target MATCHES "^VTK::")
            continue()
        endif()
        get_target_property(_yams_options ${_yams_target} INTERFACE_COMPILE_OPTIONS)
        if(NOT _yams_options)
            continue()
        endif()
        set(_yams_kept)
        set(_yams_dropped)
        foreach(_yams_option IN LISTS _yams_options)
            # plain, or inside a generator expression: $<...:/permissive->
            if(_yams_option MATCHES "(^|[:>])(/[A-Za-z]|-utf-8)")
                list(APPEND _yams_dropped "${_yams_option}")
            else()
                list(APPEND _yams_kept "${_yams_option}")
            endif()
        endforeach()
        if(_yams_dropped)
            message(STATUS "yams: MSVC options dropped from ${_yams_target} for a GNU command line: ${_yams_dropped}")
            set_target_properties(${_yams_target} PROPERTIES INTERFACE_COMPILE_OPTIONS "${_yams_kept}")
        endif()
    endforeach()
    unset(_yams_imported)
    unset(_yams_target)
    unset(_yams_options)
    unset(_yams_kept)
    unset(_yams_dropped)
    unset(_yams_option)
endif()
