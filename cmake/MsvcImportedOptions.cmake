# The conda-forge win-64 packages are built with MSVC, and some export MSVC
# options on their imported targets with no compiler condition (tested when the
# package is built, not when it is used): -utf-8 on VTK::fmt, and /permissive-
# on another. A compiler with a GNU command line on Windows (conda-forge
# clang++) then gets them on every file linking them: it reads -utf-8 as
# `-u tf-8` and /permissive- as a missing input file.
#
# For such a compiler, drop the options written the MSVC way (/option, and
# -utf-8) from the interface of the imported targets of this directory, and say
# which. MSVC (cl) and clang-cl keep them. Included after the find_package calls.
if(WIN32 AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "GNU")
    get_directory_property(_yams_imported IMPORTED_TARGETS)
    foreach(_yams_target IN LISTS _yams_imported)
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
