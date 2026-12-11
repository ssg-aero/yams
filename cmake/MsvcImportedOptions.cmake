# The conda-forge win-64 packages are built with MSVC, and some export MSVC
# options on their imported targets with no compiler condition (tested when the
# package is built, not when it is used): -utf-8 on VTK::fmt, /permissive- on
# FastFloat::fast_float. A compiler with a GNU command line on Windows
# (conda-forge clang++) then gets them on every file linking them: it reads
# -utf-8 as `-u tf-8` and /permissive- as a missing input file.
#
# For such a compiler, drop the options written the MSVC way (/option, and
# -utf-8) from the interface of the imported targets of the current directory,
# and say which. MSVC (cl) and clang-cl keep them; other platforms are untouched.
#
# Include it after each directory's find_package calls: a target imported after
# it is not filtered. A project doing find_package(yams) is not covered: the
# change is made on yams' own view of the imported targets, which is not
# exported. Tested by tests/cmake/msvc_options.cmake (cmake -P, through ctest).

# Whether an option is MSVC's: a whole option (/permissive-, -utf-8), or a
# generator expression whose payload is one ($<$<CXX_COMPILER_ID:MSVC>:/W4>).
# The payload follows the first `:` at the expression's own level, not one
# inside its condition nor a drive letter after it:
# $<$<COMPILE_LANGUAGE:CXX>:-fmacro-prefix-map=D:/bld=.> is not MSVC's.
function(yams_is_msvc_option option out)
    set(result FALSE)
    if(option MATCHES "^(/[A-Za-z][^ ]*|-utf-8)$")
        set(result TRUE)
    elseif(option MATCHES "^\\$<.*>$")
        string(LENGTH "${option}" n)
        set(depth 0)
        set(i 0)
        set(colon -1)
        while(i LESS n)
            string(SUBSTRING "${option}" ${i} 2 two)
            string(SUBSTRING "${option}" ${i} 1 c)
            if(two STREQUAL "$<")
                math(EXPR depth "${depth} + 1")
                math(EXPR i "${i} + 2")
                continue()
            endif()
            if(c STREQUAL ">")
                math(EXPR depth "${depth} - 1")
                math(EXPR last "${n} - 1")
                if(depth EQUAL 0 AND NOT i EQUAL last)
                    # several expressions side by side: not one payload
                    set(colon -1)
                    break()
                endif()
            elseif(c STREQUAL ":" AND depth EQUAL 1 AND colon LESS 0)
                set(colon ${i})
            endif()
            math(EXPR i "${i} + 1")
        endwhile()
        if(colon GREATER_EQUAL 0)
            math(EXPR start "${colon} + 1")
            math(EXPR length "${n} - ${colon} - 2")
            string(SUBSTRING "${option}" ${start} ${length} payload)
            yams_is_msvc_option("${payload}" result)
        endif()
    endif()
    set(${out} ${result} PARENT_SCOPE)
endfunction()

# Splits a list of compile options into the ones to keep, the MSVC ones to drop
# and the unbalanced ones (kept). An option is MSVC's when it is the whole
# option, or the whole payload of a generator expression:
#   -utf-8, /permissive-, $<$<CXX_COMPILER_ID:MSVC>:/W4>
# but not a path inside an option (-fmacro-prefix-map=D:/bld=.,
# -I$<INSTALL_PREFIX>/include, -DFOO=a:/b) nor one branch of $<IF:...>.
# A generator expression containing `;` spans several list items: they are
# joined back first. Items whose `$<` and `>` do not balance by the end of the
# list are kept as they are and reported in unbalanced_var.
function(yams_split_msvc_options options kept_var dropped_var unbalanced_var)
    set(kept)
    set(dropped)
    set(unbalanced)
    set(pending)
    set(depth 0)
    foreach(item IN LISTS options)
        if(DEFINED pending_set)
            string(APPEND pending ";${item}")
        else()
            set(pending "${item}")
            set(pending_set TRUE)
        endif()
        # balance of `$<` against `>` in this item
        string(REGEX MATCHALL "\\$<" opens "${item}")
        string(REGEX MATCHALL ">" closes "${item}")
        list(LENGTH opens n_open)
        list(LENGTH closes n_close)
        math(EXPR depth "${depth} + ${n_open} - ${n_close}")
        if(depth GREATER 0)
            continue()
        endif()
        if(depth LESS 0)
            # more `>` than `$<`: not ours to judge
            list(APPEND unbalanced "${pending}")
            list(APPEND kept "${pending}")
        else()
            yams_is_msvc_option("${pending}" is_msvc)
            if(is_msvc)
                list(APPEND dropped "${pending}")
            else()
                list(APPEND kept "${pending}")
            endif()
        endif()
        unset(pending)
        unset(pending_set)
        set(depth 0)
    endforeach()
    if(DEFINED pending_set)
        list(APPEND unbalanced "${pending}")
        list(APPEND kept "${pending}")
    endif()
    set(${kept_var} "${kept}" PARENT_SCOPE)
    set(${dropped_var} "${dropped}" PARENT_SCOPE)
    set(${unbalanced_var} "${unbalanced}" PARENT_SCOPE)
endfunction()

# Drops the MSVC options from the imported targets of the current directory.
function(yams_drop_msvc_options)
    get_directory_property(imported IMPORTED_TARGETS)
    foreach(target IN LISTS imported)
        get_target_property(options ${target} INTERFACE_COMPILE_OPTIONS)
        if(NOT options)
            continue()
        endif()
        yams_split_msvc_options("${options}" kept dropped unbalanced)
        if(unbalanced)
            message(STATUS "yams: unbalanced generator expression in the options of ${target}, kept: ${unbalanced}")
        endif()
        if(dropped)
            message(STATUS "yams: MSVC options dropped from ${target} for a GNU command line: ${dropped}")
            set_target_properties(${target} PROPERTIES INTERFACE_COMPILE_OPTIONS "${kept}")
        endif()
    endforeach()
endfunction()

if(WIN32 AND CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "GNU")
    yams_drop_msvc_options()
endif()
