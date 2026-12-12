# cmake -P tests/cmake/msvc_options.cmake: the MSVC options filter of
# cmake/MsvcImportedOptions.cmake on the cases of its review (run by ctest).
include(${CMAKE_CURRENT_LIST_DIR}/../../cmake/MsvcImportedOptions.cmake)

set(failures 0)
# expect(<option list> <kept> <dropped> <unbalanced>), lists as strings
function(expect options kept dropped unbalanced)
    yams_split_msvc_options("${options}" k d u)
    if(NOT "${k}" STREQUAL "${kept}" OR NOT "${d}" STREQUAL "${dropped}" OR NOT "${u}" STREQUAL "${unbalanced}")
        message(SEND_ERROR "msvc_options: [${options}] gives kept [${k}] dropped [${d}] unbalanced [${u}], "
                           "expected [${kept}] [${dropped}] [${unbalanced}]")
    endif()
endfunction()

# MSVC options: dropped
expect("-utf-8" "" "-utf-8" "")
expect("/permissive-" "" "/permissive-" "")
expect("$<$<CXX_COMPILER_ID:MSVC>:/W4>" "" "$<$<CXX_COMPILER_ID:MSVC>:/W4>" "")
expect("$<$<AND:$<COMPILE_LANGUAGE:CXX>,$<CXX_COMPILER_ID:MSVC>>:/utf-8>" ""
       "$<$<AND:$<COMPILE_LANGUAGE:CXX>,$<CXX_COMPILER_ID:MSVC>>:/utf-8>" "")
# GNU options with a path or a slash inside: kept
expect("-fmacro-prefix-map=D:/bld=." "-fmacro-prefix-map=D:/bld=." "" "")
expect("-I$<INSTALL_PREFIX>/include" "-I$<INSTALL_PREFIX>/include" "" "")
expect("-DFOO=a:/b" "-DFOO=a:/b" "" "")
# a drive letter in the payload of a generator expression: kept
expect("$<$<COMPILE_LANGUAGE:CXX>:-fmacro-prefix-map=D:/bld=.>" "$<$<COMPILE_LANGUAGE:CXX>:-fmacro-prefix-map=D:/bld=.>" "" "")
expect("$<BUILD_INTERFACE:-IC:/inc>" "$<BUILD_INTERFACE:-IC:/inc>" "" "")
expect("$<$<CONFIG:Release>:-DFOO=a:/b>" "$<$<CONFIG:Release>:-DFOO=a:/b>" "" "")
# an MSVC option in a nested generator expression: dropped
expect("$<$<CONFIG:Release>:$<$<CXX_COMPILER_ID:MSVC>:/O2>>" "" "$<$<CONFIG:Release>:$<$<CXX_COMPILER_ID:MSVC>:/O2>>" "")
# two expressions side by side: not one payload, kept
expect("$<1:-O2>$<1:/W4>" "$<1:-O2>$<1:/W4>" "" "")
# one branch of $<IF:...> only: kept
expect("$<IF:$<CXX_COMPILER_ID:MSVC>,/W4,-Wall>" "$<IF:$<CXX_COMPILER_ID:MSVC>,/W4,-Wall>" "" "")
# a generator expression with `;` is one option, kept whole
expect("$<$<BOOL:1>:-O2;-utf-8>;-Wall" "$<$<BOOL:1>:-O2;-utf-8>;-Wall" "" "")
# mixed: only the MSVC ones go, in order
expect("-Wall;/permissive-;-utf-8;-O2" "-Wall;-O2" "/permissive-;-utf-8" "")
# unbalanced: kept, reported
expect("$<$<BOOL:1>:/W4" "$<$<BOOL:1>:/W4" "" "$<$<BOOL:1>:/W4")
expect("/W4>" "/W4>" "" "/W4>")
