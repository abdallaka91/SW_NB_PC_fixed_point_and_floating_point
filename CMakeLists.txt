cmake_minimum_required(VERSION 3.21)

set (CMAKE_EXPORT_COMPILE_COMMANDS ON)

set (CMAKE_CXX_STANDARD 20)
set (CMAKE_BUILD_TYPE Release)

set (CMAKE_CXX_STANDARD_REQUIRED        ON)
set (CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)

project(software-nb-polar-decoder LANGUAGES C CXX)

option (SANITIZE_DECODERS "Add sanitization values" OFF)

if (SANITIZE_DECODERS)
	set (SANITIZE_CXXFLAGS "-fsanitize=address;-fsanitize=undefined;-fno-omit-frame-pointer;-ggdb")
	set (SANITIZE_LDFLAGS  "-fsanitize=address;-fsanitize=undefined;-fno-omit-frame-pointer;-ggdb")
endif ()

add_compile_options (-march=native -mtune=native -O2 -g0 ${SANITIZE_CXXFLAGS})
add_compile_options (-Wall -Wextra)
add_link_options (${SANITIZE_LDFLAGS})

#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-unknown-pragmas -Wno-gnu-inline-cpp-without-extern -march=native -mtune=native -O3 -ffast-math -g3")

add_executable(fwht_validator EXCLUDE_FROM_ALL
        ${CMAKE_CURRENT_SOURCE_DIR}/apps/bench_fwht.cpp
)
target_include_directories (fwht_validator PUBLIC ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/src/common)
target_link_libraries      (fwht_validator PUBLIC utilities)

#######################################################################################################################################

add_executable(code_generator EXCLUDE_FROM_ALL
		${CMAKE_CURRENT_SOURCE_DIR}/apps/code_generator.cpp
		src/encoder/polar_encoder.cpp
)
target_include_directories (code_generator PUBLIC ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/src/common)
target_link_libraries      (code_generator PUBLIC utilities)

#######################################################################################################################################

add_subdirectory (src)

#######################################################################################################################################

add_library(NbScFFTdec SHARED
    ${CMAKE_CURRENT_SOURCE_DIR}/apps/LibNbScFFTdec.cpp
	src/decoders/decoder.cpp
	src/decoders/naive/decoder_naive.cpp
	src/decoders/specialized/decoder_specialized.cpp
	src/decoders/specialized_pruning/decoder_specialized_pruning.cpp
	src/decoders/naive_integer/decoder_naive_integer.cpp
	src/decoders/specialized_pruning_integer/decoder_specialized_pruning_integer.cpp
	src/hadamard/Hadamard.cpp
    src/encoder/polar_encoder.cpp
)
target_compile_options(NbScFFTdec PUBLIC "$<$<CONFIG:Debug>:${GCC_COMPILE_DEBUG_OPTIONS}>" -DALL_GFs)
target_compile_options(NbScFFTdec PUBLIC "$<$<CONFIG:Release>:${GCC_COMPILE_RELEASE_OPTIONS}>" -DALL_GFs)
#add_compile_options (-DALL_GFs)
target_include_directories (NbScFFTdec PUBLIC ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/src/common)
target_link_libraries      (NbScFFTdec PUBLIC utilities)

#######################################################################################################################################

add_subdirectory (simulator)

#######################################################################################################################################
