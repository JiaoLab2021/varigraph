cmake_minimum_required(VERSION 3.12)

project(varigraph C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)

# ------ htslib: build external/htslib into a static libhts.a (zlib only; no bz2, lzma or libcurl) ------
set(HTS_SRC "${CMAKE_CURRENT_SOURCE_DIR}/external/htslib")
set(HTS_BUILD "${CMAKE_CURRENT_BINARY_DIR}/external_build/htslib")
set(HTS_LIB "${HTS_BUILD}/libhts.a")
if(NOT EXISTS "${HTS_SRC}/bgzf.c" OR NOT EXISTS "${HTS_SRC}/htscodecs/htscodecs/htscodecs.c")
    message(FATAL_ERROR "external/htslib is missing. Run: git submodule update --init --recursive")
endif()
find_program(MAKE_EXECUTABLE NAMES gmake make)
if(NOT MAKE_EXECUTABLE)
    message(FATAL_ERROR "GNU make is required to build external/htslib")
endif()

# The build copy has no .git, so htslib cannot derive the htscodecs version itself.
file(STRINGS "${HTS_SRC}/htscodecs/configure.ac" HTSCODECS_AC_INIT LIMIT_COUNT 1 REGEX "^AC_INIT\\(htscodecs,")
string(REGEX MATCH "[0-9]+(\\.[0-9]+)+" HTSCODECS_VERSION "${HTSCODECS_AC_INIT}")
set(HTSCODECS_VERSION_H "${CMAKE_CURRENT_BINARY_DIR}/external_build/htscodecs_version.h")
file(WRITE "${HTSCODECS_VERSION_H}" "#define HTSCODECS_VERSION_TEXT \"${HTSCODECS_VERSION}\"\n")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${HTS_SRC}/htscodecs/configure.ac")

set(HTS_MAKE ${CMAKE_COMMAND} -E env MAKEFLAGS=s ${MAKE_EXECUTABLE} -C "${HTS_BUILD}" "CC=${CMAKE_C_COMPILER}" "CPPFLAGS=-I${ZLIB_INCLUDE_DIRS}")
add_custom_command(
    OUTPUT "${HTS_LIB}"
    COMMAND /bin/sh -c "rm -rf '${HTS_BUILD}' && mkdir -p '${HTS_BUILD}' && tar -C '${HTS_SRC}' --exclude=.git -cf - . | tar -C '${HTS_BUILD}' -xf - && test -f '${HTS_BUILD}/bgzf.c'"
    COMMAND ${HTS_MAKE} distclean
    COMMAND ${CMAKE_COMMAND} -E copy "${HTSCODECS_VERSION_H}" "${HTS_BUILD}/htscodecs/htscodecs/version.h"
    COMMAND ${HTS_MAKE} config.h
    COMMAND sed -i -E "/^#define (HAVE_LIBBZ2|HAVE_LIBLZMA|HAVE_LZMA_H|HAVE_LIBCURL) 1$/d" "${HTS_BUILD}/config.h"
    COMMAND ${HTS_MAKE} -j 5 NONCONFIGURE_OBJS= libhts.a
    DEPENDS "${HTS_SRC}/version.sh" "${HTS_SRC}/htscodecs/configure.ac"
    COMMENT "Building htslib (libhts.a)"
    VERBATIM
)
add_custom_target(htslib DEPENDS "${HTS_LIB}")
add_library(hts STATIC IMPORTED)
set_target_properties(hts PROPERTIES
    IMPORTED_LOCATION "${HTS_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${HTS_SRC}"
    INTERFACE_LINK_LIBRARIES "ZLIB::ZLIB;Threads::Threads;m"
)

set(SRC_FILES_CLI
    src/OptionParser.cpp
    src/CommandRunner.cpp
)

# Add source files for CPU version
set(SRC_FILES_CPU
    src/construct_index.cpp
    src/counting_bloom_filter.cpp
    src/fastq_kmer.cpp
    src/genotype.cpp
    src/get_time.cpp
    src/haplotype_select.cpp
    src/kmer.cpp
    src/MurmurHash3.cpp
    src/strip_split_join.cpp
    src/varigraph.cpp
)

# Add source files for GPU version
set(SRC_FILES_GPU
    src/construct_index.cu
    src/counting_bloom_filter.cu
    src/fastq_kmer.cu
    src/kmer.cu
    src/MurmurHash3.cu
    src/varigraph.cu
)

# Add executable for CPU version
add_executable(varigraph main.cpp ${SRC_FILES_CLI} ${SRC_FILES_CPU})
target_compile_options(varigraph PRIVATE -O3)

# Include directories and link libraries for CPU version
target_include_directories(varigraph PRIVATE include)
add_dependencies(varigraph htslib)
target_link_libraries(varigraph hts stdc++fs)

# Check for GPU, CUDA, and NVCC
if(POLICY CMP0104)
    cmake_policy(SET CMP0104 NEW)
endif()
find_package(CUDA)
if(CUDA_FOUND)
    message(STATUS "Found CUDA, building GPU version.")
    # Set compiler options for CUDA
    set(CUDA_NVCC_FLAGS -O3 -std=c++17 --extended-lambda)

    # Add executable for GPU version
    cuda_add_executable(varigraph-gpu main.cpp src/CommandRunner.cu ${SRC_FILES_CLI} ${SRC_FILES_CPU} ${SRC_FILES_GPU})
    target_compile_definitions(varigraph-gpu PRIVATE VARIGRAPH_GPU)
    target_compile_options(varigraph-gpu PRIVATE -O3)

    # Set CUDA_ARCHITECTURES
    set_property(TARGET varigraph-gpu PROPERTY CUDA_ARCHITECTURES "sm_50")

    # Include directories and link libraries
    target_include_directories(varigraph-gpu PRIVATE include)
    add_dependencies(varigraph-gpu htslib)
    target_link_libraries(varigraph-gpu hts stdc++fs)

    # Install varigraph-gpu
    install(TARGETS varigraph-gpu DESTINATION bin)
else()
    message(STATUS "CUDA not found, building CPU version only.")
endif()

# Install function for CPU version
install(TARGETS varigraph DESTINATION bin COMPONENT varigraph_runtime)
install(FILES completion/varigraph.bash DESTINATION share/bash-completion/completions RENAME varigraph COMPONENT varigraph_runtime)
install(DIRECTORY include/ DESTINATION include)
file(GLOB EXECUTABLES "bin/varigraph*")
foreach(EXECUTABLE ${EXECUTABLES})
    install(PROGRAMS ${EXECUTABLE} DESTINATION bin)
endforeach()
