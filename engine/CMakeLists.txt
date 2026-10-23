cmake_minimum_required(VERSION 3.20)
project(crispr_engine LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# SeqAn3 >= 3.3 (needs GCC >= 11/12 or Clang >= 15; MSVC is NOT supported -> use WSL2/Docker).
# Configure with: -Dseqan3_DIR=/path/to/seqan3/build_system
find_package(seqan3 3.3 REQUIRED)
find_package(pybind11 CONFIG REQUIRED)

add_library(crispr_core STATIC src/engine.cpp)
target_include_directories(crispr_core PUBLIC include)
target_link_libraries(crispr_core PUBLIC seqan3::seqan3)
target_compile_options(crispr_core PRIVATE -Wall -Wextra)

add_executable(build_index src/build_index.cpp)
target_link_libraries(build_index PRIVATE crispr_core)

pybind11_add_module(crispr_engine src/bindings.cpp)
target_link_libraries(crispr_engine PRIVATE crispr_core)
