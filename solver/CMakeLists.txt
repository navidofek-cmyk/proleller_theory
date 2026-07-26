cmake_minimum_required(VERSION 3.16)
project(propvlm CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O2")

add_executable(propvlm src/main.cpp)
target_include_directories(propvlm PRIVATE include)

find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
  target_link_libraries(propvlm PRIVATE OpenMP::OpenMP_CXX)
endif()
