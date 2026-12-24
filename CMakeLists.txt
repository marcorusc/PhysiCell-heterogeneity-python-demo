cmake_minimum_required(VERSION 3.15)
project(heterogeneity_demo LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(PHYSICELL_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/.deps/physicellpy/PhysiCell-development"
    CACHE PATH "Pinned PhysiCell source")
add_subdirectory(.deps/physicellpy physicellpy)
add_executable(heterogeneity_cpp
    "${PHYSICELL_ROOT}/sample_projects/heterogeneity/main.cpp"
    "${PHYSICELL_ROOT}/sample_projects/heterogeneity/custom_modules/custom.cpp")
target_include_directories(heterogeneity_cpp PRIVATE "${PHYSICELL_ROOT}")
target_link_libraries(heterogeneity_cpp PRIVATE physicell_core)
