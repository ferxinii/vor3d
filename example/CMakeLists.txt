cmake_minimum_required(VERSION 3.20)
project(vor3d_example LANGUAGES C)

# Add the main library (vor3d) as a subdirectory
add_subdirectory(../ vor3d_build)

# One executable per program; meshes are read from example/meshes. The examples
# write their outputs (PNG, VTK) to the working directory, readme_figures to docs/img.
foreach(ex example_voronoi example_medax readme_figures)
    add_executable(${ex} ${ex}.c)
    target_link_libraries(${ex} PRIVATE vor3d m)
    target_compile_options(${ex} PRIVATE -Wall -Werror -Wextra -O3)
    target_compile_definitions(${ex} PRIVATE MESH_DIR="${CMAKE_CURRENT_SOURCE_DIR}/meshes")
endforeach()
target_compile_definitions(readme_figures PRIVATE FIG_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../docs/img")
