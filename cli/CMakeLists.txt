file(GLOB _src CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)
add_executable(cabgen ${_src})
target_link_libraries(cabgen PRIVATE boxwright_core CLI11::CLI11 bw_flags)
