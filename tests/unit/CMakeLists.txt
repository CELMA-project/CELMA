add_executable(operatorTests operators.cxx)
target_link_libraries(operatorTests bout++::bout++)
set_target_properties(operatorTests PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
