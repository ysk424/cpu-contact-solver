cmake_minimum_required(VERSION 3.16)
project(cpu_contact VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(CPU_CONTACT_SHARED "Build shared library (DLL / .so)" ON)
option(CPU_CONTACT_BUILD_TESTS "Build smoke tests" ON)

set(CPU_CONTACT_SOURCES
  src/cpu_contact.cpp
  src/solver.cpp
)

if(CPU_CONTACT_SHARED)
  add_library(cpu_contact SHARED ${CPU_CONTACT_SOURCES})
else()
  add_library(cpu_contact STATIC ${CPU_CONTACT_SOURCES})
endif()

target_include_directories(cpu_contact
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/third_party/ppf
)
target_compile_definitions(cpu_contact PRIVATE CPU_CONTACT_BUILD)

find_package(OpenMP)
if(OpenMP_CXX_FOUND)
  target_link_libraries(cpu_contact PRIVATE OpenMP::OpenMP_CXX)
endif()

if(MSVC)
  target_compile_options(cpu_contact PRIVATE /W4 /EHsc /utf-8)
  if(NOT OpenMP_CXX_FOUND)
    target_compile_options(cpu_contact PRIVATE /openmp)
  endif()
else()
  target_compile_options(cpu_contact PRIVATE -Wall -Wextra -Wpedantic)
  if(NOT OpenMP_CXX_FOUND)
    target_compile_options(cpu_contact PRIVATE -fopenmp)
    target_link_options(cpu_contact PRIVATE -fopenmp)
  endif()
endif()

set_target_properties(cpu_contact PROPERTIES
  OUTPUT_NAME cpu_contact
  VERSION ${PROJECT_VERSION}
  SOVERSION 0
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN ON
)

if(CPU_CONTACT_BUILD_TESTS)
  enable_testing()
  add_executable(cpu_contact_tests tests/test_solver.cpp)
  target_link_libraries(cpu_contact_tests PRIVATE cpu_contact)
  if(MSVC)
    target_compile_options(cpu_contact_tests PRIVATE /utf-8)
  endif()
  if(WIN32 AND CPU_CONTACT_SHARED)
    add_custom_command(TARGET cpu_contact_tests POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
        $<TARGET_FILE:cpu_contact>
        $<TARGET_FILE_DIR:cpu_contact_tests>
    )
  endif()
  add_test(NAME cpu_contact_solver COMMAND cpu_contact_tests)
endif()

install(TARGETS cpu_contact
  RUNTIME DESTINATION bin
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
)
install(FILES include/cpu_contact/cpu_contact.h DESTINATION include/cpu_contact)
install(FILES LICENSE README.md DESTINATION share/cpu_contact)
