cmake_minimum_required(VERSION 3.20)

project(shell_aio VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(SHELL_AIO_WERROR "Treat compiler warnings as errors" OFF)
option(SHELL_AIO_SANITIZE "Build with AddressSanitizer and UBSan" OFF)

function(enable_project_warnings target)
  if(CMAKE_CXX_COMPILER_ID MATCHES "AppleClang|Clang|GNU")
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic -Wshadow)
    if(SHELL_AIO_WERROR)
      target_compile_options(${target} PRIVATE -Werror)
    endif()
  endif()
endfunction()

if(SHELL_AIO_SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()

# --- Targets ----------------------------------------------------------------

add_library(shell_aio_core STATIC src/core.cpp)
target_include_directories(shell_aio_core PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/src)
enable_project_warnings(shell_aio_core)

add_executable(shell-aio src/main.cpp)
target_link_libraries(shell-aio PRIVATE shell_aio_core)
enable_project_warnings(shell-aio)

include(GNUInstallDirs)
install(TARGETS shell-aio RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# --- Tests ------------------------------------------------------------------

include(CTest)
if(BUILD_TESTING)
  # An installed Catch2 that was built without the sanitizers trips libc++'s
  # container annotations, so the sanitizer presets build it from source.
  option(SHELL_AIO_FETCH_CATCH2
    "Build Catch2 from source instead of using an installed copy" OFF)

  if(NOT SHELL_AIO_FETCH_CATCH2)
    find_package(Catch2 3 QUIET)
  endif()
  if(NOT Catch2_FOUND)
    include(FetchContent)
    FetchContent_Declare(Catch2
      GIT_REPOSITORY https://github.com/catchorg/Catch2.git
      GIT_TAG v3.8.1)
    FetchContent_MakeAvailable(Catch2)
  endif()

  add_executable(shell_aio_tests tests/test_core.cpp)
  target_link_libraries(shell_aio_tests PRIVATE
    shell_aio_core Catch2::Catch2WithMain)
  enable_project_warnings(shell_aio_tests)

  include(Catch)
  catch_discover_tests(shell_aio_tests)

  add_test(NAME cli_help COMMAND shell-aio --help)
  set_tests_properties(cli_help PROPERTIES
    PASS_REGULAR_EXPRESSION "Usage: .*shell-aio")

  add_test(NAME cli_unknown_argument COMMAND shell-aio --no-such-flag)
  set_tests_properties(cli_unknown_argument PROPERTIES WILL_FAIL TRUE)

  add_test(NAME cli_missing_size_value COMMAND shell-aio --size)
  set_tests_properties(cli_missing_size_value PROPERTIES WILL_FAIL TRUE)

  add_test(NAME cli_bad_size_value COMMAND shell-aio --size twelve)
  set_tests_properties(cli_bad_size_value PROPERTIES WILL_FAIL TRUE)

  add_test(NAME cli_tiny_size COMMAND shell-aio --size 1)
  set_tests_properties(cli_tiny_size PROPERTIES WILL_FAIL TRUE)

  add_test(NAME cli_zero_passes COMMAND shell-aio --passes 0)
  set_tests_properties(cli_zero_passes PROPERTIES WILL_FAIL TRUE)
endif()

# --- Tooling ----------------------------------------------------------------

set(FORMAT_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/src/core.hpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/core.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp
  ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_core.cpp)

find_program(CLANG_FORMAT_EXE NAMES clang-format
  HINTS /opt/homebrew/opt/llvm/bin)
if(CLANG_FORMAT_EXE)
  add_custom_target(format
    COMMAND ${CLANG_FORMAT_EXE} -i ${FORMAT_SOURCES}
    COMMENT "Formatting C++ sources")
  add_custom_target(format-check
    COMMAND ${CLANG_FORMAT_EXE} --dry-run --Werror ${FORMAT_SOURCES}
    COMMENT "Checking C++ formatting")
endif()

find_program(CLANG_TIDY_EXE NAMES clang-tidy
  HINTS /opt/homebrew/opt/llvm/bin)
if(CLANG_TIDY_EXE)
  add_custom_target(tidy
    COMMAND ${CLANG_TIDY_EXE} -p ${CMAKE_BINARY_DIR} --quiet
      ${CMAKE_CURRENT_SOURCE_DIR}/src/core.cpp
      ${CMAKE_CURRENT_SOURCE_DIR}/src/main.cpp
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Running clang-tidy"
    USES_TERMINAL)
endif()
