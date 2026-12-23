cmake_minimum_required(VERSION 3.20)
project(richelieu_dic VERSION 0.3.0 LANGUAGES CXX)

option(RDIC_BUILD_PYTHON "Construir el módulo Python (pybind11)" ON)
option(RDIC_BUILD_TESTS "Construir los tests C++ (ctest)" ON)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Reproducibilidad (R-D5): sin -ffast-math ni -march=native. Sin contracción en FMA (D-040): GCC la
# hace por defecto en C++ (-ffp-contract=fast) si la arquitectura de destino tiene FMA, y el
# redondeo dependería del compilador y de cómo agrupe cada expresión.
if(MSVC)
  set(RDIC_WARN /W4 /permissive- /fp:precise)
else()
  set(RDIC_WARN -Wall -Wextra -Wpedantic -fno-fast-math -ffp-contract=off)
endif()

# ---- Núcleo numérico (sin dependencia de Python) ----
add_library(rdic_core STATIC cpp/src/core.cpp cpp/src/bspline.cpp cpp/src/shape.cpp cpp/src/icgn.cpp
            cpp/src/propagation.cpp)
target_include_directories(rdic_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/cpp/include)
target_compile_options(rdic_core PRIVATE ${RDIC_WARN})
target_compile_definitions(rdic_core PUBLIC RDIC_VERSION="${PROJECT_VERSION}")

# ---- Módulo Python ----
if(RDIC_BUILD_PYTHON)
  find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
  find_package(pybind11 CONFIG REQUIRED)
  pybind11_add_module(_core MODULE cpp/bindings/module.cpp)
  target_link_libraries(_core PRIVATE rdic_core)
  target_compile_options(_core PRIVATE ${RDIC_WARN})
  install(TARGETS _core DESTINATION richelieu_dic)
endif()

# ---- Tests C++ ----
if(RDIC_BUILD_TESTS)
  enable_testing()
  add_executable(test_core cpp/tests/test_core.cpp)
  target_link_libraries(test_core PRIVATE rdic_core)
  target_compile_options(test_core PRIVATE ${RDIC_WARN})
  add_test(NAME test_core COMMAND test_core)
  add_executable(test_bspline cpp/tests/test_bspline.cpp)
  target_link_libraries(test_bspline PRIVATE rdic_core)
  target_compile_options(test_bspline PRIVATE ${RDIC_WARN})
  add_test(NAME test_bspline COMMAND test_bspline)
  add_executable(test_icgn cpp/tests/test_icgn.cpp)
  target_link_libraries(test_icgn PRIVATE rdic_core)
  target_compile_options(test_icgn PRIVATE ${RDIC_WARN})
  add_test(NAME test_icgn COMMAND test_icgn)
  add_executable(test_propagation cpp/tests/test_propagation.cpp)
  target_link_libraries(test_propagation PRIVATE rdic_core)
  target_compile_options(test_propagation PRIVATE ${RDIC_WARN})
  add_test(NAME test_propagation COMMAND test_propagation)
endif()
