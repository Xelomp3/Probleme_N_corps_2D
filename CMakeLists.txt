cmake_minimum_required(VERSION 3.16)
project(nbody VERSION 2026 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Release par défaut si rien n'est précisé
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Type de compilation" FORCE)
endif()
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG")
set(CMAKE_CXX_FLAGS_DEBUG   "-g -O0")

# Chemins des bibliothèques 
set(EIGEN_DIR "${CMAKE_SOURCE_DIR}/libraries/eigen" CACHE PATH "Racine d'Eigen")
set(TOML_DIR  "${CMAKE_SOURCE_DIR}/libraries/toml"  CACHE PATH "Dossier contenant toml11/")

if(NOT EXISTS "${EIGEN_DIR}/Eigen/Dense")
  message(FATAL_ERROR "Eigen introuvable dans '${EIGEN_DIR}'. Utiliser -DEIGEN_DIR=<chemin>")
endif()
if(NOT EXISTS "${TOML_DIR}/toml11/single_include/toml.hpp")
  message(FATAL_ERROR "toml11 introuvable dans '${TOML_DIR}'. Utiliser -DTOML_DIR=<chemin>")
endif()

# Tous les .cpp de src/
file(GLOB SOURCES CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/src/*.cpp")

add_executable(nbody ${SOURCES})
target_include_directories(nbody PRIVATE
  "${CMAKE_SOURCE_DIR}/src"
  "${EIGEN_DIR}"
  "${TOML_DIR}")
target_compile_options(nbody PRIVATE -Wall -Wextra)

# Exécutable placé dans le répertoire du projet
set_target_properties(nbody PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}")