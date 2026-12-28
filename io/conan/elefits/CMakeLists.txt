# EleFits builds only inside the Elements framework, so compile its four library modules here instead.
cmake_minimum_required(VERSION 3.23)
project(elefits LANGUAGES CXX)
find_package(cfitsio CONFIG REQUIRED)
find_package(Boost CONFIG REQUIRED)

set(modules EleFitsUtils EleFitsData EleCfitsioWrapper EleFits)
list(TRANSFORM modules PREPEND src/)

# The test helpers and the command line options need Elements and compiled Boost libraries.
set(not_packaged "/(Test[A-Z][A-Za-z]*|[A-Za-z]*Fixture|ProgramOptions)\\.(h|hpp|cpp)$")
set(sources ${modules})
list(TRANSFORM sources APPEND "/src/lib/*.cpp")
file(GLOB sources ${sources})
list(FILTER sources EXCLUDE REGEX "${not_packaged}")

add_library(elefits STATIC ${sources})
target_include_directories(elefits PRIVATE ${modules})
target_link_libraries(elefits PUBLIC cfitsio::cfitsio Boost::headers)
target_compile_features(elefits PRIVATE cxx_std_17)
target_compile_definitions(elefits PRIVATE ELEFITS_VERSION="${ELEFITS_VERSION}")
set_target_properties(elefits PROPERTIES POSITION_INDEPENDENT_CODE ON)

install(TARGETS elefits ARCHIVE DESTINATION lib)
foreach(module IN ITEMS EleFitsUtils EleFitsData EleCfitsioWrapper EleFits)
    install(DIRECTORY "src/${module}/${module}" DESTINATION include
        FILES_MATCHING PATTERN "*.h" PATTERN "*.hpp"
        REGEX "${not_packaged}" EXCLUDE)
endforeach()
install(FILES src/LICENSE.md DESTINATION licenses)
