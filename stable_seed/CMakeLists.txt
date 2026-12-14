# Build the equatorially symmetric Stable helper in its own executable.
# The two KADATH implementations export the same C++ symbols.
file(GLOB_RECURSE stable_sources CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
add_library(kadath_isolated STATIC ${stable_sources})
target_include_directories(kadath_isolated PUBLIC include include/Kadath_point_h src/Array
                           ${Boost_INCLUDE_DIRS} ${FFTW_INCLUDE})
target_compile_definitions(kadath_isolated PUBLIC BOOST_BIND_GLOBAL_PLACEHOLDERS)
target_link_libraries(kadath_isolated PUBLIC MPI::MPI_CXX GSL::gsl GSL::gslcblas
                      ${FFTW_LIB} ${NUMERIC_LIBS} Threads::Threads ${CMAKE_DL_LIBS})
add_executable(make_initbin_bhns make_initbin_bhns.cpp)
target_link_libraries(make_initbin_bhns PRIVATE kadath_isolated)
add_executable(prepare_cold prepare_cold.cpp)
target_include_directories(prepare_cold PRIVATE ${Boost_INCLUDE_DIRS})
