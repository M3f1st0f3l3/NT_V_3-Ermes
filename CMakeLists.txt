cmake_minimum_required(VERSION 3.28)
project(NT_V_2)

set(CMAKE_CXX_STANDARD 23)
find_package(MPI REQUIRED)
find_package(GSL REQUIRED)

include_directories(
        NT_V_3_0/
        library
        ${MPI_INCLUDE_PATH}
        ${gsl}

)


#includes all the .cpp files in my library directory
file(GLOB LIBRARY_SOURCES NT_V_3_0/library/*.cpp)

set(SOURCES
        main.cpp
        ${LIBRARY_SOURCES}
        ${MPI_LIBRARIES}

)
set(SOURCES2
        main2.cpp
        ${LIBRARY_SOURCES}
        ${MPI_LIBRARIES}
)
add_executable(MyProject ${SOURCES})
add_executable(MyProject2 ${SOURCES2})
target_link_libraries(MyProject MPI::MPI_CXX)
target_link_libraries(MyProject GSL::gsl GSL::gslcblas)
target_link_libraries(MyProject2 MPI::MPI_CXX)
target_link_libraries(MyProject2 GSL::gsl GSL::gslcblas)


