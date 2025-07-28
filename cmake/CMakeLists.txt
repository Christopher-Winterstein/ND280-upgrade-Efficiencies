# CMakeLists.txt for sfgCrossingControlSamples package. It creates a library with dictionary and a main program
cmake_minimum_required(VERSION 3.9 FATAL_ERROR)

find_package(nd280SoftwarePolicy 3.24)
if( NOT nd280SoftwarePolicy_FOUND) 
  message(FATAL_ERROR " nd280SoftwarePolicy not found - abort ")
endif()

include(sfgCrossingControlSamplesPackageVersion.cmake)
ND280_PROJECT(sfgCrossingControlSamples ${PACKAGE_VERSION} NOVERSION)
include(sfgCrossingControlSamplesND280_USE.cmake)

ND280_STANDARD_LIBRARY()

ND280_EXECUTABLE(RunSFGCrossingControlSamples RunSFGCrossingControlSamples.cxx)

ND280_END_PROJECT()
