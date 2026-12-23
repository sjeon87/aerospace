# SPDX-License-Identifier: GPL-2.0-only

build_lib(
  LIBNAME ntn
  SOURCE_FILES
    model/ntn-common.cc
  HEADER_FILES
    model/ntn-common.h
  LIBRARIES_TO_LINK
    ${libcore}
    ${libnetwork}
    ${libmobility}
    ${libantenna}
    ${libpropagation}
    ${libspectrum}
    ${libinternet}
    ${libpoint-to-point}
  TEST_SOURCES
    test/ntn-module-test-suite.cc
  GENERATE_EXPORT_HEADER
)
