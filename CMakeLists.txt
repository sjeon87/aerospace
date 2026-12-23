# SPDX-License-Identifier: GPL-2.0-only

build_lib(
  LIBNAME ntn
  SOURCE_FILES
    model/ntn-common.cc
    model/ntn-dynamic-ue-mobility-model.cc
    model/ntn-markov-channel-condition-model.cc
    model/ntn-propagation-loss-model.cc
    model/ntn-satellite-attitude.cc
    model/ntn-sgp4-mobility-model.cc
    model/ntn-two-hop-propagation-delay-model.cc
    model/ntn-visibility-filter.cc
  HEADER_FILES
    model/ntn-common.h
    model/ntn-dynamic-ue-mobility-model.h
    model/ntn-markov-channel-condition-model.h
    model/ntn-propagation-loss-model.h
    model/ntn-satellite-attitude.h
    model/ntn-sgp4-mobility-model.h
    model/ntn-two-hop-propagation-delay-model.h
    model/ntn-visibility-filter.h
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
    test/ntn-phase3-test-suite.cc
  GENERATE_EXPORT_HEADER
)
