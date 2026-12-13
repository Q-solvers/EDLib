#
# enables testing with google test
# provides add_gtest(test) and add_gtest_release(test) commands
#

# check xml output
option(TestXMLOutput "Output tests to xml" OFF)

# custom function to add gtest with xml output
# arg0 - test (assume the source is ${test}.cpp
function(add_gtest test)
    if (TestXMLOutput)
        set (test_xml_output --gtest_output=xml:${test}.xml)
    endif(TestXMLOutput)

    if(${ARGC} EQUAL 2)
        set(source "${ARGV1}/${test}.cpp")
    else(${ARGC} EQUAL 2)
        set(source "${test}.cpp")
    endif(${ARGC} EQUAL 2)

    add_executable(${test} ${source})
    target_link_libraries(${test} ${LINK_ALL} ${LINK_TEST})
    add_test(NAME ${test} COMMAND ${test} ${test_xml_output})
endfunction(add_gtest)

# add test in release mode with gtest
function(add_gtest_release test)
    if (CMAKE_BUILD_TYPE STREQUAL Release)
        add_gtest(${test})
    endif()
endfunction(add_gtest_release)


# enable testing with gtest - use an installed GTest if one is found,
# otherwise fetch googletest with FetchContent.
#   * GTEST_ROOT (or GTest_DIR) points find_package at a custom install.
#   * FETCHCONTENT_SOURCE_DIR_GOOGLETEST=<path> uses a local googletest
#     checkout instead of downloading (e.g. for offline builds).
if (NOT tests_are_already_enabled AND Testing)
    find_package(GTest QUIET)

    if (NOT GTest_FOUND)
        message(STATUS "GTest not found; fetching googletest v1.15.2")
        include(FetchContent)
        # Test-only dependency: do not build gmock and do not install
        # googletest alongside EDLib.
        set(BUILD_GMOCK OFF)
        set(INSTALL_GTEST OFF)
        FetchContent_Declare(googletest
            GIT_REPOSITORY https://github.com/google/googletest.git
            GIT_TAG        v1.15.2
            GIT_SHALLOW    TRUE)
        FetchContent_MakeAvailable(googletest)
    endif()

    if (TARGET GTest::gtest_main)
        # googletest config package / FetchContent / FindGTest (CMake >= 3.20)
        set(GTEST_LIBRARY      GTest::gtest)
        set(GTEST_MAIN_LIBRARY GTest::gtest_main)
    else()
        # FindGTest module from CMake < 3.20
        set(GTEST_LIBRARY      GTest::GTest)
        set(GTEST_MAIN_LIBRARY GTest::Main)
    endif()
    set(GTEST_MAIN_LIBRARIES ${GTEST_MAIN_LIBRARY})
    set(LINK_TEST ${GTEST_LIBRARY} ${GTEST_MAIN_LIBRARY})
    set(tests_are_already_enabled TRUE)
endif()
