add_custom_target(MARCORuntimeUnitTests)

set_target_properties(MARCORuntimeUnitTests
    PROPERTIES FOLDER "MARCO runtime unit tests")

include(GoogleTest)

marco_add_unittest(MARCORuntimeTest
    BuiltInFunctionsTest.cpp
    MathTest.cpp
    UtilityFunctionsTest.cpp)

target_link_libraries(MARCORuntimeTest
    PUBLIC
    Support)

marco_add_unittest(MARCORuntimeModelingTest
    MultidimensionalRangeTest.cpp)

target_link_libraries(MARCORuntimeModelingTest
    PUBLIC
    Modeling)

marco_add_unittest(MARCORuntimeSchedulerTest
    SchedulerTest.cpp)

target_link_libraries(MARCORuntimeSchedulerTest
    PUBLIC
    Simulation_static)

if (MARCO_ENABLE_SUNDIALS)
    marco_add_unittest(MARCORuntimeKINSOLTest
        KINSOLTest.cpp)

    target_compile_definitions(MARCORuntimeKINSOLTest
        PRIVATE
        SUNDIALS_ENABLE)

    target_link_libraries(MARCORuntimeKINSOLTest
        PUBLIC
        SolverKINSOL_static)
endif()
