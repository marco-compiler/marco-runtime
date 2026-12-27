# Options libraries.
set(OPTIONS_SRC
    Options.cpp)

marco_add_runtime_shared_library(OptionsMultithreading
    ${OPTIONS_SRC})

marco_add_runtime_static_library(OptionsMultithreading_static
    ${OPTIONS_SRC})

# Main libraries.
# The thread pool has to be unique within the program. The solvers are shared
# libraries, and therefore have to use the shared version. The static version is
# meant for fully static programs.
set(SRC
    CLI.cpp
    ThreadPool.cpp)

marco_add_runtime_shared_library(Multithreading
    ${SRC})

marco_add_runtime_static_library(Multithreading_static
    ${SRC})

target_link_libraries(Multithreading
    PUBLIC
    CLI
    OptionsMultithreading)

target_link_libraries(Multithreading_static
    PUBLIC
    CLI
    OptionsMultithreading_static)

if (Threads_FOUND)
    target_link_libraries(Multithreading
        PUBLIC
        Threads::Threads)

    target_link_libraries(Multithreading_static
        PUBLIC
        Threads::Threads)
endif()
