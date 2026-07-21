marco_add_runtime_static_library(FMI3_static
    FMI3.cpp
    Solver.cpp
    )

set(FMI3_LINKED_LIBS
    CLI
    )

target_link_libraries(FMI3_static
    PUBLIC
    ${FMI3_LINKED_LIBS}
    )
