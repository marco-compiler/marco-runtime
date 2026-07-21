# Main library.
marco_add_runtime_static_library(PrinterDummy
    ../Printer.cpp
    Printer.cpp)
    
target_link_libraries(PrinterDummy
    PUBLIC
    CLI
)