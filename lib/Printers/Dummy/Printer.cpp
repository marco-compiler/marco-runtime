#include "marco/Runtime/Printers/Dummy/Printer.h"
#include <cassert>
#include <iostream>

using namespace ::marco::runtime;
using namespace ::marco::runtime::printing;

namespace marco::runtime::printing {
DummyPrinter::DummyPrinter(Simulation *simulation) : Printer(simulation) {}

#ifdef CLI_ENABLE
std::unique_ptr<cli::Category> DummyPrinter::getCLIOptions() {
  return nullptr;
}
#endif // CLI_ENABLE

void DummyPrinter::simulationBegin() { }

void DummyPrinter::printValues() { }

void DummyPrinter::simulationEnd() { }
} // namespace marco::runtime::printing
