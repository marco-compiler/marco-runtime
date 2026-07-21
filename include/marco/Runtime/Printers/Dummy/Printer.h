#ifndef MARCO_RUNTIME_PRINTING_PRINTERS_DUMMY_H
#define MARCO_RUNTIME_PRINTING_PRINTERS_DUMMY_H

#include "marco/Runtime/Printers/Printer.h"

namespace marco::runtime::printing {
class DummyPrinter : public Printer {
public:
  DummyPrinter(Simulation *simulation);

#ifdef CLI_ENABLE
  std::unique_ptr<cli::Category> getCLIOptions() override;
#endif // CLI_ENABLE

  void simulationBegin() override;

  void printValues() override;

  void simulationEnd() override;
};
} // namespace marco::runtime::printing

#endif // MARCO_RUNTIME_PRINTING_PRINTERS_DUMMY_H
