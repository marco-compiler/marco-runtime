#ifndef MARCO_RUNTIME_DRIVERS_EULERFORWARD_DRIVER_H
#define MARCO_RUNTIME_DRIVERS_EULERFORWARD_DRIVER_H

#include "marco/Runtime/Drivers/Driver.h"

namespace marco::runtime {
class EulerForward : public Driver {
public:
  EulerForward(Simulation *simulation);

#ifdef CLI_ENABLE
  std::unique_ptr<cli::Category> getCLIOptions() override;
#endif // CLI_ENABLE

  int run() override;
  bool doStep(double *time, double *timeStep = nullptr) override;

  void updateOptions(bool stepDefined, double stepSize, bool tolDefined, double tolerance, bool start) override;
  void updateVariables() override;
};
} // namespace marco::runtime

//===---------------------------------------------------------------------===//
// Functions defined inside the module of the compiled model
//===---------------------------------------------------------------------===//

extern "C" {
void updateNonStateVariables();
void updateStateVariables(double timeStep);
}

#endif // MARCO_RUNTIME_DRIVERS_EULERFORWARD_DRIVER_H
