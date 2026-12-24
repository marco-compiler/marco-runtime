#ifndef MARCO_RUNTIME_DRIVERS_RUNGEKUTTA_DRIVER_H
#define MARCO_RUNTIME_DRIVERS_RUNGEKUTTA_DRIVER_H

#include "marco/Runtime/Drivers/Driver.h"
#include <cstdint>

namespace marco::runtime {
class RungeKutta : public Driver {
public:
  RungeKutta(Simulation *simulation);

#ifdef CLI_ENABLE
  std::unique_ptr<cli::Category> getCLIOptions() override;
#endif // CLI_ENABLE

  int run() override;
};
} // namespace marco::runtime

//===---------------------------------------------------------------------===//
// Functions defined inside the module of the compiled model
//===---------------------------------------------------------------------===//

extern "C" {
void tryStep(double timeStep);
double estimateError();

/// Get the order of the error estimate of the method, or zero if the method is
/// not adaptive. The local error is proportional to the time step raised to the
/// order plus one.
int64_t getErrorEstimateOrder();

void acceptStep();
void updateNonStateVariables();
}

#endif // MARCO_RUNTIME_DRIVERS_RUNGEKUTTA_DRIVER_H
