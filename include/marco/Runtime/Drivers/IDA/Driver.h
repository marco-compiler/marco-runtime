#ifndef MARCO_RUNTIME_DRIVERS_IDA_DRIVER_H
#define MARCO_RUNTIME_DRIVERS_IDA_DRIVER_H

#include "marco/Runtime/Drivers/Driver.h"

namespace marco::runtime {
class IDA : public Driver {
public:
  IDA(Simulation *simulation);

#ifdef CLI_ENABLE
  std::unique_ptr<cli::Category> getCLIOptions() override;
#endif // CLI_ENABLE

  int run() override;
  bool doStep(double *time = nullptr, double *timeStep = nullptr) override;
  
  void updateOptions(bool stepDefined, double stepSize, bool tolDefined, double tolerance, bool start) override;
  void updateVariables() override;
};
} // namespace marco::runtime

#endif // MARCO_RUNTIME_DRIVERS_IDA_DRIVER_H
