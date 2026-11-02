#ifndef MARCO_RUNTIME_FMI3_SOLVER_H
#define MARCO_RUNTIME_FMI3_SOLVER_H

#include "marco/Runtime/Drivers/Driver.h"
#include "marco/Runtime/Simulation/Runtime.h"

namespace marco::fmi3 {

struct FMUSimulationInfo {
  bool stepDefined{false};
  double firstStepSize{0}; // for IDA
  double startTime{0};
  bool stopTimeDefined{false};
  double stopTime{0};
  bool started{false};
  bool tolDefined{false};
  double tolerance;
};


class Solver {
public:
  Solver();

  ~Solver();

  void updateStepSize(double stepSize);

  void updateVariables();

  void start(double stepSize);

  bool doStep(double currentTime, double stepSize);

  void initialize(double startTime, bool stopDefined, double stopTime, bool defined, double tolValue);

private:
  marco::runtime::Simulation *simulation;
  std::unique_ptr<marco::runtime::Driver> driver;
  std::unique_ptr<marco::runtime::Printer> printer;

public:
  FMUSimulationInfo simulationInfo;
};
} // namespace marco::fmi3

#endif // MARCO_RUNTIME_FMI3_SOLVER_H
