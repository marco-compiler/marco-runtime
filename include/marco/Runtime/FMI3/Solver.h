#ifndef MARCO_RUNTIME_FMI3_SOLVER_H
#define MARCO_RUNTIME_FMI3_SOLVER_H

#include "marco/Runtime/Drivers/Driver.h"
#include "marco/Runtime/Simulation/Runtime.h"

namespace marco::fmi3 {

class Solver {
public:
  Solver();

  ~Solver();

  bool doStep(double currentTime, double stepSize);

  void setTolerance(bool defined, double tolValue);

private:
  marco::runtime::Simulation *simulation;
  std::unique_ptr<marco::runtime::Driver> driver;
  std::unique_ptr<marco::runtime::Printer> printer;
  bool tolDefined;
  double tolerance;
};
} // namespace marco::fmi3

#endif // MARCO_RUNTIME_FMI3_SOLVER_H
