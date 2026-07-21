#include "marco/Runtime/FMI3/Solver.h"

namespace marco::fmi3 {
Solver::Solver() {
  simulation = new marco::runtime::Simulation();
  driver = marco::runtime::getDriver(simulation);
}

Solver::~Solver() {
  delete simulation;
}

void Solver::setTolerance(bool defined, double tolValue) {
  // set tolDefined to false if need to define tolerance to the solver
  tolDefined = !defined;
  if(defined){
    tolerance = tolValue;
  }
}

bool Solver::doStep(double currentTime, double stepSize){
  driver->updateOptions(currentTime, stepSize, tolDefined, tolerance);
  driver->doStep(&currentTime, &stepSize);
}

} // namespace marco::fmi3
