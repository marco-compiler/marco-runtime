#include "marco/Runtime/FMI3/Solver.h"
#include "marco/Runtime/Printers/Printer.h"
#include "marco/Runtime/Printers/Dummy/Printer.h"
#include <iostream>

namespace marco::fmi3 {
Solver::Solver() {
  simulation = new marco::runtime::Simulation();
  driver = marco::runtime::getDriver(simulation);

  printer = std::make_unique<marco::runtime::printing::DummyPrinter>(simulation);
  simulation->setPrinter(printer.get());
}

Solver::~Solver() {
  delete simulation;
}

void Solver::setTolerance(bool defined, double tolValue) {
  // set tolDefined to false if need to define tolerance to the solver
  simulationInfo.tolDefined = !defined;
  if(defined){
    simulationInfo.tolerance = tolValue;
  }
}

bool Solver::doStep(double currentTime, double stepSize){
  driver->updateOptions(currentTime, stepSize, simulationInfo.tolDefined, simulationInfo.tolerance, simulationInfo.started);
  driver->doStep(&currentTime, &stepSize);
  return true;
}

} // namespace marco::fmi3
