#include "marco/Runtime/FMI3/Solver.h"
#include "marco/Runtime/Printers/Printer.h"
#include "marco/Runtime/Printers/Dummy/Printer.h"
#include <iostream>

namespace marco::fmi3 {
Solver::Solver() {
  simulation = new marco::runtime::Simulation();
  driver = marco::runtime::getDriver(simulation);

  std::cout << "Driver OK\n";
  printer = std::make_unique<marco::runtime::printing::DummyPrinter>(simulation);
  simulation->setPrinter(printer.get());
  std::cout << "Printer OK\n";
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
  std::cout << "start updating options\n";
  driver->updateOptions(currentTime, stepSize, tolDefined, tolerance);
  std::cout << "start doStep\n";
  driver->doStep(&currentTime, &stepSize);
  std::cout << "end doStep\n";
  return true;
}

} // namespace marco::fmi3
