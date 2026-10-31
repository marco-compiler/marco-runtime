#include "marco/Runtime/FMI3/Solver.h"
#include "marco/Runtime/Printers/Printer.h"
#include "marco/Runtime/Printers/Dummy/Printer.h"
#include "marco/Runtime/Simulation/Options.h"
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

void Solver::initialize(double startTime, bool stopDefined, double stopTime, bool tolDefined, double tolValue) {
  simulationInfo.startTime = startTime;
  marco::runtime::simulation::getOptions().startTime = startTime;
  if(stopDefined){
    simulationInfo.stopTimeDefined = true;
    simulationInfo.stopTime = stopTime;
    marco::runtime::simulation::getOptions().endTime = stopTime;
  }
  // set tolDefined to false if need to define tolerance to the solver
  simulationInfo.tolDefined = !tolDefined;
  if(tolDefined){
    simulationInfo.tolerance = tolValue;
  }
  driver->updateOptions(0, simulationInfo.tolDefined, simulationInfo.tolerance, false);
  simulationInfo.tolDefined = true;
}

void Solver::updateStepSize(double stepSize){
  driver->updateOptions(stepSize, simulationInfo.tolDefined, simulationInfo.tolerance, false);
}

void Solver::updateVariables(){
  driver->updateVariables();
}


void Solver::start(){
  simulationInfo.started = true;
  // For IDA's calcIC (run only once)
  driver->updateOptions(0, simulationInfo.tolDefined, simulationInfo.tolerance, true);
}

bool Solver::doStep(double currentTime, double stepSize){
  driver->doStep(&currentTime, &stepSize);
  return true;
}

} // namespace marco::fmi3
