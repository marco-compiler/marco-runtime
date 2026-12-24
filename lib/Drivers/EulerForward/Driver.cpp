#include "marco/Runtime/Drivers/EulerForward/Driver.h"
#include "marco/Runtime/Drivers/Common/CompensatedSum.h"
#include "marco/Runtime/Drivers/EulerForward/CLI.h"
#include "marco/Runtime/Simulation/Options.h"
#include "marco/Runtime/Simulation/Profiler.h"
#include "marco/Runtime/Simulation/Runtime.h"
#include "marco/Runtime/Solvers/EulerForward/Options.h"
#include "marco/Runtime/Solvers/EulerForward/Profiler.h"
#include <cmath>
#include <iostream>
#include <limits>

namespace marco::runtime {
EulerForward::EulerForward(Simulation *simulation) : Driver(simulation) {}

#ifdef CLI_ENABLE
std::unique_ptr<cli::Category> EulerForward::getCLIOptions() {
  return std::make_unique<eulerforward::CommandLineOptions>();
}
#endif // CLI_ENABLE

int EulerForward::run() {
  if (marco::runtime::simulation::getOptions().debug) {
    std::cerr << "[Euler Forward] Starting simulation" << std::endl;
  }

  double endTime = simulation::getOptions().endTime;
  double timeStep = eulerforward::getOptions().timeStep;

  // The time is accumulated with a compensated summation, so that its rounding
  // error stays within a few ulps regardless of the number of steps. The end
  // time is considered as reached within that error, so that no further,
  // negligible step is done.
  CompensatedSum<double> time = getTime();

  double tolerance =
      4 * std::numeric_limits<double>::epsilon() * std::abs(endTime);

  while (endTime - time > tolerance) {
    // The last step is shortened to end exactly at the end time.
    double remainingTime = endTime - time;
    bool isLastStep = remainingTime <= timeStep;
    double currentTimeStep = isLastStep ? remainingTime : timeStep;

    // Compute the next values of the state variables.
    if (marco::runtime::simulation::getOptions().debug) {
      std::cerr << "[Euler Forward] Updating state variables" << std::endl;
    }

    EULER_FORWARD_PROFILER_STATEVAR_START
    updateStateVariables(currentTimeStep);
    EULER_FORWARD_PROFILER_STATEVAR_STOP

    // Move to the next step.
    if (marco::runtime::simulation::getOptions().debug) {
      std::cerr << "[Euler Forward] Updating time and non-state variables"
                << std::endl;
    }

    EULER_FORWARD_PROFILER_NONSTATEVAR_START

    if (isLastStep) {
      time = endTime;
    } else {
      time += currentTimeStep;
    }

    setTime(time);

    updateNonStateVariables();
    EULER_FORWARD_PROFILER_NONSTATEVAR_STOP

    if (marco::runtime::simulation::getOptions().debug) {
      std::cerr << "[Euler Forward] Printing values" << std::endl;
    }

    // Print the values.
    getSimulation()->getPrinter()->printValues();
  }

  if (marco::runtime::simulation::getOptions().debug) {
    std::cerr << "[Euler Forward] Simulation finished" << std::endl;
  }

  return EXIT_SUCCESS;
}
} // namespace marco::runtime

namespace marco::runtime {
std::unique_ptr<Driver> getDriver(Simulation *simulation) {
  return std::make_unique<EulerForward>(simulation);
}
} // namespace marco::runtime
