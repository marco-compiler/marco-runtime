#include "marco/Runtime/Drivers/RungeKutta/Driver.h"
#include "marco/Runtime/Drivers/RungeKutta/CLI.h"
#include "marco/Runtime/Simulation/CompensatedSum.h"
#include "marco/Runtime/Simulation/Options.h"
#include "marco/Runtime/Simulation/Profiler.h"
#include "marco/Runtime/Simulation/Runtime.h"
#include "marco/Runtime/Solvers/RungeKutta/Options.h"
#include "marco/Runtime/Solvers/RungeKutta/Profiler.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>

namespace marco::runtime {
RungeKutta::RungeKutta(Simulation *simulation) : Driver(simulation) {}

#ifdef CLI_ENABLE
std::unique_ptr<cli::Category> RungeKutta::getCLIOptions() {
  return std::make_unique<rungekutta::CommandLineOptions>();
}
#endif // CLI_ENABLE

int RungeKutta::run() {
  if (marco::runtime::simulation::getOptions().debug) {
    std::cerr << "[Runge-Kutta] Starting simulation" << std::endl;
  }

  double endTime = simulation::getOptions().endTime;
  double timeStep = rungekutta::getOptions().timeStep;

  // The time step given by the user is also the maximum one, so that the
  // values are printed at least with its frequency.
  double maxTimeStep = timeStep;

  // The order of the error estimate, used to predict the error of a bigger
  // step. Zero in case of methods that are not adaptive.
  int64_t errorOrder = getErrorEstimateOrder();

  // The time is accumulated with a compensated summation, so that its rounding
  // error stays within a few ulps regardless of the number of steps. The end
  // time is considered as reached within that error, so that no further,
  // negligible step is done.
  CompensatedSum<double> time = getTime();

  double tolerance =
      4 * std::numeric_limits<double>::epsilon() * std::abs(endTime);

  while (endTime - time > tolerance) {
    // Compute the next values of the state variables.
    if (marco::runtime::simulation::getOptions().debug) {
      std::cerr << "[Runge-Kutta] Updating state variables" << std::endl;
    }

    // The step that is going to be tried, reduced in case of large errors.
    // The last step is shortened to end exactly at the end time.
    double remainingTime = endTime - time;
    bool isLastStep = remainingTime <= timeStep;
    double currentTimeStep = isLastStep ? remainingTime : timeStep;
    uint64_t iteration = 0;
    double error;

    do {
      RUNGEKUTTA_PROFILER_STATEVAR_START
      tryStep(currentTimeStep);
      RUNGEKUTTA_PROFILER_STATEVAR_STOP

      RUNGEKUTTA_PROFILER_ERROR_START
      error = estimateError();
      RUNGEKUTTA_PROFILER_ERROR_STOP

      if (error >= rungekutta::getOptions().tolerance) {
        currentTimeStep /= 2;
        timeStep = currentTimeStep;
        isLastStep = false;
      }
    } while (error >= rungekutta::getOptions().tolerance &&
             iteration++ < rungekutta::getOptions().maxIterations);

    if (error >= rungekutta::getOptions().tolerance &&
        iteration >= rungekutta::getOptions().maxIterations) {
      std::cerr << "Could not find an appropriate time step for adaptive "
                   "Runge-Kutta. Increase the maximum number of iterations or "
                   "the maximum tolerance.";

      return EXIT_FAILURE;
    }

    // Update the time.
    if (isLastStep) {
      time = endTime;
    } else {
      time += currentTimeStep;
    }

    setTime(time);

    RUNGEKUTTA_PROFILER_VARCOPY_START
    acceptStep();
    RUNGEKUTTA_PROFILER_VARCOPY_STOP

    if (errorOrder > 0 && currentTimeStep == timeStep &&
        timeStep < maxTimeStep &&
        error * std::pow(2, errorOrder + 1) <
            rungekutta::getOptions().tolerance / 2) {
      // Doubling the time step multiplies the local error by 2^(order + 1).
      // Try a bigger step if the predicted error is still small enough.
      timeStep = std::min(timeStep * 2, maxTimeStep);
    }

    // Move to the next step.
    if (marco::runtime::simulation::getOptions().debug) {
      std::cerr << "[Runge-Kutta] Updating time and non-state variables"
                << std::endl;
    }

    RUNGEKUTTA_PROFILER_NONSTATEVAR_START
    updateNonStateVariables();
    RUNGEKUTTA_PROFILER_NONSTATEVAR_STOP

    if (marco::runtime::simulation::getOptions().debug) {
      std::cerr << "[Runge-Kutta] Printing values" << std::endl;
    }

    // Print the values.
    getSimulation()->getPrinter()->printValues();
  }

  if (marco::runtime::simulation::getOptions().debug) {
    std::cerr << "[Runge-Kutta] Simulation finished" << std::endl;
  }

  return EXIT_SUCCESS;
}
} // namespace marco::runtime

namespace marco::runtime {
std::unique_ptr<Driver> getDriver(Simulation *simulation) {
  return std::make_unique<RungeKutta>(simulation);
}
} // namespace marco::runtime
