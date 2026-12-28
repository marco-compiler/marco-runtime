#include "marco/Runtime/Drivers/Driver.h"
#include "marco/Runtime/Printers/Printer.h"
#include "marco/Runtime/Simulation/FailureHandler.h"
#include "marco/Runtime/Simulation/Runtime.h"
#include "gtest/gtest.h"
#include <cstdlib>
#include <iostream>

using namespace ::marco::runtime;

namespace {
bool failDuringSimulation = false;
double currentTime = 0;

#ifdef CLI_ENABLE
class EmptyCategory : public cli::Category {
public:
  std::string getTitle() const override { return "Test"; }
  void printCommandLineOptions(std::ostream &) const override {}
  void parseCommandLineOptions(const argh::parser &) const override {}
};
#endif // CLI_ENABLE

/// A driver performing one step, and then optionally terminating the program as
/// done by the solvers in case of failure.
class TestDriver : public Driver {
public:
  using Driver::Driver;

#ifdef CLI_ENABLE
  std::unique_ptr<cli::Category> getCLIOptions() override {
    return std::make_unique<EmptyCategory>();
  }
#endif // CLI_ENABLE

  int run() override {
    getSimulation()->getPrinter()->printValues();

    if (failDuringSimulation) {
      FailureHandler::getInstance().fail("test");
    }

    return EXIT_SUCCESS;
  }
};

/// A printer writing the number of received lines only when the simulation
/// ends.
class TestPrinter : public Printer {
public:
  using Printer::Printer;

#ifdef CLI_ENABLE
  std::unique_ptr<cli::Category> getCLIOptions() override {
    return std::make_unique<EmptyCategory>();
  }
#endif // CLI_ENABLE

  void simulationBegin() override {}

  void printValues() override { ++lines; }

  void simulationEnd() override {
    std::cerr << "Lines: " << lines << std::endl;
  }

private:
  int lines{0};
};

int runTestSimulation() {
  char name[] = "test";
  char *argv[] = {name, nullptr};
  return runSimulation(1, argv);
}
} // namespace

namespace marco::runtime {
std::unique_ptr<Driver> getDriver(Simulation *simulation) {
  return std::make_unique<TestDriver>(simulation);
}

std::unique_ptr<Printer> getPrinter(Simulation *simulation) {
  return std::make_unique<TestPrinter>(simulation);
}
} // namespace marco::runtime

// Functions of a model without variables.
extern "C" {
bool hasExperimentStartTime() { return false; }
bool hasExperimentEndTime() { return false; }
double getExperimentStartTime() { return 0; }
double getExperimentEndTime() { return 0; }
double getTime() { return currentTime; }
void setTime(double time) { currentTime = time; }

char *getModelName() {
  static char name[] = "Test";
  return name;
}

int64_t getNumOfVariables() { return 0; }
char *getVariableName(int64_t) { return nullptr; }
int64_t getVariableRank(int64_t) { return 0; }
bool isPrintable(int64_t) { return false; }
int64_t getVariableNumOfPrintableRanges(int64_t) { return 0; }
int64_t getVariablePrintableRangeBegin(int64_t, int64_t, int64_t) { return 0; }
int64_t getVariablePrintableRangeEnd(int64_t, int64_t, int64_t) { return 0; }
double getVariableValue(int64_t, const int64_t *) { return 0; }
int64_t getDerivative(int64_t) { return -1; }
void init() {}
void deinit() {}
void icModelBegin() {}
void icModelEnd() {}
void solveICModel() {}
void dynamicModelBegin() {}
void dynamicModelEnd() {}
}

namespace {
TEST(SimulationDeathTest, valuesArePrintedOnce) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");

  EXPECT_EXIT(
      {
        failDuringSimulation = false;
        std::exit(runTestSimulation());
      },
      ::testing::ExitedWithCode(EXIT_SUCCESS), "^Lines: 2\n$");
}

TEST(SimulationDeathTest, valuesArePrintedInCaseOfFailure) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");

  EXPECT_EXIT(
      {
        failDuringSimulation = true;
        std::exit(runTestSimulation());
      },
      ::testing::ExitedWithCode(EXIT_FAILURE),
      "^Simulation terminated: test\nLines: 2\n$");
}
} // namespace
