#include "marco/Runtime/Solvers/IDA/Instance.h"
#include "marco/Runtime/Solvers/IDA/Options.h"
#include "gtest/gtest.h"
#include <cmath>
#include <cstdlib>

using namespace ::marco::runtime::sundials;
using namespace ::marco::runtime::sundials::ida;

namespace {
// The functions given to IDA do not have a context argument, and therefore the
// data has to be stored globally.
double x = 0;
double derX = 0;

double getX(const uint64_t *) { return x; }
void setX(double value, const uint64_t *) { x = value; }
double getDerX(const uint64_t *) { return derX; }
void setDerX(double value, const uint64_t *) { derX = value; }

void accessX(const int64_t *, uint64_t *variableIndices) {
  variableIndices[0] = 0;
}

// der(x) = -x
double decayResidual(double, const int64_t *) { return derX + x; }

double decayJacobian(double, const int64_t *, const uint64_t *, double alpha,
                     uint64_t, const uint64_t *) {
  return alpha + 1;
}

// der(x) = x^2
// The solution is 1 / (1 - time), which is not defined at time 1.
double blowUpResidual(double, const int64_t *) { return derX - x * x; }

double blowUpJacobian(double, const int64_t *, const uint64_t *, double alpha,
                      uint64_t, const uint64_t *) {
  return alpha - 2 * x;
}

// x^2 = -1
double unsolvableResidual(double, const int64_t *) { return x * x + 1; }

double unsolvableJacobian(double, const int64_t *, const uint64_t *, double,
                          uint64_t, const uint64_t *) {
  return 2 * x;
}

class IDATest : public ::testing::Test {
protected:
  void SetUp() override {
    getOptions() = Options();
    getOptions().equidistantTimeGrid = true;
  }

  void TearDown() override { getOptions() = Options(); }

  void setUpSystem(IDAInstance &instance, double endTime, double timeStep,
                   ResidualFunction residual, JacobianFunction jacobian,
                   bool isState = true) {
    x = 1;
    derX = 0;

    instance.setStartTime(0);
    instance.setEndTime(endTime);
    instance.setTimeStep(timeStep);

    uint64_t size = 1;

    Variable variable =
        isState ? instance.addStateVariable(1, &size, getX, setX, getDerX,
                                            setDerX, "x")
                : instance.addAlgebraicVariable(1, &size, getX, setX, "x");

    int64_t range[2] = {0, 1};
    Equation equation = instance.addEquation(range, 1, "eq");

    instance.addVariableAccess(equation, variable, accessX);
    instance.setResidualFunction(equation, residual);

    // The Jacobian functions always have at least one seed.
    uint64_t seedSize = 1;
    instance.addJacobianFunction(equation, variable, jacobian, 1, &seedSize);
  }
};

TEST_F(IDATest, initialValues) {
  IDAInstance instance;
  setUpSystem(instance, 1, 0.5, decayResidual, decayJacobian);

  ASSERT_TRUE(instance.calcIC());
  EXPECT_NEAR(x, 1, 1e-6);
  EXPECT_NEAR(derX, -1, 1e-5);
}

TEST_F(IDATest, steps) {
  IDAInstance instance;
  setUpSystem(instance, 1, 0.5, decayResidual, decayJacobian);

  ASSERT_TRUE(instance.calcIC());

  for (double time : {0.5, 1.0}) {
    ASSERT_TRUE(instance.step());
    EXPECT_DOUBLE_EQ(instance.getCurrentTime(), time);
    EXPECT_NEAR(x, std::exp(-time), 1e-4);
  }
}

TEST_F(IDATest, initialValuesNotFound) {
  IDAInstance instance;
  setUpSystem(instance, 1, 0.5, unsolvableResidual, unsolvableJacobian, false);

  EXPECT_FALSE(instance.calcIC());
}

TEST_F(IDATest, solutionNotDefined) {
  IDAInstance instance;
  setUpSystem(instance, 2, 2, blowUpResidual, blowUpJacobian);

  ASSERT_TRUE(instance.calcIC());
  EXPECT_FALSE(instance.step());
  EXPECT_LT(instance.getCurrentTime(), 1.01);
}

TEST_F(IDATest, maxStepsExceeded) {
  getOptions().maxSteps = 2;

  IDAInstance instance;
  setUpSystem(instance, 1, 1, decayResidual, decayJacobian);

  ASSERT_TRUE(instance.calcIC());
  EXPECT_FALSE(instance.step());
}

using IDADeathTest = IDATest;

// The simulation must not continue with wrong values, regardless of the
// assertions being enabled.
TEST_F(IDADeathTest, initialValuesFailureTerminatesSimulation) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");

  EXPECT_EXIT(
      {
        auto *instance = new IDAInstance();
        setUpSystem(*instance, 1, 0.5, unsolvableResidual, unsolvableJacobian,
                    false);
        NAME_MANGLED(idaCalcIC, void, PTR(void))
        (static_cast<void *>(instance));
        std::exit(EXIT_SUCCESS);
      },
      ::testing::ExitedWithCode(EXIT_FAILURE),
      "can't compute the initial values");
}

TEST_F(IDADeathTest, stepFailureTerminatesSimulation) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");

  EXPECT_EXIT(
      {
        auto *instance = new IDAInstance();
        setUpSystem(*instance, 2, 2, blowUpResidual, blowUpJacobian);
        NAME_MANGLED(idaCalcIC, void, PTR(void))
        (static_cast<void *>(instance));
        NAME_MANGLED(idaStep, void, PTR(void))
        (static_cast<void *>(instance));
        std::exit(EXIT_SUCCESS);
      },
      ::testing::ExitedWithCode(EXIT_FAILURE), "IDA failed at time");
}
} // namespace
