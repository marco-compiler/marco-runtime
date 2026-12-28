#include "marco/Runtime/Solvers/KINSOL/Instance.h"
#include "marco/Runtime/Solvers/KINSOL/Options.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cstdlib>
#include <vector>

using namespace ::marco::runtime::sundials;
using namespace ::marco::runtime::sundials::kinsol;

namespace {
// The functions given to KINSOL do not have a context argument, and therefore
// the data has to be stored globally.
std::vector<double> x;
double target = 0;

double getX(const uint64_t *indices) { return x[indices[0]]; }

void setX(double value, const uint64_t *indices) { x[indices[0]] = value; }

bool isDiagonal(const int64_t *equationIndices,
                const uint64_t *variableIndices) {
  return static_cast<uint64_t>(equationIndices[0]) == variableIndices[0];
}

void accessX(const int64_t *equationIndices, uint64_t *variableIndices) {
  variableIndices[0] = static_cast<uint64_t>(equationIndices[0]);
}

// 2 * x[i] = 2 * target
double linearResidual(const int64_t *indices) {
  return 2 * x[indices[0]] - 2 * target;
}

double linearJacobian(const int64_t *equationIndices,
                      const uint64_t *variableIndices, uint64_t,
                      const uint64_t *) {
  return isDiagonal(equationIndices, variableIndices) ? 2 : 0;
}

// x[i]^2 = target
double quadraticResidual(const int64_t *indices) {
  return x[indices[0]] * x[indices[0]] - target;
}

double quadraticJacobian(const int64_t *equationIndices,
                         const uint64_t *variableIndices, uint64_t,
                         const uint64_t *) {
  return isDiagonal(equationIndices, variableIndices)
             ? 2 * x[equationIndices[0]]
             : 0;
}

// x[i]^3 + x[i] = target
// The function is monotonic, and therefore the solution is unique.
double cubicResidual(const int64_t *indices) {
  double value = x[indices[0]];
  return value * value * value + value - target;
}

double cubicJacobian(const int64_t *equationIndices,
                     const uint64_t *variableIndices, uint64_t,
                     const uint64_t *) {
  double value = x[equationIndices[0]];
  return isDiagonal(equationIndices, variableIndices) ? 3 * value * value + 1
                                                      : 0;
}

class KINSOLTest : public ::testing::Test {
protected:
  void SetUp() override { getOptions() = Options(); }

  void TearDown() override { getOptions() = Options(); }

  void setUpSystem(KINSOLInstance &instance, uint64_t size, double initialGuess,
                   ResidualFunction residual, JacobianFunction jacobian) {
    x.assign(size, initialGuess);

    Variable variable = instance.addVariable(1, &size, getX, setX, "x");

    int64_t range[2] = {0, static_cast<int64_t>(size)};
    Equation equation = instance.addEquation(range, 1, "eq");

    instance.addVariableAccess(equation, variable, accessX);
    instance.setResidualFunction(equation, residual);
    instance.addJacobianFunction(equation, variable, jacobian, 0, nullptr);
  }

  void setUpLinearSystem(KINSOLInstance &instance, uint64_t size,
                         double initialGuess) {
    setUpSystem(instance, size, initialGuess, linearResidual, linearJacobian);
  }

  void setUpQuadraticSystem(KINSOLInstance &instance, uint64_t size,
                            double initialGuess) {
    setUpSystem(instance, size, initialGuess, quadraticResidual,
                quadraticJacobian);
  }

  void expectSolution(double expected, double tolerance) {
    auto [min, max] = std::minmax_element(x.begin(), x.end());
    EXPECT_NEAR(*min, expected, tolerance);
    EXPECT_NEAR(*max, expected, tolerance);
  }
};

TEST_F(KINSOLTest, initialGuessIsSolution) {
  KINSOLInstance instance;
  target = 3;
  setUpLinearSystem(instance, 4, 3);

  ASSERT_TRUE(instance.solve());
  expectSolution(3, 1e-6);
}

TEST_F(KINSOLTest, linearSystem) {
  KINSOLInstance instance;
  target = 3;
  setUpLinearSystem(instance, 4, 0);

  ASSERT_TRUE(instance.solve());
  expectSolution(3, 1e-6);
}

TEST_F(KINSOLTest, nonLinearSystem) {
  KINSOLInstance instance;
  target = 4;
  setUpQuadraticSystem(instance, 4, 1);

  ASSERT_TRUE(instance.solve());
  expectSolution(2, 1e-5);
}

// The norm of the solution grows with the number of variables, even if their
// values remain small.
TEST_F(KINSOLTest, zeroInitialGuessWithManyVariables) {
  KINSOLInstance instance;
  target = 300;
  setUpLinearSystem(instance, 5000, 0);

  ASSERT_TRUE(instance.solve());
  expectSolution(300, 1e-6);
}

TEST_F(KINSOLTest, zeroInitialGuessWithLargeSolution) {
  KINSOLInstance instance;
  target = 1e8;
  setUpLinearSystem(instance, 4, 0);

  ASSERT_TRUE(instance.solve());
  expectSolution(1e8, 1e-4);
}

TEST_F(KINSOLTest, nonLinearSystemWithLargeSolution) {
  KINSOLInstance instance;
  target = 1000100;
  setUpSystem(instance, 4, 0, cubicResidual, cubicJacobian);

  ASSERT_TRUE(instance.solve());
  expectSolution(100, 1e-6);
}

// The limit increased by a solve must not prevent the following ones from
// reaching their solutions.
TEST_F(KINSOLTest, consecutiveSolves) {
  KINSOLInstance instance;
  target = 1e8;
  setUpLinearSystem(instance, 4, 0);

  for (double value : {1e8, 0.0, 1e8, -5.0}) {
    target = value;
    ASSERT_TRUE(instance.solve());
    expectSolution(value, 1e-4);
  }
}

TEST_F(KINSOLTest, userDefinedMaxNewtonStepIsRespected) {
  getOptions().maxNewtonStep = 1;

  KINSOLInstance instance;
  target = 1000;
  setUpLinearSystem(instance, 1, 0);

  EXPECT_FALSE(instance.solve());
}

TEST_F(KINSOLTest, userDefinedMaxNewtonStep) {
  getOptions().maxNewtonStep = 1e9;

  KINSOLInstance instance;
  target = 1e8;
  setUpLinearSystem(instance, 1, 0);

  ASSERT_TRUE(instance.solve());
  expectSolution(1e8, 1e-4);
}

TEST_F(KINSOLTest, systemWithoutSolution) {
  KINSOLInstance instance;
  target = -1;
  setUpQuadraticSystem(instance, 1, 1);

  EXPECT_FALSE(instance.solve());
}

using KINSOLDeathTest = KINSOLTest;

// The simulation must not continue with wrong values, regardless of the
// assertions being enabled.
TEST_F(KINSOLDeathTest, failureTerminatesSimulation) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");

  EXPECT_EXIT(
      {
        auto *instance = new KINSOLInstance();
        target = -1;
        setUpQuadraticSystem(*instance, 1, 1);
        NAME_MANGLED(kinsolSolve, void, PTR(void))
        (static_cast<void *>(instance));
        std::exit(EXIT_SUCCESS);
      },
      ::testing::ExitedWithCode(EXIT_FAILURE),
      "can't solve the algebraic system");
}
} // namespace
