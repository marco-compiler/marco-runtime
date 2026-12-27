#include "marco/Runtime/Simulation/FailureHandler.h"
#include "gtest/gtest.h"
#include <cstdlib>
#include <iostream>
#include <thread>

using namespace ::marco::runtime;

namespace {
FailureHandler::Action print(const char *text) {
  return [text]() { std::cerr << text << std::endl; };
}

class FailureHandlerDeathTest : public ::testing::Test {
protected:
  void SetUp() override { GTEST_FLAG_SET(death_test_style, "threadsafe"); }
};

TEST_F(FailureHandlerDeathTest, noActions) {
  EXPECT_EXIT(FailureHandler::getInstance().fail("reason"),
              ::testing::ExitedWithCode(EXIT_FAILURE),
              "^Simulation terminated: reason\n$");
}

TEST_F(FailureHandlerDeathTest, actionsAreExecutedInReverseOrder) {
  EXPECT_EXIT(
      {
        FailureHandler::ScopedAction first(print("first"));
        FailureHandler::ScopedAction second(print("second"));
        FailureHandler::getInstance().fail("reason");
      },
      ::testing::ExitedWithCode(EXIT_FAILURE),
      "^Simulation terminated: reason\nsecond\nfirst\n$");
}

TEST_F(FailureHandlerDeathTest, actionsOutOfScopeAreNotExecuted) {
  EXPECT_EXIT(
      {
        FailureHandler::ScopedAction first(print("first"));

        {
          FailureHandler::ScopedAction second(print("second"));
        }

        FailureHandler::getInstance().fail("reason");
      },
      ::testing::ExitedWithCode(EXIT_FAILURE),
      "^Simulation terminated: reason\nfirst\n$");
}

TEST_F(FailureHandlerDeathTest, actionsAreNotExecutedWithoutFailures) {
  EXPECT_EXIT(
      {
        FailureHandler::ScopedAction action(print("action"));
        std::exit(EXIT_SUCCESS);
      },
      ::testing::ExitedWithCode(EXIT_SUCCESS), "^$");
}

TEST_F(FailureHandlerDeathTest, failingAction) {
  EXPECT_EXIT(
      {
        FailureHandler::ScopedAction first(print("first"));

        FailureHandler::ScopedAction second(
            []() { FailureHandler::getInstance().fail("nested"); });

        FailureHandler::getInstance().fail("reason");
      },
      ::testing::ExitedWithCode(EXIT_FAILURE),
      "^Simulation terminated: reason\nSimulation terminated: "
      "nested\nfirst\n$");
}

TEST_F(FailureHandlerDeathTest, failureInAnotherThread) {
  EXPECT_EXIT(
      {
        FailureHandler::ScopedAction action(print("action"));

        std::thread thread(
            []() { FailureHandler::getInstance().fail("reason"); });

        thread.join();
      },
      ::testing::ExitedWithCode(EXIT_FAILURE),
      "^Simulation terminated: reason\naction\n$");
}
} // namespace
