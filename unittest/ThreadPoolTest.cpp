#include "marco/Runtime/Multithreading/ThreadPool.h"
#include "gtest/gtest.h"
#include <atomic>
#include <cstdlib>

using namespace ::marco::runtime;

TEST(ThreadPool, waitForAllJobs) {
  std::atomic_int completed = 0;

  for (int i = 0; i < 1000; ++i) {
    ThreadPool::getInstance().async([&]() { ++completed; });
  }

  ThreadPool::getInstance().wait();
  EXPECT_EQ(completed, 1000);
}

TEST(ThreadPool, waitWithoutJobs) { ThreadPool::getInstance().wait(); }

TEST(ThreadPool, consecutiveUsages) {
  std::atomic_int completed = 0;

  for (int i = 0; i < 100; ++i) {
    ThreadPool::getInstance().async([&]() { ++completed; });
    ThreadPool::getInstance().wait();
    ASSERT_EQ(completed, i + 1);
  }
}

#ifdef THREADS_ENABLE
TEST(ThreadPoolDeathTest, terminationFromJob) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");

  EXPECT_EXIT(
      {
        ThreadPool::getInstance().async([]() { std::exit(EXIT_FAILURE); });
        ThreadPool::getInstance().wait();
      },
      ::testing::ExitedWithCode(EXIT_FAILURE), "");
}

#ifndef NDEBUG
TEST(ThreadPoolDeathTest, nestedWait) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");

  EXPECT_DEATH(
      {
        ThreadPool::getInstance().async(
            []() { ThreadPool::getInstance().wait(); });

        ThreadPool::getInstance().wait();
      },
      "The jobs can't wait");
}
#endif // NDEBUG
#endif // THREADS_ENABLE
