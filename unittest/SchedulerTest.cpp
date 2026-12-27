#include "marco/Runtime/Simulation/Scheduler.h"
#include "marco/Runtime/Multithreading/Options.h"
#include "marco/Runtime/Simulation/Options.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <mutex>
#include <random>
#include <string>

using namespace ::marco::runtime;

namespace {
#ifdef THREADS_ENABLE
constexpr int64_t kNumOfThreads = 4;
#else
constexpr int64_t kNumOfThreads = 1;
#endif

// The maximum number of equations that can be tracked within a test.
constexpr size_t kMaxEquations = 4;

// The ranges received by an equation function for each of its calls.
using Calls = std::vector<MultidimensionalRange>;

// The equation functions do not have a context argument, and therefore the
// calls have to be recorded globally.
std::mutex callsMutex;
std::array<Calls, kMaxEquations> recordedCalls;
std::array<size_t, kMaxEquations> ranks;

template <size_t Id>
void recordCall(const int64_t *bounds) {
  std::lock_guard<std::mutex> lock(callsMutex);
  MultidimensionalRange ranges;

  for (size_t dim = 0; dim < ranks[Id]; ++dim) {
    ranges.emplace_back(bounds[dim * 2], bounds[dim * 2 + 1]);
  }

  recordedCalls[Id].push_back(std::move(ranges));
}

constexpr std::array<Scheduler::EquationFunction, kMaxEquations>
    equationFunctions = {recordCall<0>, recordCall<1>, recordCall<2>,
                         recordCall<3>};

void ignoreCall(const int64_t *) {}

std::string toString(const MultidimensionalRange &ranges) {
  std::string result;

  for (const Range &range : ranges) {
    result += "[" + std::to_string(range.begin) + ", " +
              std::to_string(range.end) + ")";
  }

  return result;
}

std::vector<int64_t> getBounds(const MultidimensionalRange &ranges) {
  std::vector<int64_t> result;

  for (const Range &range : ranges) {
    result.push_back(range.begin);
    result.push_back(range.end);
  }

  return result;
}

// Check that each index is visited exactly the expected number of times, and
// that no index outside the iteration space is visited.
testing::AssertionResult visitsAllIndices(const Calls &calls,
                                          const MultidimensionalRange &ranges,
                                          int64_t expectedVisits = 1) {
  std::vector<int64_t> visits(getFlatSize(ranges), 0);

  for (const MultidimensionalRange &call : calls) {
    for (size_t dim = 0; dim < ranges.size(); ++dim) {
      if (call[dim].begin >= call[dim].end) {
        return testing::AssertionFailure()
               << "empty partition " << toString(call) << " of "
               << toString(ranges);
      }

      if (call[dim].begin < ranges[dim].begin ||
          call[dim].end > ranges[dim].end) {
        return testing::AssertionFailure() << "partition " << toString(call)
                                           << " exceeds " << toString(ranges);
      }
    }

    for (auto it = MultidimensionalRangeIterator::begin(call),
              end = MultidimensionalRangeIterator::end(call);
         it != end; ++it) {
      ++visits[getFlatIndex({*it, *it + ranges.size()}, ranges)];
    }
  }

  for (size_t i = 0; i < visits.size(); ++i) {
    if (visits[i] != expectedVisits) {
      std::vector<int64_t> indices;
      getIndicesFromFlatIndex(i, indices, ranges);
      std::string position;

      for (int64_t index : indices) {
        position += "[" + std::to_string(index) + "]";
      }

      return testing::AssertionFailure()
             << "index " << position << " of " << toString(ranges)
             << " visited " << visits[i] << " times instead of "
             << expectedVisits;
    }
  }

  return testing::AssertionSuccess();
}

class SchedulerTest : public testing::Test {
protected:
  static void SetUpTestSuite() {
#ifdef THREADS_ENABLE
    // The thread pool is shared by all the schedulers and is created only
    // once, so the number of threads must be the same for all the tests.
    multithreading::multithreadingOptions().enableMultithreading = true;
    multithreading::multithreadingOptions().numOfThreads = kNumOfThreads;
#endif
  }

  void SetUp() override {
    originalOptions = simulation::getOptions();
    simulation::getOptions().schedulerPolicy = SchedulerPolicy::Multithreaded;
    clearCalls();
  }

  void TearDown() override { simulation::getOptions() = originalOptions; }

  static void clearCalls() {
    for (Calls &calls : recordedCalls) {
      calls.clear();
    }
  }

  // Add an equation whose calls are recorded with the given identifier.
  static void addEquation(Scheduler &scheduler, size_t id,
                          const MultidimensionalRange &ranges,
                          bool independentIndices) {
    ranks[id] = ranges.size();
    std::vector<int64_t> bounds = getBounds(ranges);

    scheduler.addEquation(equationFunctions[id], ranges.size(), bounds.data(),
                          independentIndices);
  }

  // Run an equation with independent indices, enforcing the maximum number of
  // scalar equations within each group. This allows to test all the positions
  // at which an iteration space can be split.
  static const Calls &runWithGroupSize(const MultidimensionalRange &ranges,
                                       int64_t groupSize) {
    clearCalls();

    // The size of the groups is the number of scalar equations divided by the
    // number of partitions. Reach the wanted value by means of an additional
    // equation, placed last to not influence the partitioning of the first.
    auto flatSize = static_cast<int64_t>(getFlatSize(ranges));
    int64_t groupsSize = kNumOfThreads * groupSize;
    int64_t factor = (flatSize + groupsSize - 1) / groupsSize;
    simulation::getOptions().equationsPartitioningFactor = factor;

    Scheduler scheduler;
    addEquation(scheduler, 0, ranges, true);

    if (int64_t fillerSize = groupsSize * factor - flatSize; fillerSize != 0) {
      std::array<int64_t, 2> fillerBounds = {0, fillerSize};
      scheduler.addEquation(ignoreCall, 1, fillerBounds.data(), false);
    }

    scheduler.run();
    return recordedCalls[0];
  }

  // Check the partitioning for all the possible sizes of the groups.
  static void checkAllGroupSizes(const MultidimensionalRange &ranges) {
    auto flatSize = static_cast<int64_t>(getFlatSize(ranges));

    for (int64_t groupSize = 1; groupSize <= flatSize; ++groupSize) {
      ASSERT_TRUE(visitsAllIndices(runWithGroupSize(ranges, groupSize), ranges))
          << "with groups of size " << groupSize;
    }
  }

  // Check all the iteration spaces of a given rank, whose dimensions start
  // from any value up to 'maxBegin' and have any size up to 'maxSize'.
  static void checkAllRanges(size_t rank, int64_t maxBegin, int64_t maxSize,
                             MultidimensionalRange ranges = {}) {
    if (ranges.size() == rank) {
      checkAllGroupSizes(ranges);
      return;
    }

    for (int64_t begin = 0; begin <= maxBegin; ++begin) {
      for (int64_t size = 1; size <= maxSize; ++size) {
        ranges.emplace_back(begin, begin + size);
        checkAllRanges(rank, maxBegin, maxSize, ranges);
        ranges.pop_back();

        if (HasFatalFailure()) {
          return;
        }
      }
    }
  }

private:
  simulation::Options originalOptions;
};
} // namespace

//===---------------------------------------------------------------------===//
// Single equation with independent indices
//===---------------------------------------------------------------------===//

TEST_F(SchedulerTest, exactPartitions1D) {
  MultidimensionalRange ranges{Range(3, 13)};
  Calls calls = runWithGroupSize(ranges, 4);
  std::sort(calls.begin(), calls.end());

  ASSERT_EQ(calls.size(), 3);
  EXPECT_EQ(getBounds(calls[0]), (std::vector<int64_t>{3, 7}));
  EXPECT_EQ(getBounds(calls[1]), (std::vector<int64_t>{7, 11}));
  EXPECT_EQ(getBounds(calls[2]), (std::vector<int64_t>{11, 13}));
}

TEST_F(SchedulerTest, scalarPartitions) {
  MultidimensionalRange ranges{Range(1, 4), Range(2, 4), Range(3, 5)};
  const Calls &calls = runWithGroupSize(ranges, 1);

  EXPECT_EQ(calls.size(), 12);
  EXPECT_TRUE(visitsAllIndices(calls, ranges));
}

TEST_F(SchedulerTest, singleScalarEquation) {
  checkAllGroupSizes({Range(0, 1)});
  checkAllGroupSizes({Range(5, 6)});
  checkAllGroupSizes({Range(5, 6), Range(0, 1), Range(3, 4)});
}

TEST_F(SchedulerTest, zeroBasedRanges) {
  checkAllGroupSizes({Range(0, 10)});
  checkAllGroupSizes({Range(0, 4), Range(0, 5)});
  checkAllGroupSizes({Range(0, 4), Range(0, 3), Range(0, 5)});
  checkAllGroupSizes({Range(0, 3), Range(0, 2), Range(0, 4), Range(0, 3)});
}

TEST_F(SchedulerTest, offsetInFirstDimension) {
  checkAllGroupSizes({Range(2, 12)});
  checkAllGroupSizes({Range(2, 6), Range(0, 5)});
  checkAllGroupSizes({Range(2, 6), Range(0, 3), Range(0, 5)});
}

TEST_F(SchedulerTest, offsetInMiddleDimension) {
  checkAllGroupSizes({Range(0, 4), Range(1, 4), Range(0, 5)});
  checkAllGroupSizes({Range(0, 3), Range(2, 4), Range(1, 4), Range(0, 3)});
}

TEST_F(SchedulerTest, offsetInLastDimension) {
  checkAllGroupSizes({Range(0, 4), Range(1, 6)});
  checkAllGroupSizes({Range(0, 4), Range(0, 4), Range(1, 4)});
  checkAllGroupSizes({Range(0, 3), Range(0, 2), Range(0, 4), Range(2, 5)});
}

TEST_F(SchedulerTest, offsetInAllDimensions) {
  checkAllGroupSizes({Range(3, 7), Range(1, 6)});
  checkAllGroupSizes({Range(3, 7), Range(1, 4), Range(2, 7)});
  checkAllGroupSizes({Range(3, 6), Range(1, 3), Range(2, 6), Range(5, 8)});
}

TEST_F(SchedulerTest, offsetGreaterThanSize) {
  checkAllGroupSizes({Range(100, 104), Range(1000, 1003), Range(50, 55)});
}

TEST_F(SchedulerTest, singletonDimensions) {
  checkAllGroupSizes({Range(2, 3), Range(1, 6)});
  checkAllGroupSizes({Range(1, 6), Range(2, 3)});
  checkAllGroupSizes({Range(1, 4), Range(2, 3), Range(1, 6)});
  checkAllGroupSizes({Range(2, 3), Range(1, 4), Range(1, 6)});
  checkAllGroupSizes({Range(1, 4), Range(2, 3), Range(4, 5), Range(1, 6)});
}

TEST_F(SchedulerTest, exhaustive1D) { checkAllRanges(1, 3, 12); }

TEST_F(SchedulerTest, exhaustive2D) { checkAllRanges(2, 2, 5); }

TEST_F(SchedulerTest, exhaustive3D) { checkAllRanges(3, 1, 3); }

TEST_F(SchedulerTest, exhaustive4D) { checkAllRanges(4, 1, 2); }

TEST_F(SchedulerTest, randomRanges) {
  // The seed is fixed in order to have reproducible results.
  std::mt19937 generator(0);

  auto getRandom = [&](int64_t min, int64_t max) {
    return min + static_cast<int64_t>(generator() % (max - min + 1));
  };

  for (size_t i = 0; i < 200; ++i) {
    MultidimensionalRange ranges;

    for (int64_t dim = 0, rank = getRandom(1, 5); dim < rank; ++dim) {
      int64_t begin = getRandom(0, 20);
      ranges.emplace_back(begin, begin + getRandom(1, 7));
    }

    auto flatSize = static_cast<int64_t>(getFlatSize(ranges));
    int64_t groupSize = getRandom(1, flatSize);

    ASSERT_TRUE(visitsAllIndices(runWithGroupSize(ranges, groupSize), ranges))
        << "with groups of size " << groupSize;
  }
}

//===---------------------------------------------------------------------===//
// Equations with dependent indices
//===---------------------------------------------------------------------===//

TEST_F(SchedulerTest, dependentIndicesAreNotPartitioned) {
  MultidimensionalRange ranges{Range(1, 5), Range(2, 8)};

  for (int64_t factor : {1, 2, 10, 100}) {
    clearCalls();
    simulation::getOptions().equationsPartitioningFactor = factor;

    Scheduler scheduler;
    addEquation(scheduler, 0, ranges, false);
    scheduler.run();

    ASSERT_EQ(recordedCalls[0].size(), 1);
    EXPECT_EQ(getBounds(recordedCalls[0][0]), getBounds(ranges));
  }
}

//===---------------------------------------------------------------------===//
// Multiple equations
//===---------------------------------------------------------------------===//

TEST_F(SchedulerTest, multipleIndependentEquations) {
  // Adjacent iteration spaces, as obtained from equations that handle the
  // boundaries of an array separately from its internal elements.
  std::array<MultidimensionalRange, 3> ranges = {
      MultidimensionalRange{Range(0, 4), Range(0, 4), Range(0, 1)},
      MultidimensionalRange{Range(0, 4), Range(0, 4), Range(1, 4)},
      MultidimensionalRange{Range(0, 4), Range(0, 4), Range(4, 5)}};

  for (int64_t factor = 1; factor <= 25; ++factor) {
    clearCalls();
    simulation::getOptions().equationsPartitioningFactor = factor;
    Scheduler scheduler;

    for (size_t i = 0; i < ranges.size(); ++i) {
      addEquation(scheduler, i, ranges[i], true);
    }

    scheduler.run();

    for (size_t i = 0; i < ranges.size(); ++i) {
      EXPECT_TRUE(visitsAllIndices(recordedCalls[i], ranges[i]))
          << "equation " << i << " with partitioning factor " << factor;
    }
  }
}

TEST_F(SchedulerTest, mixedEquations) {
  std::array<MultidimensionalRange, 4> ranges = {
      MultidimensionalRange{Range(2, 5)},
      MultidimensionalRange{Range(1, 4), Range(3, 8)},
      MultidimensionalRange{Range(1, 3), Range(1, 3)},
      MultidimensionalRange{Range(1, 3), Range(2, 4), Range(1, 6)}};

  // Consider all the combinations of dependent and independent indices.
  for (unsigned int mask = 0; mask < (1U << ranges.size()); ++mask) {
    for (int64_t factor = 1; factor <= 12; ++factor) {
      clearCalls();
      simulation::getOptions().equationsPartitioningFactor = factor;
      Scheduler scheduler;

      for (size_t i = 0; i < ranges.size(); ++i) {
        addEquation(scheduler, i, ranges[i], (mask >> i) & 1U);
      }

      scheduler.run();

      for (size_t i = 0; i < ranges.size(); ++i) {
        EXPECT_TRUE(visitsAllIndices(recordedCalls[i], ranges[i]))
            << "equation " << i << " with independence mask " << mask
            << " and partitioning factor " << factor;

        if (!((mask >> i) & 1U)) {
          EXPECT_EQ(recordedCalls[i].size(), 1);
        }
      }
    }
  }
}

TEST_F(SchedulerTest, noEquations) {
  Scheduler scheduler;
  scheduler.run();
  EXPECT_TRUE(recordedCalls[0].empty());
}

//===---------------------------------------------------------------------===//
// Execution policies
//===---------------------------------------------------------------------===//

TEST_F(SchedulerTest, sequentialPolicyDoesNotPartition) {
  simulation::getOptions().schedulerPolicy = SchedulerPolicy::Sequential;
  MultidimensionalRange ranges{Range(1, 5), Range(2, 8)};

  Scheduler scheduler;
  addEquation(scheduler, 0, ranges, true);
  scheduler.run();

  ASSERT_EQ(recordedCalls[0].size(), 1);
  EXPECT_EQ(getBounds(recordedCalls[0][0]), getBounds(ranges));
}

TEST_F(SchedulerTest, repeatedMultithreadedRuns) {
  MultidimensionalRange ranges{Range(1, 5), Range(2, 5), Range(3, 7)};
  simulation::getOptions().equationsPartitioningFactor = 3;

  Scheduler scheduler;
  addEquation(scheduler, 0, ranges, true);

  for (int64_t run = 1; run <= 50; ++run) {
    scheduler.run();
    ASSERT_TRUE(visitsAllIndices(recordedCalls[0], ranges, run));
  }
}

TEST_F(SchedulerTest, calibration) {
  // The first runs are sequential, the following ones are multithreaded, and
  // the last ones follow the policy that turned out to be the fastest.
  simulation::getOptions().schedulerPolicy = std::nullopt;
  simulation::getOptions().schedulerCalibrationRuns = 3;
  simulation::getOptions().equationsPartitioningFactor = 3;
  MultidimensionalRange ranges{Range(1, 5), Range(2, 5), Range(3, 7)};

  Scheduler scheduler;
  addEquation(scheduler, 0, ranges, true);

  for (int64_t run = 0; run < 10; ++run) {
    clearCalls();
    scheduler.run();

    ASSERT_TRUE(visitsAllIndices(recordedCalls[0], ranges)) << "run " << run;

    if (run < 3) {
      EXPECT_EQ(recordedCalls[0].size(), 1) << "run " << run;
    } else if (run < 6) {
      EXPECT_GT(recordedCalls[0].size(), 1) << "run " << run;
    }
  }
}

//===---------------------------------------------------------------------===//
// Exported functions
//===---------------------------------------------------------------------===//

TEST_F(SchedulerTest, exportedFunctions) {
  MultidimensionalRange ranges{Range(0, 4), Range(1, 4)};
  std::vector<int64_t> bounds = getBounds(ranges);
  ranks[0] = ranges.size();

  void *scheduler = NAME_MANGLED(schedulerCreate, PTR(void))();
  ASSERT_NE(scheduler, nullptr);

  NAME_MANGLED(schedulerAddEquation, void, PTR(void), PTR(void), uint64_t,
               PTR(int64_t), bool)
  (scheduler, reinterpret_cast<void *>(equationFunctions[0]), ranges.size(),
   bounds.data(), true);

  NAME_MANGLED(schedulerRun, void, PTR(void))(scheduler);
  NAME_MANGLED(schedulerDestroy, void, PTR(void))(scheduler);

  EXPECT_TRUE(visitsAllIndices(recordedCalls[0], ranges));
}
