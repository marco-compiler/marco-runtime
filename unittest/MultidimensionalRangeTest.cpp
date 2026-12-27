#include "marco/Runtime/Modeling/MultidimensionalRange.h"
#include "gtest/gtest.h"

using namespace ::marco::runtime;

namespace {
// Check that the flat indices follow the order of the iterator, and that the
// conversions between flat and multidimensional indices are consistent.
void checkFlatIndices(const MultidimensionalRange &ranges) {
  uint64_t flatIndex = 0;

  for (auto it = MultidimensionalRangeIterator::begin(ranges),
            end = MultidimensionalRangeIterator::end(ranges);
       it != end; ++it) {
    std::vector<int64_t> expected(*it, *it + ranges.size());
    EXPECT_EQ(getFlatIndex(expected, ranges), flatIndex);

    std::vector<int64_t> actual;
    getIndicesFromFlatIndex(flatIndex, actual, ranges);
    EXPECT_EQ(actual, expected);

    ++flatIndex;
  }

  EXPECT_EQ(flatIndex, getFlatSize(ranges));
}
} // namespace

TEST(MultidimensionalRange, flatSize) {
  EXPECT_EQ(getFlatSize({}), 1);
  EXPECT_EQ(getFlatSize({Range(0, 5)}), 5);
  EXPECT_EQ(getFlatSize({Range(3, 5)}), 2);
  EXPECT_EQ(getFlatSize({Range(3, 5), Range(1, 4), Range(7, 8)}), 6);
}

TEST(MultidimensionalRange, lastDimensionIsTheFastestVarying) {
  MultidimensionalRange ranges{Range(1, 3), Range(2, 5)};
  std::vector<int64_t> indices;

  getIndicesFromFlatIndex(1, indices, ranges);
  EXPECT_EQ(indices, (std::vector<int64_t>{1, 3}));

  getIndicesFromFlatIndex(3, indices, ranges);
  EXPECT_EQ(indices, (std::vector<int64_t>{2, 2}));
}

TEST(MultidimensionalRange, flatIndices1D) {
  checkFlatIndices({Range(0, 7)});
  checkFlatIndices({Range(3, 7)});
}

TEST(MultidimensionalRange, flatIndices2D) {
  checkFlatIndices({Range(0, 3), Range(0, 4)});
  checkFlatIndices({Range(2, 5), Range(1, 5)});
}

TEST(MultidimensionalRange, flatIndices3D) {
  checkFlatIndices({Range(0, 3), Range(0, 4), Range(0, 2)});
  checkFlatIndices({Range(2, 5), Range(1, 5), Range(4, 6)});
}

TEST(MultidimensionalRange, flatIndicesWithSingletonDimensions) {
  checkFlatIndices({Range(2, 3), Range(1, 5), Range(4, 5)});
  checkFlatIndices({Range(2, 3), Range(1, 2), Range(4, 5)});
}
