/**
 * @file MortonTest.cpp
 */

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

#include "autopas/cells/ReferenceParticleCell.h"
#include "autopas/containers/linkedCells/SpatialBinGrid.h"
#include "autopas/particles/ParticleDefinitions.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/Morton.h"

using autopas::utils::mortonEncode3D;

TEST(MortonTest, encodesEightCornersOfUnitCube) {
  EXPECT_EQ(mortonEncode3D(0, 0, 0), 0u);
  EXPECT_EQ(mortonEncode3D(1, 0, 0), 1u);
  EXPECT_EQ(mortonEncode3D(0, 1, 0), 2u);
  EXPECT_EQ(mortonEncode3D(1, 1, 0), 3u);
  EXPECT_EQ(mortonEncode3D(0, 0, 1), 4u);
  EXPECT_EQ(mortonEncode3D(1, 0, 1), 5u);
  EXPECT_EQ(mortonEncode3D(0, 1, 1), 6u);
  EXPECT_EQ(mortonEncode3D(1, 1, 1), 7u);
}

TEST(MortonTest, interleavesBitsFromDifferentLevels) {
  // The second x bit contributes 8 and the first y bit contributes 2.
  EXPECT_EQ(mortonEncode3D(2, 1, 0), 10u);
}

TEST(MortonTest, encodesHighestCoordinateBitOnEachAxis) {
  constexpr auto highBit = 1u << 20;
  EXPECT_EQ(mortonEncode3D(highBit, 0, 0), 1ULL << 60);
  EXPECT_EQ(mortonEncode3D(0, highBit, 0), 1ULL << 61);
  EXPECT_EQ(mortonEncode3D(0, 0, highBit), 1ULL << 62);
}

namespace {
using autopas::SpatialBinGridMode;
using autopas::internal::SpatialBinGrid;
using autopas::utils::mortonBitsPerAxis;
using Bin = std::array<std::uint32_t, 3>;

struct TestCellBlock {
  using Cell = autopas::ReferenceParticleCell<autopas::ParticleBaseFP64>;
  std::vector<Cell> cells;
  // Two owned cells and one halo cell on either side of each axis. Cell lengths are (1, 1.25, 1).
  autopas::internal::CellBlock3D<Cell> block{cells, {-1., 2., 4.}, {1., 4.5, 6.}, 1.};
};
}  // namespace

TEST(MortonTest, mapsPositionsAtCoarseCellAndFineResolutions) {
  TestCellBlock geometry;
  const SpatialBinGrid coarse{geometry.block, -1, mortonBitsPerAxis};
  const SpatialBinGrid cellLevel{geometry.block, 0, mortonBitsPerAxis};
  const SpatialBinGrid fine{geometry.block, 1, mortonBitsPerAxis};
  const SpatialBinGrid finer{geometry.block, 2, mortonBitsPerAxis};
  const std::array<double, 3> first{-0.75, 2.5625, 4.75}, second{-0.5, 2.625, 4.25};

  EXPECT_EQ(coarse.getBinCoordinates({-1.25, 2.25, 4.25}), (Bin{0, 0, 0}));
  EXPECT_EQ(coarse.getBinCoordinates(first), (Bin{0, 0, 0}));
  EXPECT_EQ(coarse.getBinCoordinates({0.25, 2.25, 4.25}), (Bin{1, 0, 0}));
  EXPECT_EQ(cellLevel.getBinCoordinates(first), (Bin{1, 1, 1}));
  EXPECT_EQ(cellLevel.getBinCoordinates(second), (Bin{1, 1, 1}));
  EXPECT_EQ(fine.getBinCoordinates(first), (Bin{2, 2, 3}));
  EXPECT_EQ(fine.getBinCoordinates(second), (Bin{3, 3, 2}));
  EXPECT_EQ(finer.getBinCoordinates(first), (Bin{5, 5, 7}));
}

TEST(MortonTest, distinguishesOwnedAndHaloBinsAtDomainFaces) {
  TestCellBlock geometry;
  const SpatialBinGrid fine{geometry.block, 1, mortonBitsPerAxis};

  EXPECT_EQ(fine.getBinCoordinates({std::nextafter(-1., -2.), 2., 4.}), (Bin{1, 2, 2}));
  EXPECT_EQ(fine.getBinCoordinates({-1., 2., 4.}), (Bin{2, 2, 2}));
  EXPECT_EQ(fine.getBinCoordinates({std::nextafter(1., 0.), 2., 4.}), (Bin{5, 2, 2}));
  EXPECT_EQ(fine.getBinCoordinates({1., 2., 4.}), (Bin{6, 2, 2}));
}

TEST(MortonTest, checksResolutionAgainstTheHaloInclusiveGrid) {
  TestCellBlock geometry;
  // Four cells per axis including the halo. At level 19 there are exactly 2^21 bins per axis.
  const SpatialBinGrid finest{geometry.block, 19, mortonBitsPerAxis};
  const std::array<double, 3> lastPosition{std::nextafter(2., 1.), std::nextafter(5.75, 5.), std::nextafter(7., 6.)};
  EXPECT_EQ(finest.getBinCoordinates(lastPosition), (Bin{2097151, 2097151, 2097151}));
  EXPECT_THROW((SpatialBinGrid{geometry.block, 20, mortonBitsPerAxis}),
               autopas::utils::ExceptionHandler::AutoPasException);

  const SpatialBinGrid coarsest{geometry.block, std::numeric_limits<int>::min(), mortonBitsPerAxis};
  EXPECT_EQ(coarsest.getBinCoordinates(lastPosition), (Bin{0, 0, 0}));
}

TEST(MortonTest, domainBinSpansAnInteriorLinkedCellFace) {
  std::vector<TestCellBlock::Cell> cells;
  autopas::internal::CellBlock3D<TestCellBlock::Cell> block{cells, {0., 0., 0.}, {3., 3., 3.}, 1.};
  const SpatialBinGrid grid{block, 2, mortonBitsPerAxis, SpatialBinGridMode::domainRelative};

  // The halo box spans [-1, 4] on each axis. Bin 1 spans [0.25, 1.5), across the linked-cell face at x = 1.
  const std::array<double, 3> left{0.875, 2., 0.125}, right{1.125, 2., 0.125};
  ASSERT_NE(block.get3DIndexOfPosition(left)[0], block.get3DIndexOfPosition(right)[0]);
  EXPECT_EQ(grid.getBinCoordinates(left), (Bin{1, 2, 0}));
  EXPECT_EQ(grid.getBinCoordinates(right), (Bin{1, 2, 0}));
}

TEST(MortonTest, domainGridDistinguishesParticlesWithinTheHalo) {
  TestCellBlock geometry;
  const SpatialBinGrid grid{geometry.block, 3, mortonBitsPerAxis, SpatialBinGridMode::domainRelative};

  // The halo box spans [-2, 2] x [0.75, 5.75] x [3, 7]. The owned box starts at x = -1.
  EXPECT_EQ(grid.getBinCoordinates({-1.75, 3.25, 4.25}), (Bin{0, 4, 2}));
  EXPECT_EQ(grid.getBinCoordinates({-1.25, 3.25, 4.25}), (Bin{1, 4, 2}));
  EXPECT_EQ(grid.getBinCoordinates({1.75, 3.25, 4.25}), (Bin{7, 4, 2}));
  EXPECT_EQ(grid.getBinCoordinates(geometry.block.getHaloBoxMin()), (Bin{0, 0, 0}));
  EXPECT_EQ(grid.getBinCoordinates(geometry.block.getHaloBoxMax()), (Bin{7, 7, 7}));
}

TEST(MortonTest, domainLevelsUseTheFullMortonCoordinateRange) {
  TestCellBlock geometry;
  constexpr auto mode = SpatialBinGridMode::domainRelative;
  const SpatialBinGrid root{geometry.block, 0, mortonBitsPerAxis, mode};
  EXPECT_EQ(root.getBinCoordinates(geometry.block.getHaloBoxMax()), (Bin{0, 0, 0}));

  const SpatialBinGrid finest{geometry.block, 21, mortonBitsPerAxis, mode};
  EXPECT_EQ(finest.getBinCoordinates(geometry.block.getHaloBoxMax()), (Bin{2097151, 2097151, 2097151}));
  EXPECT_THROW((SpatialBinGrid{geometry.block, -1, mortonBitsPerAxis, mode}),
               autopas::utils::ExceptionHandler::AutoPasException);
  EXPECT_THROW((SpatialBinGrid{geometry.block, 22, mortonBitsPerAxis, mode}),
               autopas::utils::ExceptionHandler::AutoPasException);
}
