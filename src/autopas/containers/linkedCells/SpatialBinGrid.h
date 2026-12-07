/**
 * @file SpatialBinGrid.h
 */

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>

#include "autopas/containers/CellBlock3D.h"
#include "autopas/utils/ExceptionHandler.h"

namespace autopas::internal {

/**
 * Map positions to integer bin coordinates relative to the linked-cell grid, including its halo.
 * The bins are implicit. Construct a new grid if the cell block is resized.
 * @tparam ParticleCell Type of cell in the underlying block.
 */
template <class ParticleCell>
class SpatialBinGrid {
 public:
  /**
   * @param cellBlock Linked cells that supply the origin, cell lengths and boundary conventions.
   * @param level Zero uses cell indices. Each step up halves bin lengths. Each step down doubles them.
   * @param coordinateBits Number of bits the curve encoder accepts per coordinate (up to 32).
   */
  SpatialBinGrid(const CellBlock3D<ParticleCell> &cellBlock, int level, unsigned int coordinateBits)
      : _cellBlock(cellBlock), _level(level) {
    const auto &dimensions = cellBlock.getCellsPerDimensionWithHalo();
    const auto largestAxis = *std::max_element(dimensions.begin(), dimensions.end());
    const int cellIndexBits = static_cast<int>(std::bit_width(largestAxis - 1));
    // Each refinement adds one coordinate bit. Check before shifting or narrowing any indices.
    if (coordinateBits > std::numeric_limits<std::uint32_t>::digits or
        level > static_cast<int>(coordinateBits) - cellIndexBits) {
      utils::ExceptionHandler::exception(
          "SpatialBinGrid: level {} for an axis of {} cells exceeds the supported "
          "coordinate range ({} bits requested, up to 32 supported).",
          level, largestAxis, coordinateBits);
      _level = singleBinLevel;  // A returning exception handler leaves a usable single bin.
    }
  }

  /**
   * @param position Particle position in the local coordinate system, including halo positions.
   * @return Integer bin coordinates, counted from the lower halo corner.
   */
  [[nodiscard]] std::array<std::uint32_t, 3> getBinCoordinates(const std::array<double, 3> &position) const {
    if (_level <= singleBinLevel) return {};
    const auto cell = _cellBlock.get3DIndexOfPosition(position);
    std::array<std::uint32_t, 3> bin{};
    if (_level <= 0) {
      for (std::size_t d = 0; d < 3; ++d) {
        bin[d] = static_cast<std::uint32_t>(cell[d] >> -_level);
      }
    } else {
      const auto lower = _cellBlock.getCellBoundingBox(cell).first;
      const auto &cellLength = _cellBlock.getCellLength();
      const auto binsPerCell = std::uint64_t{1} << _level;
      for (std::size_t d = 0; d < 3; ++d) {
        const double offset = (position[d] - lower[d]) / cellLength[d] * static_cast<double>(binsPerCell);
        // Keep roundoff at a face within the cell selected by CellBlock3D.
        const auto subcell = static_cast<std::uint32_t>(std::clamp(offset, 0., static_cast<double>(binsPerCell - 1)));
        bin[d] = static_cast<std::uint32_t>(cell[d] * binsPerCell + subcell);
      }
    }
    return bin;
  }

 private:
  // Grouping an entire index word (or more) maps every possible cell index to zero.
  static constexpr int singleBinLevel = -std::numeric_limits<std::size_t>::digits;
  const CellBlock3D<ParticleCell> &_cellBlock;
  int _level;
};

}  // namespace autopas::internal
