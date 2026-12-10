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

namespace autopas {

/** Geometry subdivided to obtain integer bin coordinates. */
enum class SpatialBinGridMode {
  cellRelative,   ///< Level zero uses one bin per linked cell.
  domainRelative  ///< Level zero uses one bin for the entire local box including its halos.
};

namespace internal {

/**
 * Map positions to integer bin coordinates relative to the linked cells or the entire halo-inclusive box.
 * The bins are implicit. Construct a new grid if the cell block is resized.
 * @tparam ParticleCell Type of cell in the underlying block.
 */
template <class ParticleCell>
class SpatialBinGrid {
 public:
  /**
   * @param cellBlock Linked cells that supply the origin, cell lengths and boundary conventions.
   * @param level Each step up from zero halves bin lengths. Cell-relative levels may also be negative to group cells.
   * @param coordinateBits Number of bits the curve encoder accepts per coordinate (up to 32).
   * @param mode Selects the geometry at level zero.
   */
  SpatialBinGrid(const CellBlock3D<ParticleCell> &cellBlock, int level, unsigned int coordinateBits,
                 SpatialBinGridMode mode = SpatialBinGridMode::cellRelative)
      : _cellBlock(cellBlock), _level(level), _mode(mode) {
    const auto &dimensions = cellBlock.getCellsPerDimensionWithHalo();
    const auto baseBins = mode == SpatialBinGridMode::domainRelative
                              ? std::size_t{1}
                              : *std::max_element(dimensions.begin(), dimensions.end());
    const int baseIndexBits = static_cast<int>(std::bit_width(baseBins - 1));
    // Each refinement adds one coordinate bit. Check before shifting or narrowing any indices.
    if (coordinateBits > std::numeric_limits<std::uint32_t>::digits or
        level > static_cast<int>(coordinateBits) - baseIndexBits or
        (mode == SpatialBinGridMode::domainRelative and level < 0)) {
      utils::ExceptionHandler::exception(
          "SpatialBinGrid: invalid level {} for {} bins on the longest axis at level zero and {} coordinate bits "
          "(up to 32 bits supported, domain-relative levels must be nonnegative).",
          level, baseBins, coordinateBits);
      _level = singleBinLevel;  // A returning exception handler leaves a usable single bin.
      return;
    }

    if (mode == SpatialBinGridMode::domainRelative) {
      const auto &lower = cellBlock.getHaloBoxMin();
      const auto &upper = cellBlock.getHaloBoxMax();
      const auto binsPerAxis = std::uint64_t{1} << level;
      for (std::size_t d = 0; d < 3; ++d) {
        _domainBinsPerUnitLength[d] = static_cast<double>(binsPerAxis) / (upper[d] - lower[d]);
      }
    }
  }

  /**
   * @param position Particle position in the local coordinate system, including halo positions.
   * @return Integer bin coordinates, counted from the lower halo corner.
   */
  [[nodiscard]] std::array<std::uint32_t, 3> getBinCoordinates(const std::array<double, 3> &position) const {
    if (_level <= singleBinLevel) return {};
    if (_mode == SpatialBinGridMode::domainRelative) return getBinCoordinatesDomainBased(position);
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
  /** Map the position directly into the halo-inclusive box, with 2^level bins along each axis. */
  [[nodiscard]] std::array<std::uint32_t, 3> getBinCoordinatesDomainBased(const std::array<double, 3> &position) const {
    const auto &lower = _cellBlock.getHaloBoxMin();
    const auto lastBin = static_cast<double>((std::uint64_t{1} << _level) - 1);
    std::array<std::uint32_t, 3> bin{};
    for (std::size_t d = 0; d < 3; ++d) {
      const double offsetInBins = (position[d] - lower[d]) * _domainBinsPerUnitLength[d];
      // Clamping before the cast also maps the upper face to the last bin.
      bin[d] = static_cast<std::uint32_t>(std::clamp(offsetInBins, 0., lastBin));
    }
    return bin;
  }

  // Grouping an entire index word (or more) maps every possible cell index to zero.
  static constexpr int singleBinLevel = -std::numeric_limits<std::size_t>::digits;
  const CellBlock3D<ParticleCell> &_cellBlock;
  int _level;
  SpatialBinGridMode _mode;
  std::array<double, 3> _domainBinsPerUnitLength{};
};

}  // namespace internal
}  // namespace autopas
