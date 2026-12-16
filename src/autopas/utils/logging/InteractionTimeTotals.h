/**
 * @file InteractionTimeTotals.h
 */
#pragma once

#include <cstddef>

namespace autopas {

/** Nanoseconds spent in reference-backed Verlet rebuild phases. Ordering includes its three subphases. */
struct NeighborListRebuildPhaseTimes {
  long particleOrdering{};     ///< Complete ordering operation, including temporary storage.
  long mortonKeyGeneration{};  ///< Grid setup, binning, and collection of key/slot pairs.
  long permutationBuild{};     ///< Sort and extract the Morton permutation, or generate a random permutation.
  long permutationApply{};     ///< Reorder particle storage and repair cell pointers.
  long listConstruction{};     ///< Build the particle index and Verlet lists after reference maintenance.

  /**
   * @param other Phase times of a completed rebuild.
   * @return The updated totals.
   */
  NeighborListRebuildPhaseTimes &operator+=(const NeighborListRebuildPhaseTimes &other) {
    particleOrdering += other.particleOrdering;
    mortonKeyGeneration += other.mortonKeyGeneration;
    permutationBuild += other.permutationBuild;
    permutationApply += other.permutationApply;
    listConstruction += other.listConstruction;
    return *this;
  }
};

/** Per-rank totals since AutoPas initialization. All durations are in nanoseconds. */
struct InteractionTimeTotals {
  long pairwiseTraversal{};    ///< Time inside the container's pairwise force traversals.
  long triwiseTraversal{};     ///< Time inside the container's triwise force traversals.
  long remainderTraversal{};   ///< Time processing buffered interactions across both interaction types.
  long rebuildTime{};          ///< Time inside completed calls to rebuildNeighborLists().
  std::size_t rebuildCount{};  ///< Number of those calls, including the initial rebuild.
  NeighborListRebuildPhaseTimes rebuildPhases{};  ///< Contributions from containers that measure rebuild phases.
};

}  // namespace autopas
