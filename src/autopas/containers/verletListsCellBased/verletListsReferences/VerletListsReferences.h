/**
 * @file VerletListsReferences.h
 */

#pragma once

#include <algorithm>
#include <array>
#include <numeric>
#include <random>
#include <vector>

#include "autopas/containers/linkedCells/LinkedCellsReferences.h"
#include "autopas/containers/verletListsCellBased/verletLists/VerletLists.h"
#include "autopas/utils/ExceptionHandler.h"

namespace autopas {

//TODO: Move this choice into yaml letting the user of AutoPas decide which Sorting to use
/** Physical ordering policy for the particle vector in VerletListsReferences.
 *  The random option is there only to test random permutations and to confirm via testing that the references stay valid
 */
enum class VerletParticleOrder {
  none,   ///< Keep the existing storage order.
  random  ///< Request a random permutation.
};

/**
 * Verlet lists with a single particle vector and linked cells holding references into that vector.
 * @tparam Particle_T Particle type stored in the container.
 */
template <class Particle_T>
class VerletListsReferences : public VerletLists<Particle_T, LinkedCellsReferences<Particle_T>> {
  using Base = VerletLists<Particle_T, LinkedCellsReferences<Particle_T>>;

 public:
  /**
   * Construct reference-backed Verlet lists with the selected particle ordering policy.
   * @param boxMin Lower corner of the domain.
   * @param boxMax Upper corner of the domain.
   * @param cutoff Interaction cutoff radius.
   * @param skin Verlet skin radius.
   * @param buildVerletListType Data layout for neighbor-list construction.
   * @param cellSizeFactor Cell size relative to the interaction length.
   * @param particleOrder Physical ordering policy for the particle vector.
   */
  VerletListsReferences(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax, double cutoff,
                        double skin, typename Base::BuildVerletListType buildVerletListType = Base::VerletSoA,
                        double cellSizeFactor = 1.0, VerletParticleOrder particleOrder = VerletParticleOrder::none)
      : Base(boxMin, boxMax, cutoff, skin, buildVerletListType, cellSizeFactor), _particleOrder(particleOrder) {}

  /** Apply the selected storage order and repair cell references before assigning Verlet indices. */
  void rebuildNeighborLists(TraversalInterface *traversal) override {
    this->_neighborListIsValid.store(false, std::memory_order_relaxed);
    if (_particleOrder == VerletParticleOrder::random) {
      std::vector<size_t> oldSlotForNewSlot(this->_linkedCells.getParticleSlotCount());
      // fills the vector with increasing integers 0,1,2,...
      std::iota(oldSlotForNewSlot.begin(), oldSlotForNewSlot.end(), size_t{0});
      // rearranges the values as defined by _shuffleGenerator
      std::shuffle(oldSlotForNewSlot.begin(), oldSlotForNewSlot.end(), _shuffleGenerator);
      this->_linkedCells.applyParticlePermutation(oldSlotForNewSlot);
    } else {
      this->_linkedCells.updateDirtyParticleReferences();
    }
    Base::rebuildNeighborLists(traversal);
  }

  /** Traverse the last successful rebuild while its particle addresses and indices remain valid. */
  void computeInteractions(TraversalInterface *traversal) override {
    if (not this->_neighborListIsValid.load(std::memory_order_relaxed)) {
      utils::ExceptionHandler::exception(
          "VerletListsReferences::computeInteractions() requires a valid neighbor list. "
          "Call rebuildNeighborLists() after changing particle storage.");
      return;
    }
    VerletLists<Particle_T, LinkedCellsReferences<Particle_T>>::computeInteractions(traversal);
  }

  /** @copydoc ParticleContainerInterface::getContainerType() */
  [[nodiscard]] ContainerOption getContainerType() const override { return ContainerOption::verletListsReferences; }

 private:
  /** Particle ordering policy selected at construction. */
  const VerletParticleOrder _particleOrder;

  /** Seed once per container so successive rebuilds follow a reproducible sequence of shuffles. */
  std::minstd_rand _shuffleGenerator{42};
};

}  // namespace autopas
