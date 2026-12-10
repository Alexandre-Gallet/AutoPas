/**
 * @file VerletListsReferences.h
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#include <vector>

#include "autopas/containers/linkedCells/LinkedCellsReferences.h"
#include "autopas/containers/linkedCells/SpatialBinGrid.h"
#include "autopas/containers/verletListsCellBased/verletLists/VerletLists.h"
#include "autopas/options/IteratorBehavior.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/Morton.h"

namespace autopas {

//TODO: Move this choice into yaml letting the user of AutoPas decide which Sorting to use
/** Physical ordering policy for the particle vector in VerletListsReferences.
 *  The random option is there only to test random permutations and to confirm via testing that the references stay valid
 */
enum class VerletParticleOrder {
  none,    ///< Keep the existing storage order.
  random,  ///< Request a random permutation.
  morton   ///< Order particles by their 3D Morton keys.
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
   * @param mortonGridLevel Morton bin resolution. Each level above zero halves the bin lengths along all axes.
   * @param mortonGridMode At level zero, use one bin per linked cell or one bin for the entire halo-inclusive box.
   */
  VerletListsReferences(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax, double cutoff,
                        double skin, typename Base::BuildVerletListType buildVerletListType = Base::VerletSoA,
                        double cellSizeFactor = 1.0, VerletParticleOrder particleOrder = VerletParticleOrder::none,
                        int mortonGridLevel = 0, SpatialBinGridMode mortonGridMode = SpatialBinGridMode::cellRelative)
      : Base(boxMin, boxMax, cutoff, skin, buildVerletListType, cellSizeFactor),
        _particleOrder(particleOrder),
        _mortonGridLevel(mortonGridLevel),
        _mortonGridMode(mortonGridMode) {}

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
    } else if (_particleOrder == VerletParticleOrder::morton) {
      const auto oldSlotForNewSlot = buildMortonPermutation();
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
  /** @return Old slot indices in Morton order, followed by dummy slots in their original order. */
  [[nodiscard]] std::vector<size_t> buildMortonPermutation() {
    const internal::SpatialBinGrid grid{this->_linkedCells.getCellBlock(), _mortonGridLevel, utils::mortonBitsPerAxis,
                                        _mortonGridMode};
    std::vector<std::pair<std::uint64_t, size_t>> keyedSlots;
    keyedSlots.reserve(this->_linkedCells.getParticleSlotCount());
    // Visiting all ownership states walks the owning vector in physical slot order.
    this->_linkedCells.forEach(
        [&](const Particle_T &particle) {
          // Every Morton key has bit 63 clear, so this value places dummies after every live particle.
          auto key = std::numeric_limits<std::uint64_t>::max();
          if (not particle.isDummy()) {
            const auto [x, y, z] = grid.getBinCoordinates(particle.getR());
            key = utils::mortonEncode3D(x, y, z);
          }
          // key =: morton index; value =: oldSlot i.e. index in global particle vector
          keyedSlots.emplace_back(key, keyedSlots.size());
        },
        IteratorBehavior::ownedOrHaloOrDummy);

    // Pairs compare by key first and then by old slot, preserving the physical order within each bin.
    // TODO: This can probably be accelerated with Radix sort
    std::sort(keyedSlots.begin(), keyedSlots.end());
    // this encodes the permutation and is returned so that applyPermutation can move the particles in memory
    std::vector<size_t> oldSlotForNewSlot;
    oldSlotForNewSlot.reserve(keyedSlots.size());
    for (const auto &[key, oldSlot] : keyedSlots) {
      oldSlotForNewSlot.push_back(oldSlot);
    }
    return oldSlotForNewSlot;
  }

  /** Particle ordering policy selected at construction. */
  const VerletParticleOrder _particleOrder;
  /** Bin resolution for Morton ordering. */
  const int _mortonGridLevel;
  /** Geometry subdivided to obtain the Morton bin coordinates. */
  const SpatialBinGridMode _mortonGridMode;

  /** Seed once per container so successive rebuilds follow a reproducible sequence of shuffles. */
  std::minstd_rand _shuffleGenerator{42};
};

}  // namespace autopas
