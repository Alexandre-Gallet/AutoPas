/**
 * @file VerletListsReferences.h
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#include <vector>

#include "autopas/containers/linkedCells/LinkedCellsReferences.h"
#include "autopas/containers/linkedCells/SpatialBinGrid.h"
#include "autopas/containers/verletListsCellBased/verletLists/VerletLists.h"
#include "autopas/options/IteratorBehavior.h"
#include "autopas/options/VerletParticleSorting.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/IttTask.h"
#include "autopas/utils/Morton.h"
#include "autopas/utils/Timer.h"
#include "autopas/utils/WrapOpenMP.h"
#include "autopas/utils/logging/InteractionTimeTotals.h"

namespace autopas {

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
   * @param traversalOrder Order of the center particles in the AoS Verlet traversal.
   * @param neighborOrder Order of the neighbors within each center particle's list.
   */
  VerletListsReferences(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax, double cutoff,
                        double skin, typename Base::BuildVerletListType buildVerletListType = Base::VerletSoA,
                        double cellSizeFactor = 1.0, VerletParticleOrder particleOrder = VerletParticleOrder::none,
                        int mortonGridLevel = 0, SpatialBinGridMode mortonGridMode = SpatialBinGridMode::cellRelative,
                        VerletTraversalOrder traversalOrder = VerletTraversalOrder::cell,
                        VerletNeighborOrder neighborOrder = VerletNeighborOrder::discovery)
      : Base(boxMin, boxMax, cutoff, skin, buildVerletListType, cellSizeFactor),
        _particleOrder(particleOrder),
        _mortonGridLevel(mortonGridLevel),
        _mortonGridMode(mortonGridMode),
        _traversalOrder(traversalOrder),
        _neighborOrder(neighborOrder) {}

  /** Apply the selected storage order and repair cell references before assigning Verlet indices. */
  void rebuildNeighborLists(TraversalInterface *traversal) override {
    this->_neighborListIsValid.store(false, std::memory_order_relaxed);
    NeighborListRebuildPhaseTimes phases{};
    utils::Timer timer;
    if (_particleOrder == VerletParticleOrder::random or _particleOrder == VerletParticleOrder::morton) {
      AUTOPAS_ITT_TASK("ParticleOrdering");
      timer.start();
      reorderParticles(phases);
      phases.particleOrdering = timer.stop();
    } else {
      this->_linkedCells.updateDirtyParticleReferences();
    }
    {
      AUTOPAS_ITT_TASK("ListConstruction");
      timer.start();
      Base::rebuildNeighborLists(traversal);
      phases.listConstruction = timer.stop();
    }
    _lastRebuildPhases = phases;
  }

  /** @copydoc ParticleContainerInterface::getLastRebuildPhaseTimes() */
  [[nodiscard]] NeighborListRebuildPhaseTimes getLastRebuildPhaseTimes() const override { return _lastRebuildPhases; }

  /** Traverse the last successful rebuild while its particle addresses and indices remain valid. */
  void computeInteractions(TraversalInterface *traversal) override {
    if (not this->_neighborListIsValid.load(std::memory_order_relaxed)) {
      utils::ExceptionHandler::exception(
          "VerletListsReferences::computeInteractions() requires a valid neighbor list. "
          "Call rebuildNeighborLists() after changing particle storage.");
      return;
    }
    if (_traversalOrder == VerletTraversalOrder::storage and traversal->getDataLayout() == DataLayoutOption::soa) {
      utils::ExceptionHandler::exception("Storage-ordered Verlet rows require an AoS force traversal.");
      return;
    }
    Base::computeInteractions(traversal);
  }

  /** @copydoc ParticleContainerInterface::getContainerType() */
  [[nodiscard]] ContainerOption getContainerType() const override { return ContainerOption::verletListsReferences; }

  /**
   * Count directed Verlet entries from owned centers to live neighbors by absolute vector-slot distance.
   * Bin g counts entries whose particles are g slots apart, including any intervening halo or dummy slots.
   * @pre The neighbor list and its particle addresses are valid.
   * @return One bin per slot in the owning particle vector.
   */
  [[nodiscard]] std::vector<std::uint64_t> getNeighborGapHistogram() const {
    if (not this->_neighborListIsValid.load(std::memory_order_relaxed)) {
      utils::ExceptionHandler::exception("getNeighborGapHistogram() requires a valid neighbor list.");
      return {};
    }
    std::vector<std::uint64_t> histogram(this->_linkedCells.getParticleSlotCount());
    const auto &particles = this->getParticlesInRowOrder();
    const auto &lists = this->getNeighborList();
    for (size_t row = 0; row < lists.size(); ++row) {
      const auto *center = particles[row];
      if (not center->isOwned()) continue;
      for (const auto neighborIndex : lists.getNeighbors(row)) {
        const auto *neighbor = particles[neighborIndex];
        if (neighbor->isDummy()) continue;
        // Both point into the same owning vector, independently of the order of the Verlet rows.
        ++histogram[std::abs(neighbor - center)];
      }
    }
    return histogram;
  }

 private:
  /** @copydoc Base::orderNeighborsForListIteration() */
  void orderNeighborsForListIteration(typename VerletListHelpers<Particle_T>::NeighborListCRS &neighborList,
                                      const std::vector<Particle_T *> &indexToParticle) const override {
    if (_neighborOrder == VerletNeighborOrder::discovery) return;

    // Each thread sorts disjoint ranges of the flat index array after the builder finishes filling it.
    AUTOPAS_OPENMP(parallel for schedule(static))
    for (size_t row = 0; row < neighborList.size(); ++row) {
      if (neighborList.count(row) < 2) continue;
      auto neighbors = neighborList.getNeighbors(row);
      if (_traversalOrder == VerletTraversalOrder::storage) {
        // With storage-ordered centers, Verlet indices already increase with the physical slot.
        std::ranges::sort(neighbors);
      } else {
        // Cell-ordered indices can be out of slot order. All pointers refer into the same owning vector.
        std::ranges::sort(neighbors, {}, [&indexToParticle](size_t index) { return indexToParticle[index]; });
      }
    }
  }

  /** @copydoc Base::collectParticlesInRowOrder() */
  void collectParticlesInRowOrder(std::vector<Particle_T *> &rows) override {
    if (_traversalOrder == VerletTraversalOrder::storage) {
      this->_linkedCells.collectCellParticlesInStorageOrder(rows);
    } else {
      Base::collectParticlesInRowOrder(rows);
    }
  }

  /**
   * Build the selected permutation and apply it to the owning vector and its cell references.
   * @param phases Receives the times for building and applying the permutation.
   */
  void reorderParticles(NeighborListRebuildPhaseTimes &phases) {
    std::vector<size_t> oldSlotForNewSlot;
    utils::Timer timer;
    if (_particleOrder == VerletParticleOrder::random) {
      timer.start();
      oldSlotForNewSlot.resize(this->_linkedCells.getParticleSlotCount());
      // fills the vector with increasing integers 0,1,2,...
      std::iota(oldSlotForNewSlot.begin(), oldSlotForNewSlot.end(), size_t{0});
      // rearranges the values as defined by _shuffleGenerator
      std::shuffle(oldSlotForNewSlot.begin(), oldSlotForNewSlot.end(), _shuffleGenerator);
      phases.permutationBuild = timer.stop();
    } else {
      oldSlotForNewSlot = buildMortonPermutation(phases);
    }
    timer.start();
    this->_linkedCells.applyParticlePermutation(oldSlotForNewSlot);
    phases.permutationApply = timer.stop();
  }

  /**
   * @param phases Receives the Morton key generation and permutation build times.
   * @return Old slot indices in Morton order, followed by dummy slots in their original order.
   */
  [[nodiscard]] std::vector<size_t> buildMortonPermutation(NeighborListRebuildPhaseTimes &phases) {
    utils::Timer timer;
    timer.start();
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
    phases.mortonKeyGeneration = timer.stop();

    timer.start();
    // Pairs compare by key first and then by old slot, preserving the physical order within each bin.
    // TODO: This can probably be accelerated with Radix sort
    std::sort(keyedSlots.begin(), keyedSlots.end());
    // this encodes the permutation and is returned so that applyPermutation can move the particles in memory
    std::vector<size_t> oldSlotForNewSlot;
    oldSlotForNewSlot.reserve(keyedSlots.size());
    for (const auto &[key, oldSlot] : keyedSlots) {
      oldSlotForNewSlot.push_back(oldSlot);
    }
    phases.permutationBuild = timer.stop();
    return oldSlotForNewSlot;
  }

  /** Phase times published after a successful rebuild. */
  NeighborListRebuildPhaseTimes _lastRebuildPhases{};

  /** Particle ordering policy selected at construction. */
  const VerletParticleOrder _particleOrder;
  /** Bin resolution for Morton ordering. */
  const int _mortonGridLevel;
  /** Geometry subdivided to obtain the Morton bin coordinates. */
  const SpatialBinGridMode _mortonGridMode;
  /** Row numbering used by both LJ and ATM throughout a list's lifetime. */
  const VerletTraversalOrder _traversalOrder;
  /** Visit order of the neighbors within one row. */
  const VerletNeighborOrder _neighborOrder;

  /** Seed once per container so successive rebuilds follow a reproducible sequence of shuffles. */
  std::minstd_rand _shuffleGenerator{42};
};

}  // namespace autopas
