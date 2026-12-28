/**
 * @file VerletListsReferencesTest.cpp
 * @author Alexandre Gallet
 * @date 18.11.2026
 */

#include "VerletListsReferencesTest.h"

#include <gmock/gmock.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "autopas/LogicHandler.h"
#include "autopas/cells/FullParticleCell.h"
#include "autopas/cells/ReferenceParticleCell.h"
#include "autopas/containers/linkedCells/LinkedCellsReferences.h"
#include "autopas/containers/verletListsCellBased/verletLists/VerletLists.h"
#include "autopas/containers/verletListsCellBased/verletLists/traversals/VLListIterationTraversal.h"
#include "autopas/containers/verletListsCellBased/verletListsReferences/VerletListsReferences.h"
#include "autopas/options/VerletParticleSorting.h"
#include "autopas/tuning/selectors/ContainerSelector.h"
#include "autopas/tuning/selectors/TraversalSelector.h"
#include "autopas/utils/StaticContainerSelector.h"
#include "testingHelpers/NumThreadGuard.h"
#include "testingHelpers/commonTypedefs.h"

namespace {
using DefaultVerletLists = autopas::VerletLists<ParticleFP64>;
using ReferenceVerletLists = autopas::VerletLists<ParticleFP64, autopas::LinkedCellsReferences<ParticleFP64>>;

static_assert(std::is_same_v<DefaultVerletLists::ParticleCellType, autopas::FullParticleCell<ParticleFP64>>);
static_assert(std::is_same_v<ReferenceVerletLists::ParticleCellType, autopas::ReferenceParticleCell<ParticleFP64>>);

using Backend = autopas::VerletListsReferences<ParticleFP64>;
using PairTraversal = autopas::VLListIterationTraversal<Backend::ParticleCellType, MPairwiseFunctor>;
using MolecularBackend = autopas::VerletListsReferences<Molecule>;
using NeighborRows = std::map<unsigned long, std::multiset<unsigned long>>;
using autopas::SpatialBinGridMode;
using autopas::VerletNeighborOrder;
using autopas::VerletParticleOrder;
using autopas::VerletTraversalOrder;

struct ForceOrderCase {
  autopas::VerletParticleSorting sorting;
  const char *description;
};

constexpr std::array<ForceOrderCase, 9> forceOrderCases{{
    {{VerletParticleOrder::none}, "particle order = none"},
    {{VerletParticleOrder::random}, "particle order = random"},
    {{VerletParticleOrder::morton, SpatialBinGridMode::cellRelative, 0}, "Morton, cell level 0"},
    {{VerletParticleOrder::morton, SpatialBinGridMode::cellRelative, 1}, "Morton, cell level 1"},
    {{VerletParticleOrder::morton, SpatialBinGridMode::domainRelative, 1}, "Morton, domain level 1"},
    {{VerletParticleOrder::morton, SpatialBinGridMode::domainRelative, 2}, "Morton, domain level 2"},
    {{VerletParticleOrder::morton, SpatialBinGridMode::domainRelative, 3}, "Morton, domain level 3"},
    {{VerletParticleOrder::morton, SpatialBinGridMode::domainRelative, 3, VerletTraversalOrder::storage},
     "Morton, domain level 3 with storage-ordered rows"},
    {{VerletParticleOrder::morton, SpatialBinGridMode::domainRelative, 3, VerletTraversalOrder::storage,
      VerletNeighborOrder::storage},
     "Morton, domain level 3 with storage-ordered rows and neighbors"},
}};

// A seeded shuffle may leave a particle in its original slot on these small fixtures.
constexpr int maxShuffleRebuilds = 16;

// The all-ownership forEach walks the underlying particle vector in physical slot order.
template <class Particle>
std::vector<unsigned long> physicalOrder(autopas::VerletListsReferences<Particle> &container) {
  std::vector<unsigned long> ids;
  container.forEach([&](const auto &p) { ids.push_back(p.getID()); }, autopas::IteratorBehavior::ownedOrHaloOrDummy);
  return ids;
}

void rebuildForForceTest(MolecularBackend &container, autopas::TraversalInterface &traversal, VerletParticleOrder order) {
  const auto insertionOrder = physicalOrder(container);
  container.rebuildNeighborLists(&traversal);
  const auto phases = container.getLastRebuildPhaseTimes();
  EXPECT_LE(phases.mortonKeyGeneration + phases.permutationBuild + phases.permutationApply, phases.particleOrdering);
  if (order != VerletParticleOrder::morton) EXPECT_EQ(phases.mortonKeyGeneration, 0L);
  if (order == VerletParticleOrder::none) {
    EXPECT_EQ(phases.particleOrdering, 0L);
    EXPECT_EQ(physicalOrder(container), insertionOrder);
    return;
  }

  // Morton ordering must move a particle on the first rebuild.
  const int maxRebuilds = order == VerletParticleOrder::random ? maxShuffleRebuilds : 1;
  for (int rebuilds = 1; rebuilds < maxRebuilds and physicalOrder(container) == insertionOrder; ++rebuilds) {
    container.rebuildNeighborLists(&traversal);
  }
  ASSERT_NE(physicalOrder(container), insertionOrder) << "Force fixture remained in insertion order";
}

// Decode the CRS indices using current addresses from the owning vector. Keep duplicates visible.
template <class Particle>
void expectNeighborRows(autopas::VerletListsReferences<Particle> &container, const NeighborRows &expected) {
  // The CRS data structure encoding the neighbor relationships of all particles
  const auto &list = container.getNeighborList();
  // The _particleToIndex member, mapping particle pointers to the row it owns in the CRS data structure
  const auto &index = container.getParticleIndex();
  ASSERT_EQ(list.size(), expected.size());
  ASSERT_EQ(index.size(), list.size());
  // reverse lookup of particleToIndex: Index to Particle address
  std::vector<const Particle *> byIndex(list.size(), nullptr);
  // Visit every particle in the owning vector and check that its current address maps to a unique CRS row.
  container.forEach(
      [&](const auto &p) {
        ASSERT_TRUE(index.contains(&p));
        // row of particle at address &p
        const size_t i = index.at(&p);
        ASSERT_LT(i, byIndex.size());
        ASSERT_EQ(byIndex[i], nullptr);
        byIndex[i] = &p;
      },
      autopas::IteratorBehavior::ownedOrHaloOrDummy);
  // Every CRS row must correspond to a particle in the owning vector.
  ASSERT_THAT(byIndex, ::testing::Each(::testing::NotNull()));
  // The rows start at position zero and end just past the last neighbor entry.
  ASSERT_EQ(list.offsets.front(), 0ul);
  ASSERT_EQ(list.offsets.back(), list.indices.size());
  // Map each particle ID to its neighbor IDs. The multiset preserves duplicate entries.
  NeighborRows actual;
  for (size_t i = 0; i < list.size(); ++i) {
    // The row must stay within the indices vector. Equal offsets mean it is empty.
    ASSERT_LE(list.offsets[i], list.offsets[i + 1]);
    ASSERT_LE(list.offsets[i + 1], list.indices.size());
    // Create the entry before visiting neighbors so particles with empty rows are included.
    auto &neighbors = actual[byIndex[i]->getID()];
    // iterates over neighbors of particle at address byIndex[i]
    for (auto j : list.getNeighbors(i)) {
      // Each stored neighbor index must identify a particle before we can read its ID.
      ASSERT_LT(j, byIndex.size());
      neighbors.insert(byIndex[j]->getID());
    }
  }
  // Compare each particle's neighbor IDs with the hand-built expectation, including duplicate counts.
  EXPECT_EQ(actual, expected);
}

// Compare every owned molecule by ID so vector order and cell order are irrelevant.
void expectOwnedForces(MolecularBackend &container, const std::vector<Molecule> &reference) {
  std::map<unsigned long, std::array<double, 3>> measured;
  for (auto it = container.begin(autopas::IteratorBehavior::owned); it.isValid(); ++it) {
    ASSERT_TRUE(measured.emplace(it->getID(), it->getF()).second);
  }
  for (const auto &p : reference) {
    if (not p.isOwned()) continue;
    SCOPED_TRACE(::testing::Message() << "owner " << p.getID());
    // std::map.find() returns iterator pointing to sought after pair or an iterator pointing to end i.e. past the range
    // of valid pairs
    const auto it = measured.find(p.getID());
    // checks that find() worked and stops a later dereferencing of a missing entry
    ASSERT_NE(it, measured.end());
    // checks that force vector is not zero. One non zero component is sufficient. This also implies that any test using
    // expectedOwnedForces expects all particles to experience forces.
    EXPECT_NE(p.getF(), (std::array<double, 3>{}));
    for (size_t d = 0; d < 3; ++d) {
      // compares forces of the container to forces of the references. Accepts small numerical inaccuracies
      EXPECT_NEAR(it->second[d], p.getF()[d], 1e-10) << "component " << d;
    }
    // The entry has been matched and compared. Removing it lets the final check detect extra owners
    measured.erase(it);
  }
  // checks that every owned particle in measured appeared in the owned particles of reference. Halo Particles are not
  // considered.
  EXPECT_TRUE(measured.empty());
}
}  // namespace

template <class Functor_T>
void VerletListsReferencesTest::buildAndTraverse(Functor_T &functor, autopas::InteractionTypeOption interactionType,
                                                 std::initializer_list<std::array<double, 3>> positions) const {
  const autopas::Configuration config{autopas::ContainerOption::verletListsReferences,
                                      GetParam(),
                                      autopas::TraversalOption::vl_list_iteration,
                                      autopas::LoadEstimatorOption::none,
                                      dataLayout,
                                      autopas::Newton3Option::disabled,
                                      interactionType,
                                      autopas::VectorizationPatternOption::NA};
  // Check that AutoPas allows this combination before testing how it behaves.
  ASSERT_TRUE(config.hasCompatibleValues());
  const autopas::ContainerSelectorInfo info{boxMin, boxMax, cutoff, GetParam(), skin, 64, 8, 100, config.loadEstimator};
  // ParticleFP64 is the particle type. The container option selects the storage backend.
  // Check that the factory created the reference-backed Verlet container.
  auto container = autopas::ContainerSelector<ParticleFP64>::generateContainer(config.container, info);
  ASSERT_TRUE(autopas::withStaticContainerType(*container, [](auto &selected) {
    return std::is_same_v<std::remove_cvref_t<decltype(selected)>, autopas::VerletListsReferences<ParticleFP64>>;
  }));
  // Assign IDs in position order so the mock functor can identify each particle it receives.
  size_t id = 0;
  for (const auto &position : positions) {
    container->addParticle(ParticleFP64{position, {}, id++});
  }
  auto traversal = autopas::TraversalSelector::generateTraversalFromConfig<ParticleFP64>(
      config, functor, container->getTraversalSelectorInfo());
  ASSERT_NE(traversal, nullptr);
  // Build the neighbor lists from the particle positions, then traverse them.
  // The traversal makes the pair or triplet calls expected by the calling test.
  container->rebuildNeighborLists(traversal.get());
  container->computeInteractions(traversal.get());
}

TEST_P(VerletListsReferencesTest, testBuildAndIteratePairwise) {
  MPairwiseFunctor functor;
  const auto first = ::testing::Property(&ParticleFP64::getID, 0ul);
  const auto second = ::testing::Property(&ParticleFP64::getID, 1ul);
  // With Newton3 disabled, each particle must be visited once as the center.
  // Checking both ID orders catches a duplicated direction as well as a missing one.
  EXPECT_CALL(functor, AoSFunctor(first, second, newton3));
  EXPECT_CALL(functor, AoSFunctor(second, first, newton3));

  // At both cell-size factors the particles lie on opposite sides of the cell boundary at x = 3.5.
  // buildAndTraverse calls computeInteractions leading to the above functor calls
  buildAndTraverse(functor, autopas::InteractionTypeOption::pairwise, {{3.25, 3., 3.}, {3.75, 3., 3.}});
}

TEST_P(VerletListsReferencesTest, testBuildAndIterateTriwise) {
  MTriwiseFunctor functor;
  // One geometric triplet gives three calls with Newton3 disabled, one per center.
  // The two neighbors may appear in either order, but all three IDs must be distinct.
  for (size_t centerID = 0; centerID < 3; ++centerID) {
    EXPECT_CALL(functor,
                AoSFunctor(::testing::Property(&ParticleFP64::getID, centerID), ::testing::_, ::testing::_, newton3))
        .WillOnce([](ParticleFP64 &center, ParticleFP64 &neighbor1, ParticleFP64 &neighbor2, bool) {
          EXPECT_THAT((std::array{center.getID(), neighbor1.getID(), neighbor2.getID()}),
                      ::testing::UnorderedElementsAre(0ul, 1ul, 2ul));
        });
  }
  // At both cell-size factors the particles lie on opposite sides of the cell boundary at x = 3.5 and the center
  // particle lies directly on it. buildAndTraverse calls computeInteractions leading to the above functor calls
  buildAndTraverse(functor, autopas::InteractionTypeOption::triwise, {{3.25, 3., 3.}, {3.75, 3., 3.}, {3.5, 3.5, 3.}});
}

TEST_P(VerletListsReferencesTest, neighborGapHistogramUsesPhysicalSlotsAndOwnedCenters) {
  Backend container(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam());
  container.addParticle({{1.1, 3., 3.}, {}, 40});
  container.addParticle({{3., 3., 3.}, {}, 90, autopas::OwnershipState::dummy});
  container.addParticle({{1.5, 3., 3.}, {}, 10});
  container.addHaloParticle({{0.8, 3., 3.}, {}, 25, autopas::OwnershipState::halo});
  MPairwiseFunctor functor;
  PairTraversal traversal(functor, dataLayout, newton3);
  container.rebuildNeighborLists(&traversal);
  // Slots 0 and 2 contribute both directions. Their edges to halo slot 3 contribute once each.
  EXPECT_THAT(container.getNeighborGapHistogram(), ::testing::ElementsAre(0, 1, 2, 1));
}

TEST_P(VerletListsReferencesTest, testCutoffAndSkin) {
  // create the container and the particles. The particles are at x = 2 and x = 3.1 because cutoff = 1 and skin = 0.2,
  // while the y and z components are equal
  MolecularBackend container(boxMin, boxMax, cutoff, skin, MolecularBackend::VerletSoA, GetParam());
  container.addParticle({{2., 3., 3.}, {}, 10});
  container.addParticle({{2. + cutoff + skin / 2., 3., 3.}, {}, 20});
  LJFunctorType<> lj(cutoff);
  lj.setParticleProperties(24., .16);
  // Use vl_list_iteration to apply LJ to the stored neighbor pairs.
  autopas::VLListIterationTraversal<MolecularBackend::ParticleCellType, LJFunctorType<>> traversal(lj, dataLayout,
                                                                                                   newton3);
  // The neighbor list includes both directions at distance 1.1. The physical cutoff of 1.0 excludes the pair from LJ.
  // The rebuild uses an internal lc_c08 traversal to find neighbors within cutoff + skin.
  container.rebuildNeighborLists(&traversal);
  // compare with implementation above. This decodes the built rows and compares them with our hand-written expectation.
  // Both directed entries are expected. catches the edge case of empty lists, which would path the EXPECT_EQ assertion
  expectNeighborRows(container, {{10, {20}}, {20, {10}}});
  lj.initTraversal();
  container.computeInteractions(&traversal);
  lj.endTraversal(newton3);
  // checks that all the particles in our container actually experienced no forces in the previously called force
  // traversal
  for (const auto &p : container) {
    EXPECT_EQ(p.getF(), (std::array<double, 3>{})) << "owner " << p.getID();
  }
}

TEST_P(VerletListsReferencesTest, mortonRebuildOrdersPhysicalSlotsAtCellAndSubcellResolution) {
  Backend cellLevel(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam(), VerletParticleOrder::morton);
  Backend subcellLevel(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam(), VerletParticleOrder::morton, 1);
  MPairwiseFunctor functor;
  PairTraversal traversal(functor, dataLayout, newton3);

  // The five-unit box has four owned cells per axis at factor 1 and two at factor 2.
  const double cellLength = 1.25 * GetParam();
  const double lowerHalf = boxMin[0] + .25 * cellLength;
  const double upperHalf = boxMin[0] + .75 * cellLength;
  const double nextCell = boxMin[0] + 1.25 * cellLength;
  const double lowerHalo = boxMin[0] - .25 * cellLength;
  for (auto *container : {&cellLevel, &subcellLevel}) {
    container->addParticle({{lowerHalf, nextCell, lowerHalf}, {}, 40});
    container->addParticle({{lowerHalf, lowerHalf, lowerHalf}, {}, 60, autopas::OwnershipState::dummy});
    container->addParticle({{upperHalf, lowerHalf, lowerHalf}, {}, 30});
    container->addHaloParticle({{nextCell, lowerHalo, lowerHalf}, {}, 20, autopas::OwnershipState::halo});
    container->addParticle({{upperHalf, lowerHalf, lowerHalf}, {}, 50, autopas::OwnershipState::dummy});
    container->addParticle({{lowerHalf, lowerHalf, lowerHalf}, {}, 10});
    ASSERT_THAT(physicalOrder(*container), ::testing::ElementsAre(40ul, 60ul, 30ul, 20ul, 50ul, 10ul));
    container->rebuildNeighborLists(&traversal);
  }

  // At level 0 both 30 and 10 have key 7. Halo 20 has key 12 and owner 40 has key 21.
  EXPECT_THAT(physicalOrder(cellLevel), ::testing::ElementsAre(30ul, 10ul, 20ul, 40ul, 60ul, 50ul));
  // At level 1 the two x subcells give 10 key 56 and 30 key 57.
  EXPECT_THAT(physicalOrder(subcellLevel), ::testing::ElementsAre(10ul, 30ul, 20ul, 40ul, 60ul, 50ul));
}

TEST_P(VerletListsReferencesTest, mortonRebuildUsesSelectedBinGrid) {
  Backend cellGrid(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam(), VerletParticleOrder::morton, 1,
                   autopas::SpatialBinGridMode::cellRelative);
  Backend domainGrid(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam(), VerletParticleOrder::morton, 1,
                     autopas::SpatialBinGridMode::domainRelative);
  MPairwiseFunctor functor;
  PairTraversal traversal(functor, dataLayout, newton3);
  for (auto *container : {&cellGrid, &domainGrid}) {
    container->addParticle({{4.5, 2., 2.}, {}, 30});
    container->addParticle({{3., 2., 2.}, {}, 20});
    container->addHaloParticle({{.8, 2., 2.}, {}, 40, autopas::OwnershipState::halo});
    container->addParticle({{1.5, 2., 2.}, {}, 10});
    container->rebuildNeighborLists(&traversal);
  }

  // The cell-relative bins distinguish all four x positions at both tested cell-size factors.
  EXPECT_THAT(physicalOrder(cellGrid), ::testing::ElementsAre(40ul, 10ul, 20ul, 30ul));
  // The halo-inclusive box splits at x = 3.5. IDs 20, 40 and 10 share a bin and keep their insertion order.
  EXPECT_THAT(physicalOrder(domainGrid), ::testing::ElementsAre(20ul, 40ul, 10ul, 30ul));
}

TEST_P(VerletListsReferencesTest, centerAndNeighborOrdersControlPairAndTripletTraversal) {
  // A single thread makes the sequence of force calls directly observable.
  const NumThreadGuard threads{1};
  std::map<unsigned long, std::vector<unsigned long>> discoveryNeighbors;
  for (const auto &[centerOrder, neighborOrder] :
       {std::pair{VerletTraversalOrder::cell, VerletNeighborOrder::discovery},
        std::pair{VerletTraversalOrder::storage, VerletNeighborOrder::discovery},
        std::pair{VerletTraversalOrder::cell, VerletNeighborOrder::storage},
        std::pair{VerletTraversalOrder::storage, VerletNeighborOrder::storage}}) {
    SCOPED_TRACE(::testing::Message() << "center order " << static_cast<int>(centerOrder) << ", neighbor order "
                                      << static_cast<int>(neighborOrder));
    const autopas::VerletParticleSorting sorting{VerletParticleOrder::morton, SpatialBinGridMode::cellRelative, 3,
                                                 centerOrder, neighborOrder};
    const autopas::ContainerSelectorInfo info{boxMin, boxMax, cutoff, GetParam(), skin, 64, 8, 100,
                                              autopas::LoadEstimatorOption::none, sorting};
    auto selected = autopas::ContainerSelector<ParticleFP64>::generateContainer(
        autopas::ContainerOption::verletListsReferences, info);
    auto &container = dynamic_cast<Backend &>(*selected);
    // The three owned particles share a cell but occupy distinct Morton bins at both cell-size factors.
    container.addParticle({{1.65, 1.25, 1.25}, {}, 30});
    container.addParticle({{1.35, 1.25, 1.25}, {}, 99, autopas::OwnershipState::dummy});
    container.addParticle({{1.05, 1.25, 1.25}, {}, 10});
    container.addHaloParticle({{.96, 1.25, 1.25}, {}, 40, autopas::OwnershipState::halo});
    container.addParticle({{1.34, 1.25, 1.25}, {}, 20});

    MPairwiseFunctor pair;
    MTriwiseFunctor triple;
    PairTraversal pairTraversal(pair, dataLayout, newton3);
    autopas::VLListIterationTraversal<Backend::ParticleCellType, MTriwiseFunctor> tripleTraversal(triple, dataLayout,
                                                                                                  newton3);
    container.rebuildNeighborLists(&pairTraversal);
    ASSERT_THAT(physicalOrder(container), ::testing::ElementsAre(40ul, 10ul, 20ul, 30ul, 99ul));
    ASSERT_EQ(container.getParticleIndex().size(), 4ul);

    std::vector<unsigned long> pairCenters, tripleCenters;
    std::map<unsigned long, std::vector<unsigned long>> neighbors;
    EXPECT_CALL(pair, AoSFunctor(::testing::_, ::testing::_, false))
        .WillRepeatedly([&](ParticleFP64 &center, ParticleFP64 &neighbor, bool) {
          neighbors[center.getID()].push_back(neighbor.getID());
          if (center.isOwned()) pairCenters.push_back(center.getID());
        });
    EXPECT_CALL(triple, AoSFunctor(::testing::_, ::testing::_, ::testing::_, false))
        .Times(9)
        .WillRepeatedly([&](ParticleFP64 &center, ParticleFP64 &firstNeighbor, ParticleFP64 &secondNeighbor, bool) {
          tripleCenters.push_back(center.getID());
          if (neighborOrder == VerletNeighborOrder::storage) {
            EXPECT_LT(&firstNeighbor, &secondNeighbor);
          }
        });
    // Both traversals consume the same completed rebuild.
    container.computeInteractions(&pairTraversal);
    container.computeInteractions(&tripleTraversal);

    pairCenters.erase(std::unique(pairCenters.begin(), pairCenters.end()), pairCenters.end());
    tripleCenters.erase(std::unique(tripleCenters.begin(), tripleCenters.end()), tripleCenters.end());
    const std::vector<unsigned long> expectedCenters =
        centerOrder == VerletTraversalOrder::cell ? std::vector<unsigned long>{30, 10, 20}
                                                  : std::vector<unsigned long>{10, 20, 30};
    EXPECT_EQ(pairCenters, expectedCenters);
    EXPECT_EQ(tripleCenters, expectedCenters);
    if (neighborOrder == VerletNeighborOrder::storage) {
      // All other live particles, including the halo, are in range of each owned center.
      for (const auto center : expectedCenters) {
        std::vector<unsigned long> expectedNeighbors{40, 10, 20, 30};
        std::erase(expectedNeighbors, center);
        EXPECT_EQ(neighbors[center], expectedNeighbors);
      }
      EXPECT_NE(neighbors, discoveryNeighbors);
    } else if (centerOrder == VerletTraversalOrder::cell) {
      discoveryNeighbors = neighbors;
    } else {
      EXPECT_EQ(neighbors, discoveryNeighbors);
    }
  }
}

TEST_P(VerletListsReferencesTest, randomRebuildChangesPhysicalOrderAndPreservesNeighborRows) {
  Backend baseline(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam());
  Backend shuffled(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam(), autopas::VerletParticleOrder::random);
  // At spacing 0.65, only adjacent particles are within the list radius of 1.2.
  for (unsigned long id = 0; id < 8; ++id) {
    const ParticleFP64 particle({1.2 + 0.65 * id, 3., 3.}, {}, id);
    baseline.addParticle(particle);
    shuffled.addParticle(particle);
  }
  const auto insertionOrder = physicalOrder(baseline);

  MPairwiseFunctor functor;
  PairTraversal traversal(functor, dataLayout, newton3);
  baseline.rebuildNeighborLists(&traversal);
  shuffled.rebuildNeighborLists(&traversal);
  EXPECT_EQ(physicalOrder(baseline), insertionOrder);
  const auto shuffledOrder = physicalOrder(shuffled);
  EXPECT_NE(shuffledOrder, insertionOrder);
  const NeighborRows expected{{0, {1}},    {1, {0, 2}}, {2, {1, 3}}, {3, {2, 4}},
                              {4, {3, 5}}, {5, {4, 6}}, {6, {5, 7}}, {7, {6}}};
  ASSERT_NO_FATAL_FAILURE(expectNeighborRows(baseline, expected));
  ASSERT_NO_FATAL_FAILURE(expectNeighborRows(shuffled, expected));

  // Reuse the rebuilt lists. Seven adjacent pairs give fourteen directed calls with Newton3 disabled.
  const auto indexAfterRebuild = shuffled.getParticleIndex();
  EXPECT_CALL(functor, AoSFunctor(::testing::_, ::testing::_, false)).Times(14);
  shuffled.computeInteractions(&traversal);
  EXPECT_EQ(physicalOrder(shuffled), shuffledOrder);
  EXPECT_EQ(shuffled.getParticleIndex(), indexAfterRebuild);
}

// Move particle 30 into range of particle 20 and check that rebuilding adds the new neighbor
// relationship. Rebuild again at the same positions to catch missing or duplicated entries.
TEST_P(VerletListsReferencesTest, testRebuildTwice) {
  Backend container(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam());
  MPairwiseFunctor functor;
  PairTraversal traversal(functor, dataLayout, newton3);
  ASSERT_THROW(container.computeInteractions(&traversal), autopas::utils::ExceptionHandler::AutoPasException);
  container.addParticle({{3.2, 3., 3.}, {}, 10});
  container.addParticle({{3.8, 3., 3.}, {}, 20});
  container.addParticle({{5.4, 3., 3.}, {}, 30});
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, {{10, {20}}, {20, {10}}, {30, {}}});

  for (auto &p : container) {
    if (p.getID() == 30) p.setR({4.7, 3., 3.});
  }
  ASSERT_TRUE(container.updateContainer(false).empty());
  const NeighborRows moved{{10, {20}}, {20, {10, 30}}, {30, {20}}};
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, moved);
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, moved);
}

// Add particles until we observe that particle 10 has changed address. The old Verlet list
// must reject traversal. After cleanup and rebuilding, each of the three owners has two neighbors.
// TODO: Add extensive line by line comments
TEST_P(VerletListsReferencesTest, testReferencesAfterGrowth) {
  Backend container(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam());
  MPairwiseFunctor functor;
  PairTraversal traversal(functor, dataLayout, newton3);
  container.addParticle({{3.2, 3., 3.}, {}, 10});
  container.addParticle({{3.8, 3., 3.}, {}, 20});
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, {{10, {20}}, {20, {10}}});

  const auto firstOwnerAddress = [&] {
    const auto owner = container.begin(autopas::IteratorBehavior::owned);
    EXPECT_EQ(owner->getID(), 10ul);
    return reinterpret_cast<std::uintptr_t>(&*owner);
  };
  const auto original = firstOwnerAddress();
  container.addParticle({{3.5, 3.3, 3.}, {}, 30});
  unsigned long haloID = 100;
  while (firstOwnerAddress() == original) {
    ASSERT_LT(haloID, 1024ul);
    container.addHaloParticle({{.95, 2., 2.}, {}, haloID++, autopas::OwnershipState::halo});
  }
  ASSERT_THROW(container.computeInteractions(&traversal), autopas::utils::ExceptionHandler::AutoPasException);
  ASSERT_TRUE(container.updateContainer(false).empty());
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, {{10, {20, 30}}, {20, {10, 30}}, {30, {10, 20}}});
  // With Newton3 disabled, each of the three owners visits both neighbors: six directed calls.
  EXPECT_CALL(functor, AoSFunctor(::testing::_, ::testing::_, false)).Times(6);
  container.computeInteractions(&traversal);
}

// Erasing the interleaved halo shifts vector slots and invalidates the list. Marking owner 20
// as a dummy preserves its slot, so owners 10 and 30 can still interact through the existing list.
// TODO: Add extensive line by line comments
TEST_P(VerletListsReferencesTest, testReferencesAfterDeletion) {
  Backend container(boxMin, boxMax, cutoff, skin, Backend::VerletSoA, GetParam());
  MPairwiseFunctor functor;
  PairTraversal traversal(functor, dataLayout, newton3);
  container.addParticle({{3.1, 3., 3.}, {}, 10});
  container.addHaloParticle({{.95, 3., 3.}, {}, 11, autopas::OwnershipState::halo});
  container.addParticle({{3.3, 3., 3.}, {}, 20});
  container.addParticle({{3.7, 3., 3.}, {}, 30});
  container.rebuildNeighborLists(&traversal);

  container.deleteHaloParticles();
  ASSERT_THROW(container.computeInteractions(&traversal), autopas::utils::ExceptionHandler::AutoPasException);
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, {{10, {20, 30}}, {20, {10, 30}}, {30, {10, 20}}});

  auto deleted = container.begin();
  while (deleted.isValid() and deleted->getID() != 20) ++deleted;
  ASSERT_TRUE(deleted.isValid());
  const auto *slot = &*deleted;
  const auto row = container.getParticleIndex().at(slot);
  EXPECT_FALSE(container.deleteParticle(*deleted));
  ASSERT_TRUE(slot->isDummy());
  ASSERT_EQ(container.getParticleIndex().at(slot), row);
  // Existing rows can still present dummy neighbors to the force functor.
  EXPECT_CALL(functor, AoSFunctor(::testing::_, ::testing::_, false)).Times(::testing::AnyNumber());
  const auto first = ::testing::Property(&ParticleFP64::getID, 10ul);
  const auto last = ::testing::Property(&ParticleFP64::getID, 30ul);
  EXPECT_CALL(functor, AoSFunctor(first, last, false));
  EXPECT_CALL(functor, AoSFunctor(last, first, false));
  container.computeInteractions(&traversal);
  // Physically remove the dummy. The next rebuild must contain only the surviving owners, 10 and 30.
  ASSERT_TRUE(container.updateContainer(false).empty());
  ASSERT_THROW(container.computeInteractions(&traversal), autopas::utils::ExceptionHandler::AutoPasException);
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, {{10, {30}}, {30, {10}}});
  container.deleteAllParticles();
  container.rebuildNeighborLists(&traversal);
  expectNeighborRows(container, {});
}

void VerletListsReferencesTest::checkReturningPeriodicHalo(VerletParticleOrder order, int mortonGridLevel) const {
  MolecularBackend container(boxMin, boxMax, cutoff, skin, MolecularBackend::VerletSoA, GetParam(), order,
                             mortonGridLevel);
  // Model the lower x subdomain [1, 6) of a periodic box [1, 11). The remote owner at x=10.8 has an image at x=0.8.
  Molecule remoteOwner{{10.8, 3., 3.}, {}, 30};
  const auto periodicImage = [&remoteOwner]() {
    constexpr double periodX = 2. * (boxMax[0] - boxMin[0]);
    Molecule image = remoteOwner;
    image.addR({-periodX, 0., 0.});
    image.setOwnershipState(autopas::OwnershipState::halo);
    return image;
  };
  std::vector<Molecule> reference{{{1.82, 3., 3.}, {}, 10}, {{1.34, 3.4, 3.}, {}, 20}, periodicImage()};
  container.addParticle(reference[0]);
  container.addParticle(reference[1]);
  container.addHaloParticle(reference[2]);

  ATMFunctorType<> atm(cutoff);
  atm.setParticleProperties(.004);
  autopas::VLListIterationTraversal<MolecularBackend::ParticleCellType, ATMFunctorType<>> traversal(atm, dataLayout,
                                                                                                    newton3);
  // The halo was inserted last. Move this specific particle before checking its slot during list reuse.
  const int maxRebuilds = order == VerletParticleOrder::random ? maxShuffleRebuilds : 1;
  std::vector<unsigned long> orderAfterRebuild;
  for (int attempt = 0; attempt < maxRebuilds; ++attempt) {
    container.rebuildNeighborLists(&traversal);
    orderAfterRebuild = physicalOrder(container);
    ASSERT_EQ(orderAfterRebuild.size(), reference.size());
    if (orderAfterRebuild.back() != remoteOwner.getID()) break;
  }
  ASSERT_NE(orderAfterRebuild.back(), remoteOwner.getID());
  const auto indexAfterRebuild = container.getParticleIndex();
  const auto neighborsAfterRebuild = container.getNeighborList();
  auto halo = container.begin(autopas::IteratorBehavior::halo);
  ASSERT_TRUE(halo.isValid());
  const auto haloAddress = reinterpret_cast<std::uintptr_t>(&*halo);

  const auto computeATM = [&]() {
    atm.initTraversal();
    container.computeInteractions(&traversal);
    atm.endTraversal(newton3);
  };
  // Owner 10 and the halo are 1.02 apart: inside the list radius (1.2), outside the force cutoff (1.0).
  computeATM();
  for (auto it = container.begin(autopas::IteratorBehavior::owned); it.isValid(); ++it) {
    ASSERT_EQ(it->getF(), (std::array<double, 3>{}));
  }

  ASSERT_TRUE(container.updateContainer(/*keepNeighborListsValid=*/true).empty());
  ASSERT_EQ(container.getNumberOfParticles(autopas::IteratorBehavior::dummy), 1ul);
  remoteOwner.addR({.04, 0., 0.});
  reference[2] = periodicImage();
  ASSERT_TRUE(container.updateHaloParticle(reference[2]));
  halo = container.begin(autopas::IteratorBehavior::halo);
  ASSERT_TRUE(halo.isValid());
  ASSERT_EQ(reinterpret_cast<std::uintptr_t>(&*halo), haloAddress);
  EXPECT_EQ(halo->getID(), remoteOwner.getID());
  EXPECT_EQ(halo->getR(), reference[2].getR());

  // The same list now contains an active triplet: the refreshed distance is 0.98.
  computeATM();
  EXPECT_EQ(physicalOrder(container), orderAfterRebuild);
  EXPECT_EQ(container.getParticleIndex(), indexAfterRebuild);
  EXPECT_EQ(container.getNeighborList().offsets, neighborsAfterRebuild.offsets);
  EXPECT_EQ(container.getNeighborList().indices, neighborsAfterRebuild.indices);
  atm.initTraversal();
  atm.AoSFunctor(reference[0], reference[1], reference[2], newton3);
  atm.AoSFunctor(reference[1], reference[0], reference[2], newton3);
  atm.endTraversal(newton3);
  expectOwnedForces(container, reference);
}

TEST_P(VerletListsReferencesTest, returningPeriodicHaloKeepsShuffledSlotAndUpdatesATMForces) {
  checkReturningPeriodicHalo(VerletParticleOrder::random, 0);
}

TEST_P(VerletListsReferencesTest, returningPeriodicHaloKeepsMortonSlotAndUpdatesATMForces) {
  for (int level : {0, 1}) {
    SCOPED_TRACE(::testing::Message() << "Morton grid level " << level);
    checkReturningPeriodicHalo(VerletParticleOrder::morton, level);
  }
}

// Exercise halo exchange while reusing a Verlet list. Returning halo 2 must recover its old slot
// with updated coordinates. New halo 3 goes into the buffer and must still contribute to LJ and ATM forces.
// TODO: Add extensive line by line comments

TEST_P(VerletListsReferencesTest, testHaloOwnership) {
  constexpr auto pairwise = autopas::InteractionTypeOption::pairwise;
  constexpr auto triwise = autopas::InteractionTypeOption::triwise;
  constexpr unsigned int rebuildFrequency = 10;
  const autopas::LogicHandlerInfo geometry{.boxMin = boxMin, .boxMax = boxMax, .cutoff = cutoff, .verletSkin = skin};
  const autopas::AutoTunerInfo tunerInfo{};
  auto tuners = std::make_shared<autopas::TuningManager>(tunerInfo);
  for (auto interaction : {pairwise, triwise}) {
    const std::set<autopas::Configuration> configs{
        {autopas::ContainerOption::verletListsReferences, GetParam(), autopas::TraversalOption::vl_list_iteration,
         autopas::LoadEstimatorOption::none, dataLayout, autopas::Newton3Option::disabled, interaction,
         autopas::VectorizationPatternOption::NA}};
    autopas::AutoTuner::TuningStrategiesListType strategies;
    const auto *outputSuffix = interaction == pairwise ? "2B" : "3B";
    tuners->addAutoTuner(
        std::make_unique<autopas::AutoTuner>(strategies, configs, tunerInfo, rebuildFrequency, outputSuffix),
        interaction);
  }
  autopas::LogicHandler<Molecule> handler(tuners, geometry, rebuildFrequency, "", tunerInfo.aosSortingThreshold,
                                          tunerInfo.soaSortingThreshold);
  std::array<Molecule, 4> particles{Molecule{{1.35, 3., 3.}, {}, 0}, Molecule{{1.25, 3.38, 3.02}, {}, 1},
                                    Molecule{{.85, 3.1, 3.15}, {}, 2}, Molecule{{.9, 3.53, 3.21}, {}, 3}};
  particles[2].setOwnershipState(autopas::OwnershipState::halo);
  particles[3].setOwnershipState(autopas::OwnershipState::halo);
  handler.addParticle(particles[0]);
  handler.addParticle(particles[1]);
  ASSERT_TRUE(handler.updateContainer().empty());
  handler.addHaloParticle(particles[2]);
  LJFunctorType<> lj(cutoff);
  lj.setParticleProperties(24., .16);
  ATMFunctorType<> atm(cutoff);
  atm.setParticleProperties(.004);
  handler.computeInteractionsPipeline(&lj, pairwise);
  const auto afterLJ = handler.getInteractionTimeTotals();
  EXPECT_EQ(afterLJ.rebuildCount, 1u);
  EXPECT_EQ(afterLJ.triwiseTraversal, 0L);
  EXPECT_EQ(afterLJ.rebuildPhases.listConstruction, handler.getContainer().getLastRebuildPhaseTimes().listConstruction);
  EXPECT_LE(afterLJ.rebuildPhases.listConstruction, afterLJ.rebuildTime);
  handler.computeInteractionsPipeline(&atm, triwise);
  EXPECT_EQ(handler.getInteractionTimeTotals().pairwiseTraversal, afterLJ.pairwiseTraversal);

  auto &container = handler.getContainer();
  ASSERT_EQ(container.getContainerType(), autopas::ContainerOption::verletListsReferences);
  auto halo = container.begin(autopas::IteratorBehavior::halo);
  ASSERT_TRUE(halo.isValid());
  const auto *returningSlot = &*halo;
  ASSERT_TRUE(handler.updateContainer().empty());
  ASSERT_TRUE(handler.neighborListsAreValid());
  ASSERT_TRUE(returningSlot->isDummy());
  particles[2].addR({.02, 0., 0.});
  handler.addHaloParticle(particles[2]);
  handler.addHaloParticle(particles[3]);
  halo = container.begin(autopas::IteratorBehavior::halo);
  ASSERT_TRUE(halo.isValid());
  EXPECT_EQ(&*halo, returningSlot);
  EXPECT_EQ(halo->getR(), particles[2].getR());
  ++halo;
  EXPECT_FALSE(halo.isValid());
  std::vector<unsigned long> bufferedIDs;
  for (const auto &cell : std::get<1>(handler.getParticleBuffers())) {
    for (const auto &p : cell) bufferedIDs.push_back(p.getID());
  }
  ASSERT_THAT(bufferedIDs, ::testing::ElementsAre(3ul));

  const auto resetForces = [&]() {
    for (auto iter = handler.begin(autopas::IteratorBehavior::ownedOrHalo); iter.isValid(); ++iter) iter->setF({});
    for (auto &p : particles) p.setF({});
  };
  const auto checkOwnedForces = [&]() {
    std::multiset<unsigned long> owners;
    for (auto iter = handler.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
      ASSERT_LT(iter->getID(), 2ul);
      owners.insert(iter->getID());
      for (size_t d = 0; d < 3; ++d) {
        EXPECT_NEAR(iter->getF()[d], particles[iter->getID()].getF()[d], 1e-10) << "owner " << iter->getID();
      }
    }
    EXPECT_THAT(owners, ::testing::ElementsAre(0ul, 1ul));
  };

  // Compute the expected forces by calling the same functors directly on the known pairs and triplets.
  // Agreement for each owner checks that the list and the buffer together account for the interactions.
  resetForces();
  handler.computeInteractionsPipeline(&lj, pairwise);
  for (size_t i = 0; i < 2; ++i) {
    lj.AoSFunctor(particles[i], particles[1 - i], false);
    lj.AoSFunctor(particles[i], particles[2], false);
    lj.AoSFunctor(particles[i], particles[3], false);
  }
  checkOwnedForces();

  resetForces();
  handler.computeInteractionsPipeline(&atm, triwise);
  for (size_t i = 0; i < 2; ++i) {
    atm.AoSFunctor(particles[i], particles[1 - i], particles[2], false);
    atm.AoSFunctor(particles[i], particles[1 - i], particles[3], false);
    atm.AoSFunctor(particles[i], particles[2], particles[3], false);
  }
  checkOwnedForces();
  for (auto iter = handler.begin(autopas::IteratorBehavior::halo); iter.isValid(); ++iter) {
    EXPECT_EQ(iter->getF(), (std::array<double, 3>{}));
  }
  EXPECT_TRUE(handler.neighborListsAreValid());
  const auto afterReuse = handler.getInteractionTimeTotals();
  EXPECT_EQ(afterReuse.rebuildCount, afterLJ.rebuildCount);
  EXPECT_EQ(afterReuse.rebuildTime, afterLJ.rebuildTime);
  EXPECT_EQ(afterReuse.rebuildPhases.listConstruction, afterLJ.rebuildPhases.listConstruction);
}

TEST_P(VerletListsReferencesTest, testLJForces) {
  for (const auto &[sorting, description] : forceOrderCases) {
    SCOPED_TRACE(description);
    // All three pairwise distances are below the cutoff, and the particles start with zero force. The {} between the position and ID initializes the velocity.
    // The particle’s force starts at zero through its own initialization.
    MolecularBackend container(boxMin, boxMax, cutoff, skin, MolecularBackend::VerletSoA, GetParam(), sorting.order,
                               sorting.gridLevel, sorting.gridMode, sorting.traversalOrder, sorting.neighborOrder);
    // ID 30 is inserted last and has the smallest Morton key at every tested level and cell-size factor.
    std::vector<Molecule> reference{{{3.8, 3.2, 3.1}, {}, 10}, {{3.5, 3.6, 3.4}, {}, 20}, {{3.2, 3., 3.}, {}, 30}};
    // copies all particles into the container. The container owns separate copies of the particles
    for (const auto &p : reference) container.addParticle(p);
    // create and configure the lj functor object
    LJFunctorType<> lj(cutoff);
    lj.setParticleProperties(24., .16);
    // create the Traversal object
    autopas::VLListIterationTraversal<MolecularBackend::ParticleCellType, LJFunctorType<>> traversal(lj, dataLayout, newton3);
    // rebuild the neighborLists. Each row should contain the other two particles. With Newton3 disabled, the three rows give six directed interactions.
    ASSERT_NO_FATAL_FAILURE(rebuildForForceTest(container, traversal, sorting.order));

    // initialize lj functor and compute the actual interactions via the container
    lj.initTraversal();
    container.computeInteractions(&traversal);
    lj.endTraversal(newton3);

    // Each owner receives contributions from the other two. Enumerate them directly on independent copies.
    // initialize the lj functor
    lj.initTraversal();
    // Compute forces via the copy of the particles in reference by calling LJ functor directly for each ordered pair of distinct particles.
    for (auto &center : reference) {
      for (auto &neighbor : reference) {
        if (center.getID() != neighbor.getID()) lj.AoSFunctor(center, neighbor, newton3);
      }
    }
    lj.endTraversal(newton3);
    // match each owned particle by ID and compare x,y and z components of the forces with an absolute tolerance of 1e-10
    expectOwnedForces(container, reference);
  }
}

TEST_P(VerletListsReferencesTest, testATMForces) {
  constexpr std::array<std::array<unsigned long, 4>, 3> expectedDomainOrders{{
      {30, 20, 40, 10},  // At level 1 only ID 10 lies above the y midpoint.
      {40, 30, 20, 10},  // At level 2 halo ID 40 occupies a lower x bin than the owners.
      {40, 20, 30, 10},  // At level 3 ID 20 occupies a lower z bin than ID 30.
  }};
  for (const auto &[sorting, description] : forceOrderCases) {
    SCOPED_TRACE(description);
    // create the container and the particles. All particles, including the halo particle are within the cutoff distance of each other
    MolecularBackend container(boxMin, boxMax, cutoff, skin, MolecularBackend::VerletSoA, GetParam(), sorting.order,
                               sorting.gridLevel, sorting.gridMode, sorting.traversalOrder, sorting.neighborOrder);
    std::vector<Molecule> reference{{{1.7, 3.1, 2.7}, {}, 30}, {{1.8, 3.6, 2.4}, {}, 10},
                                    {{1.7, 3., 2.1}, {}, 20},  {{.95, 3.3, 2.45}, {}, 40}};
    // set the last particle as a halo particle
    reference.back().setOwnershipState(autopas::OwnershipState::halo);
    // copies all particles into the container. The container owns separate copies of the particles
    for (const auto &p : reference) {
      if (p.isOwned()) {
        container.addParticle(p);
      } else {
        container.addHaloParticle(p);
      }
    }

    // create and configure the atm functor object
    ATMFunctorType<> atm(cutoff);
    atm.setParticleProperties(.004);
    // create the traversal object
    autopas::VLListIterationTraversal<MolecularBackend::ParticleCellType, ATMFunctorType<>> traversal(atm, dataLayout,
                                                                                                      newton3);
    // rebuild the neighborLists. Each row should contain the other three particles. With Newton3 disabled, the four rows each with 3 neighbors so 12 neighbor entries
    ASSERT_NO_FATAL_FAILURE(rebuildForForceTest(container, traversal, sorting.order));
    if (sorting.order == VerletParticleOrder::morton and sorting.gridMode == SpatialBinGridMode::domainRelative) {
      const auto &expectedOrder = expectedDomainOrders.at(sorting.gridLevel - 1);
      EXPECT_THAT(physicalOrder(container), ::testing::ElementsAreArray(expectedOrder));
    }
    // initialize atm functor and compute the actual interactions via the container
    atm.initTraversal();
    // we only have 9 atm calls because the halo particle is skipped as a center.
    container.computeInteractions(&traversal);
    atm.endTraversal(newton3);

    // Each owned center sees three unordered pairs of neighbors. Two of those pairs contain the halo.
    // initialize the functor
    atm.initTraversal();
    // Compute reference forces directly. For each owned center, visit each pair of distinct neighbors once.
    for (auto &center : reference) {
      if (not center.isOwned()) continue;
      for (size_t j = 0; j < reference.size(); ++j) {
        if (reference[j].getID() == center.getID()) continue;
        for (size_t k = j + 1; k < reference.size(); ++k) {
          if (reference[k].getID() == center.getID()) continue;
          atm.AoSFunctor(center, reference[j], reference[k], newton3);
        }
      }
    }
    atm.endTraversal(newton3);
    // match each owned particle  (the halo particle receives no update) by ID and compare x,y and z components of the forces with an absolute tolerance of 1e-10
    expectOwnedForces(container, reference);
  }
}

INSTANTIATE_TEST_SUITE_P(Generated, VerletListsReferencesTest, ::testing::Values(1.0, 2.0),
                         [](const ::testing::TestParamInfo<double> &info) {
                           return "CellSizeFactor_" + std::to_string(static_cast<int>(info.param));
                         });
