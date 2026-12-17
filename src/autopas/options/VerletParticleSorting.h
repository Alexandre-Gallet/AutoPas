/**
 * @file VerletParticleSorting.h
 */
#pragma once

#include <compare>

namespace autopas {

/** Physical ordering policy for the particle vector in VerletListsReferences. */
enum class VerletParticleOrder {
  none,    ///< Keep the existing storage order.
  random,  ///< Use a seeded random permutation to exercise reference repair.
  morton   ///< Order particles by their 3D Morton keys.
};

/** Geometry subdivided to obtain integer bin coordinates. */
enum class SpatialBinGridMode {
  cellRelative,   ///< Level zero uses one bin per linked cell.
  domainRelative  ///< Level zero uses one bin for the entire local box including its halos.
};

/** Order of the rows shared by the pairwise and triwise Verlet traversals. */
enum class VerletTraversalOrder {
  cell,    ///< Linked-cell iteration order.
  storage  ///< Physical order of particles referenced by cells.
};

/** Visit order of the neighbors within one Verlet list. */
enum class VerletNeighborOrder {
  discovery,  ///< Keep the sequence produced by the neighbor-list builder.
  storage     ///< Visit neighbors in physical particle storage order.
};

/** Ordering settings used when creating a VerletListsReferences container. */
struct VerletParticleSorting {
  VerletParticleOrder order{VerletParticleOrder::none};           ///< Ordering applied during a list rebuild.
  SpatialBinGridMode gridMode{SpatialBinGridMode::cellRelative};  ///< Geometry used for Morton bins.
  int gridLevel{0};                                               ///< Each refinement halves the bin lengths.

  /** AoS traversal row order, independent of physical particle ordering. */
  VerletTraversalOrder traversalOrder{VerletTraversalOrder::cell};

  /** Order within each row, independent of the order of the center particles. */
  VerletNeighborOrder neighborOrder{VerletNeighborOrder::discovery};

  /** Compare all settings when deciding whether a container can be reused. */
  auto operator<=>(const VerletParticleSorting &) const = default;
};

}  // namespace autopas
