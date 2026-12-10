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

/** Fixed storage-order settings used when creating a VerletListsReferences container. */
struct VerletParticleSorting {
  VerletParticleOrder order{VerletParticleOrder::none};           ///< Ordering applied during a list rebuild.
  SpatialBinGridMode gridMode{SpatialBinGridMode::cellRelative};  ///< Geometry used for Morton bins.
  int gridLevel{0};                                               ///< Each refinement halves the bin lengths.

  /** Compare all three settings when deciding whether a container can be reused. */
  auto operator<=>(const VerletParticleSorting &) const = default;
};

}  // namespace autopas
