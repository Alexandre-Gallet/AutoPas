/**
 * @file Morton.h
 */

#pragma once

#include <cassert>
#include <cstdint>

namespace autopas::utils {

/** Number of coordinate bits per axis in a 64-bit 3D Morton key. */
inline constexpr unsigned int mortonBitsPerAxis = 21;

/**
 * Encode three unsigned integer grid coordinates as a 64-bit Morton key.
 * Bit i of x, y, and z occupies key bits 3*i, 3*i+1, and 3*i+2, respectively.
 * @param x Grid coordinate on the x axis.
 * @param y Grid coordinate on the y axis.
 * @param z Grid coordinate on the z axis.
 * @pre Each coordinate is smaller than 2^21.
 * @return Interleaved coordinates in bits 0 through 62. Bit 63 is zero.
 */
[[nodiscard]] constexpr std::uint64_t mortonEncode3D(std::uint32_t x, std::uint32_t y, std::uint32_t z) {
  assert((x >> mortonBitsPerAxis) == 0 and (y >> mortonBitsPerAxis) == 0 and (z >> mortonBitsPerAxis) == 0);

  std::uint64_t key = 0;
  for (unsigned int bit = 0; bit < mortonBitsPerAxis; ++bit) {
    const std::uint64_t xBit = (x >> bit) & 1u;
    const std::uint64_t yBit = (y >> bit) & 1u;
    const std::uint64_t zBit = (z >> bit) & 1u;
    key |= xBit << (3 * bit);
    key |= yBit << (3 * bit + 1);
    key |= zBit << (3 * bit + 2);
  }
  return key;
}

}  // namespace autopas::utils
