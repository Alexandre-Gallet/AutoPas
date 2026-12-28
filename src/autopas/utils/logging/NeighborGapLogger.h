/**
 * @file NeighborGapLogger.h
 */
#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <span>
#include <string>

namespace autopas {

/** Sparse CSV output for reference-backed Verlet gap histograms. One file per participating AutoPas instance. */
class NeighborGapLogger {
 public:
  /** @param outputSuffix AutoPas output suffix, e.g. the MPI rank in md-flexible. */
  explicit NeighborGapLogger(const std::string &outputSuffix) : _outputSuffix(outputSuffix) {}

  /**
   * Append the nonempty bins for one successful rebuild. An empty histogram is recorded as gap 0, count 0.
   * @param iteration AutoPas iteration.
   * @param rebuild One-based rebuild number.
   * @param histogram Counts indexed by physical slot gap.
   */
  void log(size_t iteration, size_t rebuild, std::span<const std::uint64_t> histogram);

 private:
  struct FileCloser {
    void operator()(std::FILE *file) const { std::fclose(file); }
  };
  std::string _outputSuffix;
  std::unique_ptr<std::FILE, FileCloser> _file;
};
}  // namespace autopas
