/**
 * @file NeighborGapLogger.cpp
 */
#include "NeighborGapLogger.h"

#include <cerrno>
#include <system_error>

#include "autopas/utils/Timer.h"
#include "spdlog/fmt/fmt.h"

void autopas::NeighborGapLogger::log(size_t iteration, size_t rebuild, std::span<const std::uint64_t> histogram) {
  if (not _file) {
    const auto separator = _outputSuffix.empty() or _outputSuffix.back() == '_' ? "" : "_";
    const auto prefix = "AutoPas_neighborGaps_" + _outputSuffix + separator + utils::Timer::getDateStamp();
    // Exclusive creation also keeps two short runs started within the same second separate.
    for (size_t attempt = 0; not _file; ++attempt) {
      const auto name = prefix + (attempt == 0 ? "" : "_" + std::to_string(attempt)) + ".csv";
      _file.reset(std::fopen(name.c_str(), "wx"));
      if (not _file and errno != EEXIST) throw std::system_error(errno, std::generic_category(), name);
    }
    fmt::print(_file.get(), "iteration,rebuild,gap_slots,count\n");
  }
  bool hasEntries = false;
  for (size_t gap = 0; gap < histogram.size(); ++gap) {
    if (histogram[gap] == 0) continue;
    fmt::print(_file.get(), "{},{},{},{}\n", iteration, rebuild, gap, histogram[gap]);
    hasEntries = true;
  }
  if (not hasEntries) fmt::print(_file.get(), "{},{},0,0\n", iteration, rebuild);
  if (std::fflush(_file.get()) != 0) throw std::system_error(errno, std::generic_category(), "Flushing neighbor gaps");
}
