/**
 * @file IttTask.h
 */

#pragma once

#ifdef AUTOPAS_ENABLE_ITT
#include <ittnotify.h>

#include <string_view>

namespace autopas::utils {

/** A synchronous ITT task on the calling thread, closed even on early return or exception. */
class IttTask {
 public:
  /** Begin a task using a previously registered name. */
  explicit IttTask(__itt_string_handle *name) {
    static auto *const domain = __itt_domain_create("AutoPas");
    _domain = domain;
    __itt_task_begin(_domain, __itt_null, __itt_null, name);
  }

  ~IttTask() { __itt_task_end(_domain); }

  IttTask(const IttTask &) = delete;
  IttTask &operator=(const IttTask &) = delete;

 private:
  __itt_domain *_domain;
};

/** Match md-flexible's timing labels without mislabeling other AutoPas functors. */
inline const char *ittTraversalName(std::string_view functorName) {
  if (functorName.starts_with("LJ")) return "LJTraversal";
  if (functorName.starts_with("AxilrodTellerMuto")) return "ATMTraversal";
  return "OtherTraversal";
}

}  // namespace autopas::utils

/** Mark the enclosing scope. The name must be stable per call site and template instantiation. */
#define AUTOPAS_ITT_TASK(name)                                          \
  static auto *const autopasIttName = __itt_string_handle_create(name); \
  const ::autopas::utils::IttTask autopasIttTask { autopasIttName }
#else
#define AUTOPAS_ITT_TASK(name)
#endif
