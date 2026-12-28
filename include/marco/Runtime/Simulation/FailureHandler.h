#ifndef MARCO_RUNTIME_SIMULATION_FAILUREHANDLER_H
#define MARCO_RUNTIME_SIMULATION_FAILUREHANDLER_H

#include <functional>
#include <mutex>
#include <string>
#include <vector>

namespace marco::runtime {
/// Handles the failures that prevent the simulation from going on.
class FailureHandler {
public:
  using Action = std::function<void()>;

  /// An action to be executed if a failure happens while the object is alive.
  class ScopedAction {
  public:
    explicit ScopedAction(Action action);

    ~ScopedAction();

    ScopedAction(const ScopedAction &other) = delete;
    ScopedAction &operator=(const ScopedAction &other) = delete;

  private:
    friend class FailureHandler;

    Action action;
  };

  static FailureHandler &getInstance();

  FailureHandler(const FailureHandler &other) = delete;
  FailureHandler &operator=(const FailureHandler &other) = delete;

  /// Report the reason of the failure, execute the registered actions starting
  /// from the most recent one, and terminate the program.
  [[noreturn]] void fail(const std::string &reason);

private:
  FailureHandler() = default;

  void add(ScopedAction &action);

  void remove(ScopedAction &action);

private:
  /// Recursive because the actions may fail in turn.
  std::recursive_mutex mutex;

  std::vector<ScopedAction *> actions;
};
} // namespace marco::runtime

#endif // MARCO_RUNTIME_SIMULATION_FAILUREHANDLER_H
