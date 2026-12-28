#include "marco/Runtime/Simulation/FailureHandler.h"
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <utility>

namespace marco::runtime {
FailureHandler::ScopedAction::ScopedAction(Action action)
    : action(std::move(action)) {
  FailureHandler::getInstance().add(*this);
}

FailureHandler::ScopedAction::~ScopedAction() {
  FailureHandler::getInstance().remove(*this);
}

FailureHandler &FailureHandler::getInstance() {
  // Never destroyed, as the mutex is still locked when the program terminates.
  static auto *instance = new FailureHandler();
  return *instance;
}

void FailureHandler::fail(const std::string &reason) {
  // Never unlocked, so that the other threads can neither fail in turn nor
  // destroy the objects used by the actions.
  mutex.lock();

  std::cerr << "Simulation terminated: " << reason << std::endl;

  while (!actions.empty()) {
    // Remove the action before its execution, so that it is not executed again
    // if it fails.
    ScopedAction *scopedAction = actions.back();
    actions.pop_back();
    scopedAction->action();
  }

  std::exit(EXIT_FAILURE);
}

void FailureHandler::add(ScopedAction &action) {
  std::lock_guard<std::recursive_mutex> lock(mutex);
  actions.push_back(&action);
}

void FailureHandler::remove(ScopedAction &action) {
  std::lock_guard<std::recursive_mutex> lock(mutex);

  actions.erase(std::remove(actions.begin(), actions.end(), &action),
                actions.end());
}
} // namespace marco::runtime
