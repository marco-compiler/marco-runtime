#ifndef MARCO_RUNTIME_MULTITHREADING_THREADPOOL_H
#define MARCO_RUNTIME_MULTITHREADING_THREADPOOL_H

#ifdef THREADS_ENABLE

#include <condition_variable>
#include <functional>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

namespace marco::runtime {
/// The threads shared by all the components of the simulation.
/// The jobs must not use the pool in turn, because they would wait for their
/// own completion.
class ThreadPool {
public:
  static ThreadPool &getInstance();

  ThreadPool(const ThreadPool &other) = delete;

  ThreadPool &operator=(const ThreadPool &other) = delete;

  unsigned int getNumOfThreads() const;

  void async(const std::function<void()> &job);

  void wait();

private:
  ThreadPool();

  void threadLoop();

private:
  unsigned int numOfThreads;

  // Prevents data races to the job queue.
  std::mutex queueMutex;

  // Allows threads to wait on new jobs.
  std::condition_variable queueCondition;

  // The number of busy threads.
  unsigned int activeThreads;

  // Signals the completion of all the jobs.
  std::condition_variable completionCondition;

  std::vector<std::thread> threads;
  std::queue<std::function<void()>> jobs;
};
} // namespace marco::runtime

#else

#include <functional>
#include <vector>

namespace marco::runtime {
class ThreadPool {
public:
  static ThreadPool &getInstance();

  ThreadPool(const ThreadPool &other) = delete;

  ThreadPool &operator=(const ThreadPool &other) = delete;

  unsigned int getNumOfThreads() const;

  void async(const std::function<void()> &job);

  void wait();

private:
  ThreadPool() = default;
};
} // namespace marco::runtime

#endif // THREADS_ENABLE

#endif // MARCO_RUNTIME_MULTITHREADING_THREADPOOL_H
