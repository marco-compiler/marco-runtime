#include "marco/Runtime/Multithreading/ThreadPool.h"
#include "marco/Runtime/Multithreading/Options.h"
#include <cassert>

namespace marco::runtime {
ThreadPool &ThreadPool::getInstance() {
  // Never destroyed, as the program may be terminated by one of the threads,
  // which would wait for its own completion.
  static auto *instance = new ThreadPool();
  return *instance;
}
} // namespace marco::runtime

#ifdef THREADS_ENABLE

namespace {
/// Whether the current thread belongs to the pool.
thread_local bool isPoolThread = false;
} // namespace

namespace marco::runtime {
ThreadPool::ThreadPool()
    : numOfThreads(multithreading::multithreadingOptions().numOfThreads),
      activeThreads(0) {
  if (numOfThreads == 0) {
    numOfThreads = 1;
  }

  if (!multithreading::multithreadingOptions().enableMultithreading) {
    numOfThreads = 1;
  }

  for (unsigned int i = 0; i < numOfThreads; ++i) {
    threads.emplace_back(&ThreadPool::threadLoop, this);
  }
}

unsigned int ThreadPool::getNumOfThreads() const { return numOfThreads; }

void ThreadPool::threadLoop() {
  isPoolThread = true;

  while (true) {
    std::function<void()> job;

    {
      std::unique_lock<std::mutex> lock(queueMutex);

      queueCondition.wait(lock, [this] { return !jobs.empty(); });

      job = jobs.front();
      jobs.pop();

      ++activeThreads;
    }

    job();

    {
      std::lock_guard<std::mutex> lock(queueMutex);
      --activeThreads;
    }

    completionCondition.notify_all();
  }
}

void ThreadPool::async(const std::function<void()> &job) {
  {
    std::lock_guard<std::mutex> lock(queueMutex);
    jobs.push(job);
  }

  queueCondition.notify_one();
}

void ThreadPool::wait() {
  assert(!isPoolThread && "The jobs can't wait for the completion of the pool");
  std::unique_lock<std::mutex> lockGuard(queueMutex);

  completionCondition.wait(lockGuard,
                           [&] { return activeThreads == 0 && jobs.empty(); });
}
} // namespace marco::runtime

#else

namespace marco::runtime {
unsigned int ThreadPool::getNumOfThreads() const { return 1; }

void ThreadPool::async(const std::function<void()> &job) { job(); }

void ThreadPool::wait() {
  // Multithreading disabled.
  // Tasks have already completed by construction.
}
} // namespace marco::runtime

#endif // THREADS_ENABLE
