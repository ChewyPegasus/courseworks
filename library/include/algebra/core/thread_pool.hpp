#pragma once

// A minimal persistent thread pool for data-parallel loops.
//
//     ThreadPool::instance().run(jobs, [&](std::size_t i) { ... });
//
// run(jobs, f) executes f(0), ..., f(jobs - 1) on the workers and on the
// calling thread and returns when all of them are done. Jobs are claimed from
// an atomic counter, so an expensive job does not block the cheap ones. The
// workers are started once and sleep on a condition variable between calls;
// a call from inside a worker (nested parallelism) runs sequentially in the
// caller, so algorithms may use the pool without knowing about each other.
// The results must depend only on the job index, never on the thread or on
// the order of execution - every algorithm of the library that uses the pool
// produces the same answer with any number of threads, including zero.

#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace algebra {

class ThreadPool {
public:
    static ThreadPool& instance() {
        static ThreadPool pool;
        return pool;
    }

    // number of threads run() uses: the workers and the calling thread
    std::size_t threads() const { return workers_.size() + 1; }

    template<typename F>
    void run(std::size_t jobs, F&& f) {
        if (jobs == 0) return;
        if (jobs == 1 || workers_.empty() || in_worker_) {
            for (std::size_t i = 0; i < jobs; ++i) f(i);
            return;
        }
        {
            std::unique_lock lock(mutex_);
            idle_cv_.wait(lock, [&] { return idle_ == workers_.size(); });
            task_ = [&f](std::size_t i) { f(i); };
            jobs_ = jobs;
            next_.store(0, std::memory_order_relaxed);
            left_.store(jobs, std::memory_order_relaxed);
            ++generation_;
        }
        wake_cv_.notify_all();
        // The caller participates; while it does, it counts as a pool thread,
        // so a nested run() from inside a job runs sequentially instead of
        // touching the state of this run.
        in_worker_ = true;
        claim();
        in_worker_ = false;
        std::unique_lock lock(mutex_);
        idle_cv_.wait(lock, [&] { return idle_ == workers_.size() && left_.load(std::memory_order_acquire) == 0; });
        task_ = nullptr;
    }

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

private:
    ThreadPool() {
        const unsigned hw = std::thread::hardware_concurrency();
        const std::size_t n = hw > 1 ? hw - 1 : 0;
        workers_.reserve(n);
        for (std::size_t k = 0; k < n; ++k) workers_.emplace_back([this] { work(); });
    }
    ~ThreadPool() {
        {
            std::unique_lock lock(mutex_);
            stop_ = true;
        }
        wake_cv_.notify_all();
        for (auto& w : workers_) w.join();
    }

    // takes jobs until none are left; the last finished job reports completion
    void claim() {
        while (true) {
            const std::size_t i = next_.fetch_add(1, std::memory_order_relaxed);
            if (i >= jobs_) break;
            task_(i);
            if (left_.fetch_sub(1, std::memory_order_acq_rel) == 1) {
                std::unique_lock lock(mutex_);
                idle_cv_.notify_all();
            }
        }
    }

    void work() {
        in_worker_ = true;
        std::uint64_t seen = 0;
        while (true) {
            {
                std::unique_lock lock(mutex_);
                ++idle_;
                idle_cv_.notify_all();
                wake_cv_.wait(lock, [&] { return stop_ || generation_ != seen; });
                if (stop_) return;
                seen = generation_;
                --idle_;
            }
            claim();
        }
    }

    std::vector<std::thread> workers_;
    std::mutex mutex_;
    std::condition_variable wake_cv_, idle_cv_;
    std::function<void(std::size_t)> task_;
    std::size_t jobs_ = 0;
    std::atomic<std::size_t> next_{0}, left_{0};
    std::size_t idle_ = 0;
    std::uint64_t generation_ = 0;
    bool stop_ = false;
    static inline thread_local bool in_worker_ = false;
};

} // namespace algebra
