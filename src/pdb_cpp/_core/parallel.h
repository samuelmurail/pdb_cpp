#ifndef PDB_CPP_PARALLEL_H
#define PDB_CPP_PARALLEL_H

/**
 * @file parallel.h
 * @brief Minimal std::thread-based parallel loop (no OpenMP dependency).
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace pdbcpp {

/**
 * Resolve the number of worker threads: an explicit n_threads > 0 wins, then
 * the PDB_CPP_NUM_THREADS environment variable, then the hardware count.
 */
inline unsigned resolve_thread_count(int n_threads) {
    if (n_threads > 0) {
        return static_cast<unsigned>(n_threads);
    }
    if (const char *env = std::getenv("PDB_CPP_NUM_THREADS")) {
        const int value = std::atoi(env);
        if (value > 0) {
            return static_cast<unsigned>(value);
        }
    }
    const unsigned hardware = std::thread::hardware_concurrency();
    return hardware == 0 ? 1u : hardware;
}

/**
 * Call body(i) for every i in [0, n), spread over worker threads.
 *
 * Indices are handed out in small dynamic chunks so uneven per-index cost
 * balances out. No more than n / min_per_thread threads are started, so
 * small inputs run serially. body must only write to per-index outputs.
 * The first exception thrown by body is rethrown after all threads join.
 */
template <typename Body>
void parallel_for(std::size_t n, int n_threads, std::size_t min_per_thread, Body &&body) {
    std::size_t threads = resolve_thread_count(n_threads);
    threads = std::min(threads, std::max<std::size_t>(1, n / std::max<std::size_t>(1, min_per_thread)));
    if (threads <= 1) {
        for (std::size_t i = 0; i < n; ++i) {
            body(i);
        }
        return;
    }

    constexpr std::size_t chunk = 32;
    std::atomic<std::size_t> next{0};
    std::exception_ptr error;
    std::mutex error_mutex;

    auto worker = [&]() {
        try {
            for (;;) {
                const std::size_t start = next.fetch_add(chunk);
                if (start >= n) {
                    break;
                }
                const std::size_t end = std::min(n, start + chunk);
                for (std::size_t i = start; i < end; ++i) {
                    body(i);
                }
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(error_mutex);
            if (!error) {
                error = std::current_exception();
            }
            next.store(n);  // stop handing out work
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(threads - 1);
    for (std::size_t t = 1; t < threads; ++t) {
        pool.emplace_back(worker);
    }
    worker();
    for (auto &thread : pool) {
        thread.join();
    }
    if (error) {
        std::rethrow_exception(error);
    }
}

}  // namespace pdbcpp

#endif  // PDB_CPP_PARALLEL_H
