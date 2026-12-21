// Minimal deterministic work sharing: results never depend on which thread ran a task.
#pragma once
#include <atomic>
#include <cstddef>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

// Hot loops get an AVX2 variant chosen at load time (thread sanitizer cannot host the resolver).
#if defined(__x86_64__) && !defined(__SANITIZE_THREAD__)
#define WIDE_LOOP __attribute__((target_clones("avx2", "default")))
#else
#define WIDE_LOOP
#endif

inline int g_threads = 1;

// Calls fn(index, worker) for index in [0, n), handing out blocks of `grain` indices.
template <class F>
void parallel_for(size_t n, size_t grain, F&& fn) {
    if (n == 0) return;
    size_t workers = std::min<size_t>(g_threads, (n + grain - 1) / grain);
    if (workers <= 1) {
        for (size_t i = 0; i < n; ++i) fn(i, 0);
        return;
    }
    std::atomic<size_t> next{0};
    std::exception_ptr failure;
    std::mutex failure_lock;
    auto body = [&](int w) {
        try {
            for (;;) {
                size_t b = next.fetch_add(grain);
                if (b >= n) break;
                size_t e = std::min(n, b + grain);
                for (size_t i = b; i < e; ++i) fn(i, w);
            }
        } catch (...) {
            std::lock_guard<std::mutex> hold(failure_lock);
            if (!failure) failure = std::current_exception();
            next = n;
        }
    };
    std::vector<std::thread> pool;
    for (size_t w = 1; w < workers; ++w) pool.emplace_back(body, (int)w);
    body(0);
    for (auto& t : pool) t.join();
    if (failure) std::rethrow_exception(failure);
}
