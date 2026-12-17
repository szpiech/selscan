#ifndef __PROGRESS_BAR_H__
#define __PROGRESS_BAR_H__

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <thread>

/// Draws the bar at current of total, over the previous one.
inline void drawProgressBar(int64_t current, int64_t total) {
    const int barWidth = 70;
    const int pos = int(barWidth * current / total);
    std::cout << "[";
    for (int i = 0; i < barWidth; ++i) std::cout << (i < pos ? '=' : i == pos ? '>' : ' ');
    std::cout << "] " << int(current * 100.0 / total) << " % (" << current << "/" << total << ")\r";
    std::cout.flush();
}

/// A progress bar on stdout for the lifetime of the object. Workers add to
/// count. Leaving the scope ends the bar's thread whether or not the work was
/// finished, so an exception can pass through.
class ProgressBar {
public:
    std::atomic<int> count{0};

    explicit ProgressBar(int total) : total(total), drawer([this] { draw(); }) {}

    ~ProgressBar() {
        {
            std::lock_guard<std::mutex> lock(m);
            ended = true;
        }
        wake.notify_one();
        drawer.join();
    }

    ProgressBar(const ProgressBar&) = delete;
    ProgressBar& operator=(const ProgressBar&) = delete;

private:
    const int total;
    bool ended = false;
    std::mutex m;
    std::condition_variable wake;
    std::thread drawer;      // last: it uses the members above

    void draw() {
        std::unique_lock<std::mutex> lock(m);
        while (!ended) {
            if (total > 0) drawProgressBar(count, total);
            wake.wait_for(lock, std::chrono::milliseconds(100), [this] { return ended; });
        }
        if (total > 0) drawProgressBar(count, total);
        std::cout << std::endl;
    }
};

#endif
