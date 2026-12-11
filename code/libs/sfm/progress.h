/*
 * Progress report for long tasks.
 *
 * The reconstruction code (sfm, algo) only reports progress. The program decides
 * what to do with the value, for example move a progress bar. Set the callback
 * once at start-up with Progress::instance()->set_callback(...).
 */

#ifndef _SFM_PROGRESS_H_
#define _SFM_PROGRESS_H_

#include <cstddef>
#include <functional>
#include <string>


class Progress {
public:
    // A single callback receives the progress in percent: [0, 100].
    using Callback = std::function<void(std::size_t, bool)>;

    static Progress* instance() {
        static Progress progress;
        return &progress;
    }

    // Stops reporting and forgets the callback (call it before the program exits).
    static void terminate() {
        instance()->callback_ = nullptr;
    }

    void set_callback(Callback callback) { callback_ = std::move(callback); }

    void notify(std::size_t new_val, bool show_text = true) {
        // Nested tasks live inside an outer task: only the outer two report.
        if (callback_ && level_ < 2)
            callback_(new_val, show_text);
    }

    void push() {
        ++level_;
        if (level_ == 1)
            clear_canceled();
    }

    void pop() {
        if (level_ > 0)
            --level_;
    }

    void cancel() { canceled_ = true; }
    void clear_canceled() { canceled_ = false; }
    bool is_canceled() const { return canceled_; }

private:
    Progress() = default;

    Callback callback_;
    int level_ = 0;
    bool canceled_ = false;
};


// Reports the progress of a loop. The constructor takes the number of steps.
class ProgressLogger {
public:
    explicit ProgressLogger(std::size_t max_val = 100, const std::string& task_name = "", bool quiet = false)
        : max_val_(max_val), task_name_(task_name), quiet_(quiet) {
        Progress::instance()->push();
        if (!quiet_)
            Progress::instance()->notify(0, true);
    }

    ~ProgressLogger() {
        Progress::instance()->notify(100, true);
        Progress::instance()->notify(0, false);
        Progress::instance()->pop();
    }

    void notify(std::size_t new_val, bool show_text = true) {
        cur_val_ = new_val;
        update(show_text);
    }

    void next() {
        ++cur_val_;
        update(true);
    }

    bool is_canceled() const { return Progress::instance()->is_canceled(); }

    void reset(bool show_text = true) { notify(0, show_text); }

    void reset(std::size_t max_val, bool show_text = true) {
        max_val_ = max_val;
        reset(show_text);
    }

private:
    void update(bool show_text) {
        const std::size_t steps = max_val_ > 1 ? max_val_ - 1 : 1;
        const std::size_t percent = cur_val_ * 100 / steps;
        if (percent != cur_percent_) {
            cur_percent_ = percent;
            if (!quiet_)
                Progress::instance()->notify(percent < 100 ? percent : 100, show_text);
        }
    }

    std::size_t max_val_;
    std::string task_name_;
    std::size_t cur_val_ = 0;
    std::size_t cur_percent_ = 0;
    bool quiet_;
};

#endif
