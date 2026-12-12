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


/*
 * The single progress object of the program (a singleton).
 *
 * It holds the callback of the program, the depth of the nested tasks and the
 * cancel flag. The reconstruction code only reports; it never draws anything.
 *
 * The depth (level_) counts the nested tasks. Level 0 means that no task runs.
 * A task calls push() at its start and pop() at its end. Only the two outer tasks
 * report, so an inner loop does not move the bar of the outer task.
 *
 * This class is not thread safe. Long tasks run in the main thread here.
 */
class Progress {
public:
    // A single callback receives the progress in percent: [0, 100].
    // The second argument is false when the value must move the bar only, without
    // a new text line.
    using Callback = std::function<void(std::size_t, bool)>;

    // Returns the single object. It is created on the first call, so the order of
    // static initialisation in other files does not matter.
    static Progress* instance() {
        static Progress progress;
        return &progress;
    }

    // Stops reporting and forgets the callback (call it before the program exits).
    static void terminate() {
        instance()->callback_ = nullptr;
    }

    // Sets the receiver of the progress values. An empty callback stops reporting.
    void set_callback(Callback callback) { callback_ = std::move(callback); }

    // Reports a value in percent. new_val is clamped by the callback, not here.
    // show_text asks the program to write the text of the task as well.
    void notify(std::size_t new_val, bool show_text = true) {
        // Nested tasks live inside an outer task: only the outer two report.
        if (callback_ && level_ < 2)
            callback_(new_val, show_text);
    }

    // Enters a nested task. The first task clears the cancel flag, so a new task
    // always starts uncancelled.
    void push() {
        ++level_;
        if (level_ == 1)
            clear_canceled();
    }

    // Leaves a nested task. The count never becomes negative.
    void pop() {
        if (level_ > 0)
            --level_;
    }

    // The user (or the program) asks the running task to stop. The task checks
    // is_canceled() in its loop and returns early.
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
/*
 * The progress of one loop.
 *
 * Usage: create an object with the number of steps, call next() after each step,
 * and check is_canceled() when the loop can stop early. The destructor reports
 * 100 percent, so the bar is complete when the object leaves the scope.
 *
 * A quiet logger counts the steps and the cancel flag, but it sends no value to
 * the program. This is useful for a step that must not move the bar.
 *
 * max_val is the number of steps of the loop. The step count starts at 0.
 */
class ProgressLogger {
public:
    // max_val: number of steps of the loop. task_name: text of the task, which the
    // program may show. quiet: send no progress value to the program.
    explicit ProgressLogger(std::size_t max_val = 100, const std::string& task_name = "", bool quiet = false)
        : max_val_(max_val), task_name_(task_name), quiet_(quiet) {
        Progress::instance()->push();
        if (!quiet_)
            Progress::instance()->notify(0, true);
    }

    // Reports the end of the task and leaves the nested level. The last notify(0)
    // puts the bar back to zero, so the next task starts from an empty bar.
    ~ProgressLogger() {
        Progress::instance()->notify(100, true);
        Progress::instance()->notify(0, false);
        Progress::instance()->pop();
    }

    // Sets the number of completed steps and reports the new percentage.
    void notify(std::size_t new_val, bool show_text = true) {
        cur_val_ = new_val;
        update(show_text);
    }

    // Adds one completed step and reports the new percentage.
    void next() {
        ++cur_val_;
        update(true);
    }

    // True when the user asked to stop. The caller must stop its loop.
    bool is_canceled() const { return Progress::instance()->is_canceled(); }

    // Puts the step count back to zero.
    void reset(bool show_text = true) { notify(0, show_text); }

    // Changes the number of steps of the loop and starts again from zero.
    void reset(std::size_t max_val, bool show_text = true) {
        max_val_ = max_val;
        reset(show_text);
    }

private:
    // Converts the step count into percent and reports it when the whole percent
    // changes. The last step (max_val_) cannot pass 100. The guard of steps avoids
    // a division by zero when the loop has 0 or 1 step.
    void update(bool show_text) {
        const std::size_t steps = max_val_ > 1 ? max_val_ - 1 : 1;
        const std::size_t percent = cur_val_ * 100 / steps;
        if (percent != cur_percent_) {
            cur_percent_ = percent;
            if (!quiet_)
                Progress::instance()->notify(percent < 100 ? percent : 100, show_text);
        }
    }

    std::size_t max_val_;      // number of steps of the loop
    std::string task_name_;    // text of the task (not used by this class)
    std::size_t cur_val_ = 0;  // completed steps
    std::size_t cur_percent_ = 0;  // last reported percent, to avoid repeats
    bool quiet_;               // true: count the steps, but report nothing
};

#endif
