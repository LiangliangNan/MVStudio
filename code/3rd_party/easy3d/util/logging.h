/** \cond LICENSE
 * Copyright (C) 2015 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of Easy3D. If it is useful in your research/work,
 * I would be grateful if you show your appreciation by citing it:
 * ------------------------------------------------------------------
 *      Liangliang Nan.
 *      Easy3D: a lightweight, easy-to-use, and efficient C++ library
 *      for processing and rendering 3D data.
 *      Journal of Open Source Software, 6(64), 3255, 2021.
 * ------------------------------------------------------------------
 *
 * Easy3D is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License Version 3
 * as published by the Free Software Foundation.
 *
 * Easy3D is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 \endcond */


#ifndef EASY3D_UTIL_LOGGING_H
#define EASY3D_UTIL_LOGGING_H

#include <functional>
#include <mutex>
#include <iostream>
#include <sstream>
#include <streambuf>
#include <cstdlib>
#include <string>

// A small replacement of the logging of Easy3D: the messages go to the standard error.
// The library glog, which Easy3D uses, is not part of this copy.

namespace easy3d {

    /**
     * @brief The lock of the log.
     * @details The messages come from the threads of PMVS, and some of them are written to the
     *      log file by another path (the console output). All of them use this lock.
     */
    inline std::mutex& log_mutex() {
        static std::mutex mtx;
        return mtx;
    }

    enum LogSeverity {
        LOG_DETAIL,     // per image, per pair, per iteration: off unless asked for
        LOG_FILE,       // goes to the file of the log only, never to the panel
        LOG_INFO,
        LOG_WARNING,
        LOG_ERROR
    };

    /**
     * @brief True when the detail messages are written too.
     * @details Detail messages describe each image, each pair or each iteration of a step.
     *      They are off by default, because the step-level messages say enough. Set the
     *      environment variable MVSTUDIO_LOG_DETAIL to 1 to see them; they help to find the
     *      place where a step goes wrong.
     */
    inline bool detail_log() {
        static const bool on = std::getenv("MVSTUDIO_LOG_DETAIL") != nullptr;
        return on;
    }

    class LogMessage {
    public:
        explicit LogMessage(LogSeverity severity) : severity_(severity) { ++counter(); }

        // Every message starts with its level, so the log shows at a glance what is a failure.
        ~LogMessage() {
            if (severity_ == LOG_DETAIL && !detail_log())
                return;

                        const char* tag = "[info]  ";
            if (severity_ == LOG_ERROR)
                tag = "[error] ";
            else if (severity_ == LOG_WARNING)
                tag = "[warning] ";
            else if (severity_ == LOG_DETAIL)
                tag = "[detail] ";
            else if (severity_ == LOG_FILE)
                tag = "[file]  ";

            // The caller often ends the message with std::endl; that newline is dropped here,
            // because the message gets exactly one at its end.
            std::string body = stream_.str();
            while (!body.empty() && (body.back() == '\n' || body.back() == '\r'))
                body.pop_back();

            // The tag and the text must leave in one write: std::cerr is unbuffered, so every
            // '<<' flushes, and the tag would become a line of its own.
            const std::string line = std::string(tag) + body + "\n";
            std::cerr << line;
        }

        std::ostream& stream() { return stream_; }

        // the number of the messages written so far (the macro COUNTER)
        static int& counter() { static int value = 0; return value; }

    private:
        LogSeverity severity_;
        std::ostringstream stream_;
    };

    /**
     * @brief Adds a message to a log text and to a log file.
     * @details The text keeps only its last 20000 characters, so that it stays short.
     * @param text The log text, for example the text of a log panel.
     * @param log_file The file that gets the same messages.
     * @param msg The message. It goes to the text and to the file as it is.
     */
    inline void append_log(std::string& text, std::ostream& log_file, const std::string& msg) {
        text += msg;
        log_file << msg << std::flush;
        const std::size_t max_length = 20000;
        if (text.size() > max_length)
            text = text.substr(text.size() - max_length);
    }

    /**
     * @brief Collects the messages that are written to an output stream.
     * @details The messages arrive line by line. Each line goes to a text and to a log file.
     *          The text is kept short.
     */
    class LogCapture : public std::streambuf {
    public:
        /**
         * @param text The collected messages.
         * @param scroll A flag that is set when a line is added to the text.
         * @param log_file The stream that also gets the messages.
         */
        LogCapture(std::string& text, bool& scroll, std::ostream& log_file)
            : text_(text), scroll_(scroll), log_file_(log_file) {}

        /**
         * @brief Sets a function that is called after each line, for example to redraw a window
         *      that shows the text.
         */
        void set_message_callback(const std::function<void()>& callback) { on_message_ = callback; }

    protected:
        int_type overflow(int_type c) override {
            if (c == traits_type::eof())
                return traits_type::not_eof(c);
            const char ch = static_cast<char>(c);
            if (ch == '\n') {
                flush_line();
            } else {
                // The line of PMVS is built by several threads.
                std::lock_guard<std::mutex> lock(mutex());
                line_ += ch;
            }
            return c;
        }

        // A flush does not end a line, because std::cerr flushes after every '<<'. PMVS builds
        // one line from several small writes, for example "STATUS: " and then the counts; a
        // flush here would put each piece on a line of its own. Only '\n' ends a line.
        int sync() override {
            return 0;
        }

    private:
        // True when the line already starts with its level, so no level is added.
        static bool has_level_tag(const std::string& line) {
            return line.compare(0, 6, "[info]") == 0 ||
                   line.compare(0, 9, "[warning]") == 0 ||
                   line.compare(0, 7, "[error]") == 0 ||
                   line.compare(0, 8, "[detail]") == 0;
        }

        // PMVS writes its log from several threads, so guard the shared text, file and line.
        static std::mutex& mutex() { return log_mutex(); }

        void flush_line() {
            if (line_.empty())
                return;

            // One line of the log. A tab becomes a space, because a tab aligns differently in
            // each view, and the blanks at the end carry no information. A line that is empty
            // after this cleaning is not written at all.
            std::string text = line_;
            line_.clear();
            for (char& c : text) {
                if (c == '\t')
                    c = ' ';
            }
            while (!text.empty() && text.back() == ' ')
                text.pop_back();
            if (text.empty())
                return;

                        // Two kinds of line go to the file only: a line without a level, which comes from
            // the library code, and a line of LOG(FILE). The panel keeps the result of each
            // step and the messages of the application.
            std::string body = text;
            bool file_only = false;
            if (body.compare(0, 6, "[file]") == 0) {
                body = body.substr(6);
                while (!body.empty() && body.front() == ' ')
                    body.erase(0, 1);
                file_only = true;
            }
            else if (!has_level_tag(body)) {
                file_only = true;
            }

            if (file_only) {
                std::lock_guard<std::mutex> lock(mutex());
                log_file_ << "[info]  " << body << '\n' << std::flush;
                return;
            }

            std::lock_guard<std::mutex> lock(mutex());
            append_log(text_, log_file_, text + "\n");
            scroll_ = true;
            if (on_message_)
                on_message_();
        }

        std::string& text_;
        bool& scroll_;
        std::ostream& log_file_;
        std::string line_;
        std::function<void()> on_message_;
    };

} // namespace easy3d


#define LOG(severity) easy3d::LogMessage(easy3d::LOG_##severity).stream()

// Writes the message only if the condition is true.
#define LOG_IF(condition, severity) if (condition) LOG(severity)

// A check on a condition, reported through the log. easy3d logs it also in release builds, so a
// failed check does not stop the application.
#define DCHECK(condition) LOG_IF(!(condition), ERROR)

// Writes the message only the first n times this line is reached.
#define LOG_N_TIMES(n, severity) \
    if ([]() { static int times = 0; return ++times <= (n); }()) LOG(severity)

// The number of the messages written so far.
#define COUNTER (easy3d::LogMessage::counter())

#endif // EASY3D_UTIL_LOGGING_H
