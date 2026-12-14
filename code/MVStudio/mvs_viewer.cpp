/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of MVStudio.
 \endcond */

#include "mvs_viewer.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>

// The functions of the file descriptors: the capture of printf uses them.
#if defined(_WIN32)
#include <fcntl.h>
#include <io.h>
#else
#include <unistd.h>
#endif

#include <imgui.h>
#include <backends/imgui_impl_glfw.h>
#include <backends/imgui_impl_opengl3.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/fileio/image_io.h>
#include <easy3d/fileio/point_cloud_io.h>
#include <easy3d/util/dialogs.h>
#include <easy3d/util/file_system.h>
#include <easy3d/viewer/camera.h>
#include <easy3d/viewer/drawable.h>
#include <easy3d/viewer/model.h>
#include <easy3d/viewer/opengl.h>
#include <easy3d/util/string.h>
#include <easy3d/viewer/setting.h>

// Include glfw3.h after the OpenGL definitions of Easy3D.
#include <3rd_party/glfw/include/GLFW/glfw3.h>

// Only the declarations: stb reads the image size without decoding the image.
#include <3rd_party/stb/stb_image.h>

#include "dense_reconstruction.h"
#include "image_matching.h"
#include "project.h"
#include "sparse_reconstruction.h"
#include "sfm/sfm_util.h"


// This file holds the main window of MVStudio: an Easy3D viewer with an ImGui panel.
//
// The window does five things:
//  - it opens, creates and saves a project;
//  - it runs the three steps: image matching, sparse reconstruction, dense reconstruction;
//  - it shows the point cloud and the wireframe of every image camera;
//  - it shows the log, the progress and the status line;
//  - it moves the viewer camera to the pose of a chosen image.
//
// The frame is built in this order: pre_draw(), draw() (the scene), post_draw() (the panel).
// A long action does not run inside a button handler. It is stored in pending_action_ and runs
// at the end of post_draw(), so the window can draw new frames while it works.


namespace {

    // The user interface has the mouse or the keyboard: the scene must not get the event too.
    // ImGui sets these flags when the pointer is over a window or a field of the panel.
    bool imgui_wants_mouse() {
        return ImGui::GetCurrentContext() != nullptr && ImGui::GetIO().WantCaptureMouse;
    }

    // True when a field of the panel has the keyboard focus. The shortcuts of the viewer must
    // stay off then, or typing in a text field also moves the camera.
    bool imgui_wants_keyboard() {
        return ImGui::GetCurrentContext() != nullptr && ImGui::GetIO().WantCaptureKeyboard;
    }

} // namespace


// Opens the log file and sends std::cout and std::cerr into the line buffer of the log.
// The constructor runs before the constructor of easy3d::Viewer, so the messages that the
// viewer prints while it is built also reach the panel.
// The file keeps the runs of the earlier starts; each run begins with a line that holds the
// date and the time.
namespace {

// The functions of the file descriptors. Windows spells them with an underscore; the other
// systems have them in unistd.h.
#if defined(_WIN32)
int dup_fd(int fd) { return _dup(fd); }
int dup_to(int fd, int target) { return _dup2(fd, target); }
int read_fd(int fd, char* data, int size) { return _read(fd, data, size); }
int write_fd(int fd, const char* data, int size) { return _write(fd, data, size); }
void close_fd(int fd) { if (fd >= 0) _close(fd); }
#else
int dup_fd(int fd) { return ::dup(fd); }
int dup_to(int fd, int target) { return ::dup2(fd, target); }
int read_fd(int fd, char* data, int size) {
    return static_cast<int>(::read(fd, data, static_cast<std::size_t>(size)));
}
int write_fd(int fd, const char* data, int size) {
    return static_cast<int>(::write(fd, data, static_cast<std::size_t>(size)));
}
void close_fd(int fd) { if (fd >= 0) ::close(fd); }
#endif

} // namespace


MvsLog::MvsLog(const std::string& file_name)
    : file_(file_name, std::ios::out | std::ios::app)
    , capture_(text_, scroll_to_bottom_, file_)
    , old_cout_(std::cout.rdbuf(&capture_))
    , old_cerr_(std::cerr.rdbuf(&capture_))
{
    // A rule marks the start of this run, with the date and the time of the start. The file
    // keeps the runs of the earlier starts.
    easy3d::append_log(text_, file_,
        "[info] MVStudio, " + easy3d::string::from_current_time() + "\n");

    // The SfM and PMVS code writes its long messages with printf, which does not use the
    // streams that the capture took. The C streams go to a pipe, and a thread adds their
    // lines to the file of the log.
    start_console_capture();
}


// Adds a complete console line to the log file. The panel is not touched: it keeps the result
// of the steps. The bytes of printf arrive in pieces, so the end of a line waits in
// console_line_ until its newline comes.
void MvsLog::append_console_text(const char* bytes, int size) {
    if (!bytes || size <= 0)
        return;

    std::lock_guard<std::mutex> lock(easy3d::log_mutex());
    console_line_.append(bytes, static_cast<std::size_t>(size));

    std::size_t start = 0;
    std::size_t end = console_line_.find('\n', start);
    while (end != std::string::npos) {
        std::string line = console_line_.substr(start, end - start);
        start = end + 1;

        // The same cleaning as the lines of the panel. Windows may add a carriage return
        // before the newline.
        for (char& c : line) {
            if (c == '\t')
                c = ' ';
        }
        while (!line.empty() && (line.back() == ' ' || line.back() == '\r'))
            line.pop_back();

        if (!line.empty())
            file_ << "[info]  " << line << '\n' << std::flush;

        end = console_line_.find('\n', start);
    }
    console_line_.erase(0, start);
}


// Sends the C streams to a pipe. The console keeps a copy, so it shows the same text as
// before, and the reader thread adds each line to the file of the log.
void MvsLog::start_console_capture() {
    // A line of printf leaves at once, not when a buffer is full.
    std::fflush(stdout);
    std::fflush(stderr);
    std::setvbuf(stdout, nullptr, _IOLBF, 4096);
    std::setvbuf(stderr, nullptr, _IOLBF, 4096);

#if defined(_WIN32)
    if (_pipe(console_pipe_, 65536, _O_BINARY) != 0)
        return;
#else
    if (::pipe(console_pipe_) != 0)
        return;
#endif

    saved_stdout_ = dup_fd(1);
    saved_stderr_ = dup_fd(2);
    dup_to(console_pipe_[1], 1);
    dup_to(console_pipe_[1], 2);

    console_reader_ = std::thread([this] { read_console(); });
}


// Reads the pipe until it is closed. Each piece goes to the console and to the log file.
void MvsLog::read_console() {
    char buffer[4096];
    while (true) {
        const int count = read_fd(console_pipe_[0], buffer, static_cast<int>(sizeof(buffer)));
        if (count <= 0)
            break;

        if (saved_stdout_ >= 0)
            write_fd(saved_stdout_, buffer, count);

        append_console_text(buffer, count);
    }
}


// Puts the standard streams back. The file closes by itself.
MvsLog::~MvsLog() {
    // The text that still waits in the C streams goes to the pipe. Then the pipe closes, and
    // the reader thread ends after the last line.
    std::fflush(stdout);
    std::fflush(stderr);
    if (saved_stdout_ >= 0)
        dup_to(saved_stdout_, 1);
    if (saved_stderr_ >= 0)
        dup_to(saved_stderr_, 2);
    close_fd(console_pipe_[1]);
    console_pipe_[1] = -1;

    if (console_reader_.joinable())
        console_reader_.join();

    close_fd(console_pipe_[0]);
    console_pipe_[0] = -1;
    close_fd(saved_stdout_);
    close_fd(saved_stderr_);

    // The last console line may not end with a newline.
    {
        std::lock_guard<std::mutex> lock(easy3d::log_mutex());
        if (!console_line_.empty()) {
            file_ << "[info]  " << console_line_ << '\n' << std::flush;
            console_line_.clear();
        }
    }

    std::cout.rdbuf(old_cout_);
    std::cerr.rdbuf(old_cerr_);
}


// Builds the window and connects the two callbacks that keep the panel up to date.
//  - the progress callback moves the progress bar and draws a frame during a long action;
//  - the message callback trims the log and scrolls it to the end at each new line.
// The member list must keep the order of the declaration in the header.
MvsViewer::MvsViewer()
    : MvsLog("MVStudio.log")
    , easy3d::Viewer("MVStudio")
    , project_(nullptr)
    , working_directory_(".")
    , selected_image_(-1)
    , matching_done_(false)
    , sparse_done_(false)
    , point_cloud_model_(nullptr)
    , scene_radius_(0.0f)
    , point_size_(3.0f)
    , status_time_(0.0)
    , progress_(0.0f)
    , busy_(false)
    , show_about_(false)
    , imgui_initialized_(false)
    , last_pump_(0.0)
{
    set_background_color(easy3d::vec4(1.0f, 1.0f, 1.0f, 1.0f));
    show_corner_axes_ = false;

    // The toolbar and the panel cover the top and the left of the window, so the scene starts
    // below and right of them. Easy3D needs this offset to find the point under the cursor: a
    // click then makes the right point the pivot point, and the scene orbits around it.
    set_screen_offset(easy3d::vec2(kPanelWidth, kToolbarHeight));

    // The corner axes are drawn above the status bar.
    const float dpi = dpi_scaling();
    set_axes_offset(static_cast<int>(8 * dpi), static_cast<int>((kStatusBarHeight + 8) * dpi));

    camera()->setType(easy3d::Camera::PERSPECTIVE);
    camera()->setViewDirection(easy3d::vec3(0.0f, 1.0f, 0.0f));

    // The progress of a long action moves the bar; the frames keep running while it works.
    Progress::instance()->set_callback([this](std::size_t value, bool show_text) {
        (void)show_text;
        progress_ = static_cast<float>(value) / 100.0f;
        if (!busy_ || !window_)
            return;

        // Image matching runs in a hidden window, because SiftGPU needs another OpenGL
        // context. Draw the main window in its own context, then give the hidden window its
        // context back, so the work can continue.

        // A running step changes the cloud: the sparse step adds its points round by round.
        // Rebuild the model before the frame, so the new points are in the picture at once.
        // Then fit the scene: the view keeps its direction and moves along its axis only as
        // far as needed, so every point that the step just found is inside the view.
        const auto show_new_points = [this] {
            if (!point_cloud_)
                return;
            if (!point_cloud_model_ || point_cloud_model_->n_vertices() != point_cloud_->n_vertices()) {
                update_point_model();
                update_camera_scene_box();
            }
        };

        GLFWwindow* current = glfwGetCurrentContext();
        if (current == window_) {
            show_new_points();
            pump_frame();
            return;
        }

        glfwMakeContextCurrent(window_);
        show_new_points();
        pump_frame();
        glfwMakeContextCurrent(current);
    });

    // Each new line of the log goes to the panel, and the panel shows the end of the text.
    set_message_callback([this] {
        trim_log();
        scroll_to_bottom() = true;
        update();
    });
}


// Frees the resources of the window. The destructor of easy3d::Viewer calls its own
// cleanup(), not this one, so the call is here.
MvsViewer::~MvsViewer() {
    // The destructor of easy3d::Viewer calls its own cleanup(), not this one.
    cleanup();
}


// Prepares ImGui, the font and the icons, then starts the batch run when a project file was
// given on the command line.
void MvsViewer::init() {
    Viewer::init();

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;   // do not write an imgui.ini file

    // A system font, drawn at the resolution of the screen.
    // The first font that exists wins; 15 pixels is the size before the screen scale.
    float xscale = 1.0f, yscale = 1.0f;
    glfwGetWindowContentScale(window_, &xscale, &yscale);
    const float scale = std::max(1.0f, xscale);
    const char* fonts[] = {
        "/System/Library/Fonts/Supplemental/Arial.ttf",     // macOS
        "C:/Windows/Fonts/segoeui.ttf",                     // Windows
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",  // Linux
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"
    };
    for (const char* path : fonts) {
        std::ifstream file(path);
        if (!file.good())
            continue;
        if (io.Fonts->AddFontFromFileTTF(path, 15.0f * scale)) {
            io.FontGlobalScale = 1.0f / scale;
            break;
        }
    }

    ImGui::StyleColorsLight();
    ImGuiStyle& style = ImGui::GetStyle();
    style.FrameRounding = 3.0f;
    style.GrabRounding = 3.0f;
    style.FramePadding = ImVec2(6.0f, 4.0f);
    style.ItemSpacing = ImVec2(8.0f, 6.0f);
    style.Colors[ImGuiCol_WindowBg].w = 1.0f;

    ImGui_ImplGlfw_InitForOpenGL(window_, true);
    ImGui_ImplOpenGL3_Init("#version 150");
    imgui_initialized_ = true;

    load_icons();

    if (!batch_project_.empty())
        run_project(batch_project_);
}


// Destroys ImGui, the icons, the point cloud and the project. Also stops the progress
// singleton, which may still hold a callback that points to this window.
void MvsViewer::cleanup() {
    if (!window_)    // already cleaned up
        return;

    if (imgui_initialized_) {
        ImGui_ImplOpenGL3_Shutdown();
        ImGui_ImplGlfw_Shutdown();
        ImGui::DestroyContext();
        imgui_initialized_ = false;
    }

    release_icons();
    clear_point_cloud();

    if (project_) {
        delete project_;
        project_ = nullptr;
    }

    Progress::instance()->set_callback(nullptr);
    Progress::terminate();

    Viewer::cleanup();
}


// Draws the scene into the part of the window that the panel leaves free.
// The panel takes the left side and the toolbar the top, so the viewport and the scissor box
// are set to the remaining area. The camera gets the size of that area, not of the window.
void MvsViewer::draw() {
    // The toolbar, the panel and the status bar cover a part of the window. The scene is drawn
    // only in the area that is left.
    int win_w = 0, win_h = 0;
    glfwGetWindowSize(window_, &win_w, &win_h);
    int fb_w = 0, fb_h = 0;
    glfwGetFramebufferSize(window_, &fb_w, &fb_h);
    const float scale_x = win_w > 0 ? static_cast<float>(fb_w) / static_cast<float>(win_w) : 1.0f;
    const float scale_y = win_h > 0 ? static_cast<float>(fb_h) / static_cast<float>(win_h) : 1.0f;

    const int x = static_cast<int>(kPanelWidth * scale_x);
    const int y = static_cast<int>(kStatusBarHeight * scale_y);
    const int w = std::max(1, fb_w - x);
    const int h = std::max(1, fb_h - y - static_cast<int>(kToolbarHeight * scale_y));

    // the camera needs the aspect ratio of the scene area, not of the whole window
    camera()->setScreenWidthAndHeight(std::max(1, win_w - static_cast<int>(kPanelWidth)),
                                      std::max(1, win_h - static_cast<int>(kStatusBarHeight + kToolbarHeight)));

    glViewport(x, y, w, h);
    glScissor(x, y, w, h);
    glEnable(GL_SCISSOR_TEST);

    Viewer::draw();

    glDisable(GL_SCISSOR_TEST);
    glViewport(0, 0, fb_w, fb_h);
}


// Draws the panel, then runs the pending action, if any.
// The action runs after the user interface is drawn: a long action can then draw new frames
// and the user sees the progress bar move.
void MvsViewer::post_draw() {
    Viewer::post_draw();

    if (!imgui_initialized_)
        return;

    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplGlfw_NewFrame();
    ImGui::NewFrame();

    draw_ui();

    ImGui::Render();
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

    // A long action starts here, after the user interface is drawn: it can then draw new
    // frames while it works.
    if (pending_action_ && !busy_) {
        auto action = pending_action_;
        pending_action_ = nullptr;
        busy_ = true;

        last_pump_ = 0.0;
        pump_frame();

        action();

        busy_ = false;
        progress_ = 0.0f;
        update();
    }
}


// Draws one frame and shows it. It is called from the progress callback and from
// post_draw(); the 50 ms guard keeps the redraw rate low when the work calls it often.
void MvsViewer::pump_frame() {
    // One frame takes time, so draw at most one frame every 50 ms.
    const double now = glfwGetTime();
    if (now - last_pump_ < 0.05)
        return;
    last_pump_ = now;

    glfwPollEvents();
    pre_draw();
    draw();
    post_draw();
    glfwSwapBuffers(window_);
}


// Loads the nine icons of the toolbar from the resources folder.
// The folder is next to the executable, or in Contents/Resources of the macOS application
// bundle, which is where a signed bundle keeps its files.
// A missing file gives an empty icon, and the button shows its text only.
void MvsViewer::load_icons() {
    const std::string dir = easy3d::setting::resource_directory() + "/";
    icon_new_ = icons::load(dir + "new.png");
    icon_open_ = icons::load(dir + "open.png");
    icon_save_ = icons::load(dir + "save.png");
    icon_snapshot_ = icons::load(dir + "snapshot.png");
    icon_match_ = icons::load(dir + "match.png");
    icon_sparse_ = icons::load(dir + "sparse.png");
    icon_dense_ = icons::load(dir + "dense.png");
    icon_fit_ = icons::load(dir + "fit.png");
    icon_about_ = icons::load(dir + "help.png");
}


// Destroys the textures of the icons.
void MvsViewer::release_icons() {
    icons::release(icon_new_);
    icons::release(icon_open_);
    icons::release(icon_save_);
    icons::release(icon_snapshot_);
    icons::release(icon_match_);
    icons::release(icon_sparse_);
    icons::release(icon_dense_);
    icons::release(icon_fit_);
    icons::release(icon_about_);
}


// ---------------------------------------------------------------------------------------------
// the project
// ---------------------------------------------------------------------------------------------


// Asks for a file name and creates an empty project there. The folder of the file becomes the
// working directory of the dialogs. An old point cloud is removed.
void MvsViewer::new_project() {
    const std::string file = easy3d::dialog::save("Please specify where to save your project file",
        working_directory_ + "/untitled.mvsproj", { "Project file (*.mvsproj)" });
    if (file.empty())
        return;

    if (!project_)
        project_ = new Project;

    if (project_->create(file)) {
        project_file_ = file;
        working_directory_ = easy3d::file_system::parent_directory(file);
        selected_image_ = -1;
        reset_step_state();
        clear_point_cloud();
        set_status("Project created");
    }
    else
        set_status("Creating the project failed");
}


// Asks for a project file and opens it. The dialog starts in the working directory.
void MvsViewer::open_project_dialog() {
    const std::string file = easy3d::dialog::open("Open MVS project", working_directory_,
        { "Project file (*.mvsproj)" });
    if (!file.empty())
        open_project(file);
}


// Loads a project file, shows its images and reads the cameras of the last sparse step.
// Returns false when the file is already open or cannot be read.
// The point cloud of the old project is removed, because it belongs to other data.
bool MvsViewer::open_project(const std::string& file) {
    if (file == project_file_) {
        LOG(WARNING) << "project already opened" << std::endl;
        return false;
    }

    if (!project_)
        project_ = new Project;

    if (!project_->load(file)) {
        set_status("Opening the project failed");
        return false;
    }

    project_file_ = file;
    working_directory_ = easy3d::file_system::parent_directory(file);
    selected_image_ = -1;
    reset_step_state();
    clear_point_cloud();
    load_image_cameras();
    LOG(INFO) << "project loaded" << std::endl;
    set_status("Project loaded");
    return true;
}


// Saves the project into its own file. Without a file it calls save_project_as().
void MvsViewer::save_project() {
    if (!project_) {
        LOG(WARNING) << "please create a project first" << std::endl;
        return;
    }

    if (project_file_.empty() || !easy3d::file_system::is_file(project_file_)) {
        save_project_as();
        return;
    }

    if (project_->save(project_file_)) {
        LOG(DETAIL) << "project saved" << std::endl;
        set_status("Project saved");
    }
    else
        set_status("Saving the project failed");
}


// Asks for a file name and saves the project there. The new folder becomes the working
// directory of the dialogs.
void MvsViewer::save_project_as() {
    if (!project_) {
        LOG(WARNING) << "please create a project first" << std::endl;
        return;
    }

    const std::string file = easy3d::dialog::save("Save project",
        project_file_.empty() ? working_directory_ + "/untitled.mvsproj" : project_file_,
        { "Project file (*.mvsproj)" });
    if (file.empty())
        return;

    if (project_->save(file)) {
        project_file_ = file;
        working_directory_ = easy3d::file_system::parent_directory(file);
        LOG(DETAIL) << "project saved" << std::endl;
        set_status("Project saved");
    }
    else
        set_status("Saving the project failed");
}


// Asks for a folder and adds the images that it contains to the project.
// The project refuses a folder with fewer than three images.
void MvsViewer::add_images() {
    if (!project_) {
        LOG(WARNING) << "please create a project first" << std::endl;
        return;
    }

    const std::string dir = easy3d::dialog::open_folder("Choose the folder containing the images",
        project_->project_dir);
    if (dir.empty())
        return;

    if (project_->add_images(dir)) {
        selected_image_ = -1;
        reset_step_state();
        set_status("Images added");
    }
    else
        set_status("Too few images in the folder");
}


// Sets the ignore flag of the image that the panel selected, and writes it into the project.
// An ignored image is skipped by the three steps.
void MvsViewer::set_selected_image_ignored(bool ignored) {
    if (!project_ || selected_image_ < 0 || selected_image_ >= static_cast<int>(project_->images.size()))
        return;

    project_->images[selected_image_].ignored = ignored;
    project_->set_ignore_image(project_->images[selected_image_].file, ignored);

    // The steps skip the ignored images, so the results of the earlier steps are out of date.
    reset_step_state();
}


// Removes the selected image from the list of the project, and clears the selection.
void MvsViewer::remove_selected_image() {
    if (!project_ || selected_image_ < 0 || selected_image_ >= static_cast<int>(project_->images.size()))
        return;

    project_->images.erase(project_->images.begin() + selected_image_);
    selected_image_ = -1;
    reset_step_state();
}


// ---------------------------------------------------------------------------------------------
// the point cloud
// ---------------------------------------------------------------------------------------------


// Asks for a point cloud file and opens it. The dialog starts in the working directory.
void MvsViewer::open_point_cloud_dialog() {
    const std::string file = easy3d::dialog::open("Open point cloud", working_directory_,
        { "Point cloud format (*.ply)" });
    if (!file.empty())
        open_point_cloud(file);
}


// Loads a point cloud from a file, shows it and fits the camera to it.
// Returns false when the file cannot be read.
bool MvsViewer::open_point_cloud(const std::string& file) {
    std::shared_ptr<easy3d::PointCloud> cloud = easy3d::PointCloudIO::load(file);
    if (!cloud) {
        set_status("Open failed");
        return false;
    }

    clear_point_cloud();
    point_cloud_ = cloud;
    working_directory_ = easy3d::file_system::parent_directory(file);

    update_point_model();
    fit_screen();
    set_status("File loaded");
    return true;
}


// Asks for a file name and saves the point cloud there. A colored cloud keeps its colors.
void MvsViewer::save_point_cloud() {
    if (!point_cloud_ || point_cloud_->n_vertices() == 0) {
        LOG(WARNING) << "the point cloud does not exist" << std::endl;
        return;
    }

    const std::string file = easy3d::dialog::save("Save point cloud",
        working_directory_ + "/points.ply", { "Point cloud format (*.ply)" });
    if (file.empty())
        return;

    if (easy3d::PointCloudIO::save(file, point_cloud_.get())) {
        working_directory_ = easy3d::file_system::parent_directory(file);
        set_status("File saved");
    }
    else
        set_status("Saving failed");
}


// ---------------------------------------------------------------------------------------------
// the reconstruction
// ---------------------------------------------------------------------------------------------


// The batch mode: opens a project and runs the three steps without a user click.
// The window is already open at this point, so the steps wait in pending_action_. The window
// closes by itself when the last step is done.
void MvsViewer::run_project(const std::string& file) {
    batch_project_.clear();

    if (!open_project(file)) {
        LOG(ERROR) << "cannot open project: " << file << std::endl;
        glfwSetWindowShouldClose(window_, GLFW_TRUE);
        return;
    }

    // The steps run after the first frame, so the window and the log are ready.
    pending_action_ = [this] {
        run_project_steps();
    };
}


// The three steps of a project, one after another, with a line in the log before each one.
// The dense step needs the cameras of the sparse step, so the order is fixed.
// The scene is updated after the sparse step and after the dense step, because both write
// into the same point cloud.
// Each step writes its own header line, so the log of the batch mode has the same layout as
// the log of the same steps started by hand.
void MvsViewer::run_project_steps() {
    with_legacy_context([this] {
        ImageMatching matching(project_);
        matching.apply();
    });

    if (!point_cloud_)
        point_cloud_ = std::make_shared<easy3d::PointCloud>();

    {
        SparseReconstruction sparse(project_);
        sparse.apply(point_cloud_.get());
    }
    load_image_cameras();
    update_point_model();
    update_camera_scene_box();

    {
        DenseReconstruction dense(project_);
        dense.run_pmvs(point_cloud_.get());
    }
    update_point_model();
    update_camera_scene_box();

    LOG(INFO) << "=== reconstruction finished: " << num_points() << " points ==="
              << std::endl;
    glfwSetWindowShouldClose(window_, GLFW_TRUE);
}


// Runs an action with a legacy OpenGL 2.1 context, then makes the main context current again
// and draws a frame.
// The main window is a core profile with forward compatibility, which SiftGPU cannot use: it
// compiles GLSL 1.20 shaders and calls fixed-function entry points. The hidden window has a
// compatibility profile, and its context is small, because nothing is drawn into it.
// When the legacy window cannot be made, the action still runs in the main context: it may
// fail, but the user gets the error of the action and not a silent stop.
void MvsViewer::with_legacy_context(const std::function<void()>& action) {
    // SiftGPU compiles GLSL 1.20 shaders, which a core profile does not accept. The action runs
    // in a hidden window that has a compatibility context.
    // The main window is a core profile with forward compatibility, which only OpenGL 3.0 and
    // later accept. Start from the default hints, then ask for the legacy profile.
    glfwDefaultWindowHints();
    glfwWindowHint(GLFW_VISIBLE, GLFW_FALSE);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 2);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 1);
    glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_ANY_PROFILE);
    glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_FALSE);

    GLFWwindow* legacy = glfwCreateWindow(64, 64, "MVStudio (legacy context)", nullptr, nullptr);
    if (!legacy) {
        LOG(ERROR) << "cannot create a legacy OpenGL context" << std::endl;
        action();
        return;
    }

    glfwMakeContextCurrent(legacy);
    glewInit();

    action();

    glfwMakeContextCurrent(window_);
    glfwDestroyWindow(legacy);
    update();
}


// Queues the image matching step. It needs the legacy context, so it runs inside
// with_legacy_context(), and the project is saved afterwards, because the step writes the key
// files and the match table into the project folders.
void MvsViewer::image_matching() {
    if (!project_) {
        LOG(WARNING) << "empty project" << std::endl;
        return;
    }

    pending_action_ = [this] {
        // New key points and matches make the results of the two later steps invalid.
        reset_step_state();

        with_legacy_context([this] {
            ImageMatching matching(project_);
            matching.apply();
        });
        save_project();

        // The step is done only when it wrote all of its files.
        matching_done_ = can_sparse();
        update();
    };
}


// Queues the sparse step. The view follows the first camera that sees points, and the
// remaining rounds of the step add cameras and points without moving it.
void MvsViewer::sparse_reconstruction() {
    if (!project_) {
        LOG(WARNING) << "empty project" << std::endl;
        return;
    }

    pending_action_ = [this] {
        if (!point_cloud_)
            point_cloud_ = std::make_shared<easy3d::PointCloud>();

        sparse_done_ = false;

        // The cameras of an earlier run are not the result of this run, so the scene starts
        // without them. The first camera of the run arrives from the SfM below.
        image_cameras_.assign(project_->images.size(), ImageCamera());

        SparseReconstruction sparse(project_);
        sparse.apply(point_cloud_.get(),
            [this](const std::string& file, const sfm::camera_params_t& camera) {
                show_first_view(file, camera);
            });

        // The step is done only when it wrote the bundle file.
        sparse_done_ = can_dense();

        // The cameras and the points of the whole run.
        load_image_cameras();
        update_point_model();

        // The view keeps the pose of the first points. Only the scene bounds follow the
        // points of the whole step.
        update_camera_scene_box();
    };
}


// Queues the dense step. It uses the cameras of the sparse step, so the sparse step must
// have run before it. The result replaces the points of the cloud.
void MvsViewer::dense_reconstruction() {
    if (!project_) {
        LOG(WARNING) << "empty project" << std::endl;
        return;
    }

    pending_action_ = [this] {
        if (!point_cloud_)
            point_cloud_ = std::make_shared<easy3d::PointCloud>();

        DenseReconstruction dense(project_);
        dense.run_pmvs(point_cloud_.get());

        // The view stays where the sparse step left it. Only the scene bounds follow the new
        // points, so they are inside the near and far planes.
        update_point_model();
        update_camera_scene_box();
    };
}


// ---------------------------------------------------------------------------------------------
// the scene
// ---------------------------------------------------------------------------------------------


// Computes the bounds of the scene from the body of the cloud and the camera centers.
// A reconstruction can hold a few points far away from the rest, for example a point that two
// images with a short baseline triangulated badly. The bounding box of the cloud includes such
// a point, the view then fits a huge scene, and the result is that the points look like a dot
// and all the camera wireframes squeeze together at one spot. So the bounds keep the points
// within three times the median distance to the median point, and always the camera centers.
void MvsViewer::update_scene_box() {
    scene_box_.clear();
    scene_radius_ = 0.0f;
    if (!point_cloud_ || point_cloud_->n_vertices() == 0)
        return;

    const std::vector<easy3d::vec3>& pts = point_cloud_->points();

    // The median point is a robust center: a far point does not move it.
    easy3d::vec3 center(0.0f);
    std::vector<float> values(pts.size());
    for (int axis = 0; axis < 3; ++axis) {
        for (std::size_t i = 0; i < pts.size(); ++i)
            values[i] = pts[i][axis];
        const auto mid = values.begin() + values.size() / 2;
        std::nth_element(values.begin(), mid, values.end());
        center[axis] = *mid;
    }

    // The median distance says how far the body of the cloud reaches.
    std::vector<float> distances(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i)
        distances[i] = easy3d::length(pts[i] - center);
    const auto mid = distances.begin() + distances.size() / 2;
    std::nth_element(distances.begin(), mid, distances.end());
    const float limit = 3.0f * *mid;

    // The radius reaches the farthest point, so the near and far planes hold every point, even
    // one outside the body of the scene. The box itself keeps only the body, so the view and the
    // camera wireframes are not sized by one far point.
    for (const easy3d::vec3& p : pts) {
        const float distance = easy3d::length(p - center);
        scene_radius_ = std::max(scene_radius_, distance);
        if (distance <= limit)
            scene_box_.add_point(p);
    }

    // The cameras belong to the scene too, even where the cloud is thin.
    for (const ImageCamera& camera : image_cameras_) {
        if (!camera.valid)
            continue;
        const easy3d::vec3 c = -easy3d::transpose(camera.R) * camera.t;
        scene_radius_ = std::max(scene_radius_, easy3d::length(c - center));
        scene_box_.add_point(c);
    }
}


// Rebuilds the model that the viewer draws: one drawable for the points, plus the camera
// wireframes. The old model is deleted first.
// The model copies the positions, so the point cloud of the project stays the owner of the
// data, and a new step can replace it without touching the scene.
void MvsViewer::update_point_model() {
    if (point_cloud_model_) {
        delete_model(point_cloud_model_);
        point_cloud_model_ = nullptr;
    }

    if (!point_cloud_ || point_cloud_->n_vertices() == 0) {
        scene_box_.clear();
        update();
        return;
    }

    easy3d::PointCloud* model = new easy3d::PointCloud();
    model->set_name("point cloud");
    for (auto v : point_cloud_->vertices())
        model->add_vertex(point_cloud_->position(v));

    // One drawable holds all the points. The size and the color come from the panel.
    easy3d::PointsDrawable* points = model->add_points_drawable("points");
    points->update_vertex_buffer(model->points());
    points->set_default_color(easy3d::vec3(0, 0, 1));
    points->set_point_size(static_cast<float>(point_size_));

    // A colored cloud, from the dense step or from a file, keeps the color of each point.
    auto colors = point_cloud_->get_vertex_property<easy3d::vec3>("v:color");
    if (colors) {
        points->update_color_buffer(colors.vector());
        points->set_per_vertex_color(true);
    }

    point_cloud_model_ = model;
    add_model(model);
    update_scene_box();
    update_cameras();
    update();
}


// Gives the camera the bounds of the scene. They set the near and far planes, so a point that
// the step just found is not cut off, and the pivot point, so a rotation turns around the
// middle of the scene. The position, the direction and the field of view stay as they are.
void MvsViewer::update_camera_scene_box() {
    if (!scene_box_.initialized())
        return;

    camera_->setSceneCenter(scene_box_.center());
    camera_->setSceneRadius(scene_radius_ > 1e-6f ? scene_radius_ : 1.0f);
    update();
}


// Moves the camera so that the whole cloud fills the window. It does nothing when no model is
// shown.
void MvsViewer::fit_screen() {
    if (!point_cloud_model_)
        return;

    // The bounds of the scene leave the far points out: a fit on the whole bounding box of
    // the cloud hides a reconstruction that has a single bad point. update_point_model()
    // computes the bounds, so they exist here whenever a model is shown.
    camera_->setSceneBoundingBox(scene_box_.min(), scene_box_.max());
    camera_->showEntireScene();
    update();
}


// Places the camera at the pose of one image. The bundle camera looks along -Z and its y axis
// points up, so the view direction and the up vector come from the transpose of R, which turns
// a camera direction into a world direction. The vertical field of view comes from the focal
// length and the height of the image, so the window shows the same part of the scene.
void MvsViewer::view_from_image(int index) {
    if (index < 0 || index >= static_cast<int>(image_cameras_.size()))
        return;

    const ImageCamera& cam = image_cameras_[index];
    if (!cam.valid || cam.fy <= 0.0f || cam.height <= 0)
        return;

    const easy3d::mat3 Rt = easy3d::transpose(cam.R);
    const easy3d::vec3 center = -Rt * cam.t;
    const easy3d::vec3 direction = Rt * easy3d::vec3(0.0f, 0.0f, -1.0f);
    const easy3d::vec3 up = Rt * easy3d::vec3(0.0f, 1.0f, 0.0f);

    camera_->setPosition(center);
    camera_->setViewDirection(direction);
    // true: the position stays at the camera center of the image, as the pose requires.
    camera_->setUpVector(up, true);
    camera_->setFieldOfView(2.0f * std::atan(0.5f * cam.height / cam.fy));

    // The pivot point sits on the view axis, at the depth of the cloud. A rotation and the
    // wheel then keep this view in the middle of the window.
    float distance = 0.0f;
    if (scene_box_.initialized())
        distance = easy3d::dot(scene_box_.center() - center, direction);
    if (distance <= 0.0f)
        distance = camera_->sceneRadius() > 0.0f ? camera_->sceneRadius() : 1.0f;
    camera_->setPivotPoint(center + distance * direction);

    update();
}



// The row of the image list that holds the image with this file name, or -1. The bundle file
// and the SfM store full paths; only the name decides, so a moved project still matches.
int MvsViewer::image_row(const std::string& file) const {
    if (!project_)
        return -1;

    const std::string name = easy3d::file_system::simple_name(file);
    for (std::size_t i = 0; i < project_->images.size(); ++i) {
        if (easy3d::file_system::simple_name(project_->images[i].file) == name)
            return static_cast<int>(i);
    }
    return -1;
}


// Copies the pose and the intrinsics of one camera into the camera of an image row.
// A camera with a zero focal length is the placeholder that the bundle file writes for an
// image that the reconstruction did not place, so that row keeps no camera.
bool MvsViewer::set_image_camera(int row, const sfm::camera_params_t& camera) {
    if (!project_ || row < 0 || row >= static_cast<int>(image_cameras_.size()))
        return false;

    ImageCamera& image_camera = image_cameras_[row];
    image_camera = ImageCamera();
    if (camera.f == 0)
        return false;

    image_camera.valid = true;
    image_camera.fx = image_camera.fy = static_cast<float>(camera.f);
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c)
            image_camera.R(r, c) = static_cast<float>(camera.R[3 * r + c]);
    image_camera.t = easy3d::vec3(static_cast<float>(camera.t[0]),
        static_cast<float>(camera.t[1]), static_cast<float>(camera.t[2]));

    int width = 0, height = 0, channels = 0;
    if (stbi_info(project_->images[row].file.c_str(), &width, &height, &channels) != 0) {
        image_camera.width = width;
        image_camera.height = height;
    }
    else {
        image_camera.width = 640;
        image_camera.height = 480;
    }
    image_camera.cx = 0.5f * image_camera.width;
    image_camera.cy = 0.5f * image_camera.height;
    return true;
}


// Moves the view to the camera of an image, the moment the sparse step has its first points.
// The SfM calls it once, so the user watches the remaining rounds from that camera.
void MvsViewer::show_first_view(const std::string& image_file, const sfm::camera_params_t& camera) {
    const int row = image_row(image_file);
    if (row < 0 || !set_image_camera(row, camera))
        return;

    // The model takes the first points and the wireframe of this camera; the view then takes
    // the pose of the camera.
    update_point_model();
    view_from_image(row);
}


// Reads the pose and the intrinsics of every image from the bundle file of the sparse step.
//
// The bundle file stores the cameras in the order of the image list, and it stores no image
// names. The list file gives the names, so the code matches a camera to an image by name and
// falls back to the index when a name is missing.
// The bundle stores R (world to camera) and t, with the camera looking along -Z and y up. The
// principal point is the center of the image, and the focal length is the same for x and y.
// The image size is read from the header of the file, without decoding the pixels.
void MvsViewer::load_image_cameras() {
    image_cameras_.clear();
    if (project_)
        image_cameras_.assign(project_->images.size(), ImageCamera());

    if (!project_ || project_->images.empty())
        return;
    if (!easy3d::file_system::is_file(project_->sfm_out_file))
        return;

    std::vector<sfm::camera_params_t> cameras;
    std::vector<sfm::point_t> points;
    sfm::read_bundle_file(project_->sfm_out_file, cameras, points);

    // The bundle file stores no image names, so the list file gives the order.
    std::vector<std::string> files;
    if (easy3d::file_system::is_file(project_->sfm_list_file))
        sfm::read_list_file(project_->sfm_list_file, files);

    for (std::size_t i = 0; i < cameras.size(); ++i) {
        // A camera belongs to the image with its name, or to the image of its row without one.
        int index = i < files.size() ? image_row(files[i]) : -1;
        if (index < 0 && i < project_->images.size())
            index = static_cast<int>(i);
        if (index >= 0)
            set_image_camera(index, cameras[i]);
    }
}


// Builds the wireframe of every camera: four rays from the center and the four edges of the
// image plane, drawn in blue.
// The size of a frustum adapts to the scene and to the spacing between cameras, so the glyphs
// stay visible without covering the model when there are many cameras or a large scene.
// The drawable is reused when it exists, so the lines move with a new reconstruction.
void MvsViewer::update_cameras() {
    if (!point_cloud_model_)
        return;

    easy3d::LinesDrawable* lines = point_cloud_model_->lines_drawable("image cameras");
    if (!lines) {
        lines = point_cloud_model_->add_lines_drawable("image cameras");
        lines->set_default_color(easy3d::vec3(0.0f, 0.0f, 1.0f));
    }

    const float diagonal = scene_box_.diagonal();
    const float scene_scale = diagonal > 1e-6f ? diagonal : 1.0f;

    // Collect camera centers first so the size can be based on their spacing as well as the
    // scene extent. A fixed fraction of the scene diagonal is too large for dense camera sets.
    std::vector<easy3d::vec3> centers;
    centers.reserve(image_cameras_.size());
    for (const ImageCamera& camera : image_cameras_) {
        if (!camera.valid)
            continue;
        const easy3d::mat3 Rt = easy3d::transpose(camera.R);
        centers.push_back(-Rt * camera.t);
    }

    float size = 0.03f * scene_scale;
    if (centers.size() > 1) {
        // Use the median distance to the nearest other camera as a local scale reference.
        std::vector<float> nearest(centers.size(), std::numeric_limits<float>::max());
        for (std::size_t i = 0; i < centers.size(); ++i) {
            for (std::size_t j = i + 1; j < centers.size(); ++j) {
                const easy3d::vec3 diff = centers[i] - centers[j];
                const float d = std::sqrt(diff.x * diff.x + diff.y * diff.y + diff.z * diff.z);
                if (d < nearest[i]) nearest[i] = d;
                if (d < nearest[j]) nearest[j] = d;
            }
        }
        std::vector<float> spacing;
        spacing.reserve(nearest.size());
        for (float d : nearest) {
            if (d > 1e-6f && std::isfinite(d))
                spacing.push_back(d);
        }
        if (!spacing.empty()) {
            const std::size_t mid = spacing.size() / 2;
            std::nth_element(spacing.begin(), spacing.begin() + mid, spacing.end());
            float median = spacing[mid];
            if ((spacing.size() % 2) == 0) {
                const auto max_lower = std::max_element(spacing.begin(), spacing.begin() + mid);
                median = 0.5f * (median + *max_lower);
            }
            // Keep frusta smaller than the typical camera spacing, but within a sane range
            // relative to the scene so they neither explode nor disappear.
            const float spacing_size = 0.35f * median;
            const float min_size = 0.005f * scene_scale;
            const float max_size = 0.05f * scene_scale;
            size = std::clamp(std::min(size, spacing_size), min_size, max_size);
        }
    }
    else {
        // A single camera has no spacing reference; use a conservative scene-relative size.
        size = std::clamp(0.02f * scene_scale, 0.005f * scene_scale, 0.05f * scene_scale);
    }

    std::vector<easy3d::vec3> vertices;
    std::size_t center_index = 0;
    for (const ImageCamera& camera : image_cameras_) {
        if (!camera.valid)
            continue;

        const easy3d::mat3 Rt = easy3d::transpose(camera.R);
        const easy3d::vec3 center = centers[center_index++];

        const float u[4] = { 0.0f, static_cast<float>(camera.width),
            static_cast<float>(camera.width), 0.0f };
        const float v[4] = { 0.0f, 0.0f,
            static_cast<float>(camera.height), static_cast<float>(camera.height) };
        easy3d::vec3 corner[4];
        for (int i = 0; i < 4; ++i) {
            // The bundle camera looks along -Z, and y points up in its frame.
            const easy3d::vec3 ray((u[i] - camera.cx) / camera.fx,
                -(v[i] - camera.cy) / camera.fy, -1.0f);
            corner[i] = center + size * (Rt * ray);
        }
        for (int i = 0; i < 4; ++i) {
            vertices.push_back(center);
            vertices.push_back(corner[i]);
            vertices.push_back(corner[i]);
            vertices.push_back(corner[(i + 1) % 4]);
        }
    }

    lines->update_vertex_buffer(vertices);
    update();
}


// Deletes the model and the data of the point cloud. The cameras go with the model, because
// they live in the same model.
void MvsViewer::clear_point_cloud() {
    if (point_cloud_model_) {
        delete_model(point_cloud_model_);
        point_cloud_model_ = nullptr;
    }
    point_cloud_.reset();
    scene_box_.clear();
    scene_radius_ = 0.0f;
    update();
}


// Asks for a file name and writes the content of the window into that file.
// The pixels are read from the back buffer, so the panel is in the image too.
void MvsViewer::snapshot_screen() {
    const std::string file = easy3d::dialog::save("Please choose a file name",
        working_directory_ + "/snapshot.png", { "Image formats (*.png *.bmp)" });
    if (file.empty())
        return;

    int w = 0, h = 0;
    glfwGetFramebufferSize(window_, &w, &h);
    if (w <= 0 || h <= 0)
        return;

    std::vector<unsigned char> pixels(static_cast<std::size_t>(w) * h * 3);
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadBuffer(GL_BACK);
    glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());

    // The rows of the framebuffer start at the bottom, so the image is flipped. The format of
    // the file follows its extension.
    if (easy3d::ImageIO::save(file, pixels, w, h, 3, true))
        set_status("Snapshot saved");
    else
        set_status("Saving the snapshot failed");
}


// The number of points of the cloud, as the status bar shows it.
int MvsViewer::num_points() const {
    return point_cloud_ ? static_cast<int>(point_cloud_->n_vertices()) : 0;
}


// ---------------------------------------------------------------------------------------------
// the readiness of the three steps
// ---------------------------------------------------------------------------------------------


// Image matching needs three images at least, because the sparse step cannot start with fewer.
// The ignored images do not count: the matching skips them.
bool MvsViewer::can_match() const {
    if (!project_)
        return false;

    int used = 0;
    for (const ProjectImage& image : project_->images) {
        if (!image.ignored)
            ++used;
    }
    return used >= 3;
}


// The sparse step reads the list file, the match table and one .key file per image. It gives
// up when one of them is missing, so the button waits for all of them.
bool MvsViewer::can_sparse() {
    if (!project_ || !project_->is_valid())
        return false;
    if (!file_system::is_file(project_->sfm_list_file))
        return false;
    if (!file_system::is_file(project_->sfm_match_table_file))
        return false;

    for (const ProjectImage& image : project_->images) {
        if (image.ignored)
            continue;
        const std::string key_file = project_->sfm_keys_dir + "/" +
            file_system::base_name(image.file) + ".key";
        if (!file_system::is_file(key_file))
            return false;
    }
    return true;
}


// The dense step converts the bundle file of the sparse step into the PMVS inputs, so it can
// run only when that file exists. It also needs the image list, which gives the image names.
bool MvsViewer::can_dense() {
    if (!project_)
        return false;
    return file_system::is_file(project_->sfm_out_file) &&
           file_system::is_file(project_->sfm_list_file);
}


// The step buttons are enabled one by one: image matching, then the sparse step, then the
// dense step. A new project, another project or a change of the images clears both results,
// so the user runs the steps again on the new data. The files of an earlier run of the same
// project do not enable a step by themselves, because the results of this session are what
// the next step works on.
void MvsViewer::reset_step_state() {
    matching_done_ = false;
    sparse_done_ = false;
}


// ---------------------------------------------------------------------------------------------
// the logger and the progress
// ---------------------------------------------------------------------------------------------


// Keeps the end of the log. A long run writes many lines, and a text buffer that grows without
// limit slows the panel down. The cut is made at a line break, so no line is half removed.
void MvsViewer::trim_log() {
    // keep the last messages only
    std::string& text = log_text();
    const std::size_t max_size = 40000;
    if (text.size() > max_size) {
        std::size_t start = text.size() - max_size;
        const std::size_t new_line = text.find('\n', start);
        if (new_line != std::string::npos)
            start = new_line + 1;
        text.erase(0, start);
    }
}


// Shows a message in the status bar. A duration of 0 keeps the message until the next one.
void MvsViewer::set_status(const std::string& msg, double seconds) {
    status_message_ = msg;
    status_time_ = seconds > 0.0 ? glfwGetTime() + seconds : 0.0;
    update();
}


// ---------------------------------------------------------------------------------------------
// the events
// ---------------------------------------------------------------------------------------------


// Handles a file dropped into the window: a project file is opened, any other file is read as
// a point cloud. Only the first file counts.
bool MvsViewer::drop_event(const std::vector<std::string>& filenames) {
    if (filenames.empty())
        return false;

    const std::string& file = filenames.front();
    if (easy3d::file_system::extension(file, true) == "mvsproj")
        return open_project(file);
    return open_point_cloud(file);
}


// The four mouse handlers give the event to the scene only when the panel does not use the
// mouse. Without this test a click on a button would also rotate the scene.
bool MvsViewer::mouse_press_event(int x, int y, int button, int modifiers) {
    if (imgui_wants_mouse())
        return false;

    // Easy3D already makes the point under the cursor the pivot point on Shift + right click,
    // and shows it for a moment (see Viewer::mouse_press_event()). Shift + left click does the
    // same, because users try it first, and then moves the camera a quarter of the distance to
    // the new pivot point. The wheel zooms around that point.
    if (button == GLFW_MOUSE_BUTTON_LEFT && (modifiers & GLFW_MOD_SHIFT)) {
        Viewer::mouse_press_event(x, y, GLFW_MOUSE_BUTTON_RIGHT, modifiers);
        camera_->setPosition(camera_->position() +
            0.25f * (camera_->pivotPoint() - camera_->position()));
        update();
        return true;
    }

    return Viewer::mouse_press_event(x, y, button, modifiers);
}


bool MvsViewer::mouse_release_event(int x, int y, int button, int modifiers) {
    if (imgui_wants_mouse())
        return false;
    return Viewer::mouse_release_event(x, y, button, modifiers);
}


bool MvsViewer::mouse_drag_event(int x, int y, int dx, int dy, int button, int modifiers) {
    if (imgui_wants_mouse())
        return false;
    return Viewer::mouse_drag_event(x, y, dx, dy, button, modifiers);
}


bool MvsViewer::mouse_scroll_event(int x, int y, int dx, int dy) {
    if (imgui_wants_mouse())
        return false;
    return Viewer::mouse_scroll_event(x, y, dx, dy);
}


// The keyboard goes to the panel while a field has the focus. Otherwise Ctrl+O opens a point
// cloud and Ctrl+S saves one. Every other key goes to the viewer.
bool MvsViewer::key_press_event(int key, int modifiers) {
    if (imgui_wants_keyboard())
        return false;

    if (modifiers & GLFW_MOD_CONTROL) {
        if (key == GLFW_KEY_O) {
            open_point_cloud_dialog();
            return true;
        }
        if (key == GLFW_KEY_S) {
            save_point_cloud();
            return true;
        }
    }

    return Viewer::key_press_event(key, modifiers);
}


// Text input goes to the panel while a field has the focus, and to the viewer otherwise.
bool MvsViewer::char_input_event(unsigned int codepoint) {
    if (imgui_wants_keyboard())
        return false;
    return Viewer::char_input_event(codepoint);
}
