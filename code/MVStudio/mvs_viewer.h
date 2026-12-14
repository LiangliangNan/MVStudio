// The main window of MVStudio.
//
// MvsLog collects everything that is printed to std::cout and std::cerr, so the
// messages of the reconstruction reach the log panel. MvsViewer adds the Easy3D
// viewer, the ImGui interface and the actions of the toolbar.
//
// The window has three fixed areas, in logical pixels:
//  - the toolbar at the top (kToolbarHeight);
//  - the side panel at the left (kPanelWidth);
//  - the status bar at the bottom (kStatusBarHeight).
// The 3D scene keeps the whole window; the panel is drawn over its left side.

#ifndef MVS_VIEWER_H
#define MVS_VIEWER_H

#include <cstdio>
#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <thread>
#include <vector>

#include <easy3d/core/box.h>
#include <easy3d/core/types.h>
#include <easy3d/util/logging.h>
#include <easy3d/viewer/viewer.h>

#include "sfm/camera.h"
#include "sfm/progress.h"

#include "icons.h"

class Project;

namespace easy3d {
    class PointCloud;
}

// The log of the application: the text of the panel, the flag that scrolls it and the file.
// It is a base class of the viewer, so the messages of the viewer constructor reach the log too.
//
// The constructor opens the file, takes the place of the buffers of std::cout and
// std::cerr, and sends each line to the file and to text_. The destructor puts the
// old buffers back, so the capture stops.
//
// The two areas have different jobs:
//  - the panel (text_) shows the result of each step and of each action of the user;
//  - the file also gets the long text that the SfM and PMVS code writes with printf.
// The console of the program keeps that text too, so a run in a terminal reads the same.
class MvsLog {
public:
    /**
     * @brief Opens the log file, captures std::cout and std::cerr, and sends the output of
     *      printf to the file only.
     */
    explicit MvsLog(const std::string& file_name);

    /** @brief Stops the capture and puts back the streams of the program. */
    ~MvsLog();

    MvsLog(const MvsLog&) = delete;
    MvsLog& operator=(const MvsLog&) = delete;

    /** @brief Returns the text of the log, as the log panel shows it. */
    std::string& log_text() { return text_; }

    /** @brief Returns the flag that is set when a line is added. */
    bool& scroll_to_bottom() { return scroll_to_bottom_; }

    /** @brief Sets a function that is called after each line. */
    void set_message_callback(const std::function<void()>& callback) {
        capture_.set_message_callback(callback);
    }

private:
    /**
     * @brief Sends the C streams (file descriptors 1 and 2) to a pipe.
     * @details printf writes to these streams, not to std::cout. This works on Linux, macOS
     *      and Windows, so the file of the log gets the text of the SfM and PMVS code on all
     *      three systems. A thread reads the pipe.
     */
    void start_console_capture();

    /** @brief Reads the pipe of the C streams until the pipe is closed. */
    void read_console();

    /**
     * @brief Adds the bytes that printf writes to the log file.
     * @details Complete lines go to the file with a level; the rest waits in console_line_.
     *      These lines do not go to the panel, because the panel keeps the result of a step.
     */
    void append_console_text(const char* bytes, int size);

    std::ofstream file_;                 // the log file, written line by line
    std::string text_;                   // all lines, as the log panel shows them
    bool scroll_to_bottom_ = false;      // set when the panel must scroll to the last line
    easy3d::LogCapture capture_;         // replaces the stream buffers while the object lives
    std::streambuf* old_cout_;           // the buffer of std::cout before the capture
    std::streambuf* old_cerr_;           // the buffer of std::cerr before the capture
    std::string console_line_;           // the end of a console line that is not complete yet
    int console_pipe_[2] = {-1, -1};     // the pipe that gets the text of printf
    int saved_stdout_ = -1;              // the stream of printf before the capture
    int saved_stderr_ = -1;              // the stream of fprintf(stderr, ...) before the capture
    std::thread console_reader_;         // reads console_pipe_ while the log lives
};


// The MVStudio application: an Easy3D viewer with an ImGui user interface.
//
// The interface has the same parts as the original Qt application:
//  - a toolbar with the actions (project, images, reconstruction, view);
//  - a side panel with the image list, the rendering settings and the log;
//  - a status bar with the number of points, the progress and the Cancel button.
class MvsViewer
    : public MvsLog
    , public easy3d::Viewer
{
public:
    MvsViewer();
    ~MvsViewer() override;

    // ---- easy3d::Viewer ----

    /** @brief Called by Easy3D after the OpenGL context is ready: starts ImGui and loads the icons. */
    void init() override;

    /** @brief Called by Easy3D before the context is destroyed: frees the icons and ImGui. */
    void cleanup() override;

    /** @brief Called for each frame. It runs the pending action and draws the interface. */
    void draw() override;

    /** @brief Called after the scene is drawn. It runs a pending action and shows its progress. */
    void post_draw() override;

    /**
     * @brief Handles the files that the user drops on the window.
     * @details A .mvsproj file is opened as a project, a .ply file as a point cloud.
     * @param filenames The dropped paths.
     * @return true when the event is used.
     */
    bool drop_event(const std::vector<std::string>& filenames) override;

    // ---- the project ----

    /** @brief Opens a project file. */
    bool open_project(const std::string& file);

    /**
     * @brief Runs the whole reconstruction of a project, without the user interface.
     * @details The method loads the project when the window is ready, then runs image
     *      matching, sparse reconstruction and dense reconstruction one after another.
     *      The window closes when the last step is done.
     * @param file The project file.
     */
    void run_project(const std::string& file);

protected:
    // The events of the viewer. Each one first gives the event to ImGui (the panel needs the
    // mouse), then passes the unused part to the camera of Easy3D.

    bool mouse_press_event(int x, int y, int button, int modifiers) override;
    bool mouse_release_event(int x, int y, int button, int modifiers) override;
    bool mouse_drag_event(int x, int y, int dx, int dy, int button, int modifiers) override;
    bool mouse_scroll_event(int x, int y, int dx, int dy) override;
    bool key_press_event(int key, int modifiers) override;
    bool char_input_event(unsigned int codepoint) override;

    // ---- the project actions ----

    /** @brief Asks for a file name and creates an empty project there. */
    void new_project();

    /** @brief Asks for a project file and opens it. */
    void open_project_dialog();

    /** @brief Writes the project into its file, or asks for a name when it has none. */
    void save_project();

    /** @brief Asks for a file name and writes the project there. */
    void save_project_as();

    /** @brief Asks for a folder and adds the images of the folder to the project. */
    void add_images();

    /** @brief Sets the ignored flag of the selected image. An ignored image is not used. */
    void set_selected_image_ignored(bool ignored);

    /** @brief Removes the selected image from the project. The file on disk is kept. */
    void remove_selected_image();

    // ---- the point cloud actions ----

    /** @brief Asks for a point cloud file and opens it. */
    void open_point_cloud_dialog();

    /** @brief Loads a point cloud (ply or another Easy3D format) into the viewer. */
    bool open_point_cloud(const std::string& file);

    /** @brief Writes the point cloud of the scene into a file that the user names. */
    void save_point_cloud();

    // ---- the reconstruction actions ----

    /** @brief Extracts the SIFT features and matches them, then writes the keys and the matches. */
    void image_matching();

    /** @brief Runs the incremental SfM and shows the sparse points and the image cameras. */
    void sparse_reconstruction();

    /** @brief Runs PMVS on the sparse result and shows the dense point cloud. */
    void dense_reconstruction();

    /**
     * @brief Runs an action with a current OpenGL 2.1 context.
     * @details SiftGPU needs the legacy OpenGL functions, which a core profile does not offer.
     *      The action runs in a hidden window that has a compatibility context, and the main
     *      context becomes current again after it.
     * @param action The action to run.
     */
    void with_legacy_context(const std::function<void()>& action);

    // ---- the scene ----

    /** @brief Rebuilds the model of the point cloud for the viewer. */
    void update_point_model();

    /**
     * @brief Computes the bounds of the scene, which the view fits and the camera wireframes
     *      take their size from.
     * @details The bounds hold the body of the cloud and the camera centers. A reconstruction
     *      can hold a few points far from the rest, and one such point would make the scene
     *      huge: the points would then be a dot and all the cameras would overlap.
     */
    void update_scene_box();

    /** @brief Reads the camera of every image from the sparse reconstruction. */
    void load_image_cameras();

    /** @brief The row of the image list that holds the image with this file name, or -1. */
    int image_row(const std::string& file) const;

    /**
     * @brief Copies the pose and the intrinsics of one camera into a row of the image list.
     * @return false when the row has no image, or when the camera is the placeholder of an
     *      image that the reconstruction did not place (a zero focal length).
     */
    bool set_image_camera(int row, const sfm::camera_params_t& camera);

    /**
     * @brief Moves the view to the camera of an image, the moment the sparse step has its
     *      first points.
     * @details The SfM calls it once. The view then keeps that direction while the step adds
     *      more cameras and points. It does nothing when no image of the project has that
     *      name, or when the camera is a placeholder.
     */
    void show_first_view(const std::string& image_file, const sfm::camera_params_t& camera);

    /** @brief Draws the wireframe of every image camera. */
    void update_cameras();

    /**
     * @brief Gives the camera the bounds of the scene, without moving the view.
     * @details The bounds set the near and far planes and the pivot point, so the points of a
     *      running step are not cut off and a rotation turns around the middle of the scene.
     */
    void update_camera_scene_box();

    /** @brief Moves the camera so that the point cloud fills the window. */
    void fit_screen();

    /**
     * @brief Places the camera at the pose of one image, so the window shows what that image
     *      shows.
     * @details The pose and the focal length come from the bundle file. The pivot point sits
     *      on the view axis, at the depth of the point cloud, so a rotation keeps the image
     *      in the middle of the window. Does nothing when the image has no camera.
     * @param index The row of the image list.
     */
    void view_from_image(int index);


    /** @brief Writes the content of the window into an image file. */
    void snapshot_screen();

    /** @brief Deletes the models of the viewer. */
    void clear_point_cloud();

    // ---- the user interface ----

    /** @brief Draws the three areas. All input is disabled while an action runs. */
    void draw_ui();

    /** @brief Draws the bar at the top: the project buttons and the three steps. */
    void draw_toolbar();

    /** @brief Draws the panel at the left: images, rendering settings and log. */
    void draw_side_panel();

    /** @brief Draws the image list and its buttons. A click on a row selects the image. */
    void draw_image_panel();

    /** @brief Draws the settings of the point cloud: size, color and per-point color. */
    void draw_render_panel();

    /** @brief Draws the log text and keeps it scrolled to the last line. */
    void draw_log_panel();

    /** @brief Draws the bar at the bottom: the message and the progress. */
    void draw_status_bar();

    /** @brief Draws the About window. It is shown while show_about_ is true. */
    void draw_about_window();

    /** @brief Loads the icons of the toolbar from the resources folder. */
    void load_icons();

    /** @brief Frees the textures of the icons. */
    void release_icons();

    // ---- helpers ----

    /** @brief Shows a message in the status bar for a short time. */
    void set_status(const std::string& msg, double seconds = 3.0);

    /** @brief Removes the first lines of the log, so that the text keeps a given size. */
    void trim_log();

    /** @brief Draws one frame, so that the panel shows the progress. */
    void pump_frame();

    /** @brief Returns the number of points of the point cloud. */
    int num_points() const;

    /**
     * @brief True when image matching can run.
     * @details It needs a project with at least three images that are not ignored.
     */
    bool can_match() const;

    /**
     * @brief True when the image matching wrote all of its results.
     * @details It checks the image list file, the match table and one .key file for every
     *      image that is not ignored. The matching step calls it to learn whether it worked.
     */
    bool can_sparse();

    /**
     * @brief True when the sparse step wrote the bundle file that the dense step reads.
     */
    bool can_dense();

    /**
     * @brief Clears the result of both steps of this session.
     * @details The steps of the toolbar stay disabled until they run again. It is called
     *      whenever the project or its images change, because the old results no longer
     *      belong to the new data.
     */
    void reset_step_state();

    /** @brief Runs the three steps of a project, see run_project(). */
    void run_project_steps();

private:
    // the project and the point cloud
    Project* project_;              // the open project, or nullptr when no project is open
    std::string batch_project_;     // the project of run_project(), run without the user interface
    std::string project_file_;      // the path of the open project file
    std::string working_directory_; // the folder of the project, used to build the other paths
    int selected_image_;            // the row of the image list, or -1 when no row is selected

    // The result of the two steps of this session. A step button stays disabled until the step
    // before it ran and wrote its files; the files of an earlier session do not count.
    bool matching_done_;
    bool sparse_done_;

    std::shared_ptr<easy3d::PointCloud> point_cloud_;  // the data: points, colors and normals
    easy3d::PointCloud* point_cloud_model_;            // the same data as the model of the scene
    easy3d::Box3 scene_box_;                           // the bounds of the scene, see update_scene_box()
    float scene_radius_;                               // the farthest point or camera from its centre

    // The camera of one image, from the bundle file of the sparse reconstruction.
    struct ImageCamera {
        bool valid = false;
        easy3d::mat3 R;                        // world to camera rotation
        easy3d::vec3 t = easy3d::vec3(0.0f);   // translation
        float fx = 0.0f, fy = 0.0f;            // focal length, in pixels
        float cx = 0.0f, cy = 0.0f;            // principal point, in pixels
        int width = 0, height = 0;
    };
    std::vector<ImageCamera> image_cameras_;

    // the rendering settings, copied from the panel into the model
    int point_size_;                // the size of a point, in logical pixels

    // the state of the interface
    std::string status_message_;    // the text of the status bar
    double status_time_;            // the time (seconds of glfwGetTime) when status_message_ hides
    float progress_;                // the value of the progress bar, from 0 to 1
    bool busy_;                     // true while an action runs; the interface takes no input
    bool show_about_;               // true while the About window is open
    bool imgui_initialized_;        // true after init() has started ImGui

    // A long action runs after the frame is drawn, so that it can draw new frames while it
    // works and the user sees the progress.
    std::function<void()> pending_action_;  // the action that runs after this frame
    double last_pump_;                      // the time of the last frame drawn by pump_frame()

    // the icons of the toolbar, loaded as textures in init()
    Icon icon_new_;
    Icon icon_open_;
    Icon icon_save_;
    Icon icon_snapshot_;
    Icon icon_match_;
    Icon icon_sparse_;
    Icon icon_dense_;
    Icon icon_fit_;
    Icon icon_about_;

    // The areas of the user interface, in logical pixels. The scene keeps the whole window;
    // the panel is drawn over its left side. The .cpp file uses these three sizes to place
    // the toolbar, the panel, the status bar and the log.
    static constexpr float kToolbarHeight = 60.0f;    // the height of the bar at the top
    static constexpr float kPanelWidth = 300.0f;      // the width of the panel at the left
    static constexpr float kStatusBarHeight = 26.0f;  // the height of the bar at the bottom
};

#endif // MVS_VIEWER_H
