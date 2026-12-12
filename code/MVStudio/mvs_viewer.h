#ifndef MVS_VIEWER_H
#define MVS_VIEWER_H

#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include <easy3d/core/types.h>
#include <easy3d/util/logging.h>
#include <easy3d/viewer/viewer.h>

#include "../../3rd_party/sfm/progress.h"

#include "icons.h"

class Project;

namespace easy3d {
    class PointCloud;
}

// The log of the application: the text of the panel, the flag that scrolls it and the file.
// It is a base class of the viewer, so the messages of the viewer constructor reach the log too.
class MvsLog {
public:
    explicit MvsLog(const std::string& file_name);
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
    std::ofstream file_;
    std::string text_;
    bool scroll_to_bottom_ = false;
    easy3d::LogCapture capture_;
    std::streambuf* old_cout_;
    std::streambuf* old_cerr_;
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

    void init() override;
    void cleanup() override;
    void draw() override;
    void post_draw() override;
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
    bool mouse_press_event(int x, int y, int button, int modifiers) override;
    bool mouse_release_event(int x, int y, int button, int modifiers) override;
    bool mouse_drag_event(int x, int y, int dx, int dy, int button, int modifiers) override;
    bool mouse_scroll_event(int x, int y, int dx, int dy) override;
    bool key_press_event(int key, int modifiers) override;
    bool char_input_event(unsigned int codepoint) override;

    // ---- the project actions ----

    void new_project();
    void open_project_dialog();
    void save_project();
    void save_project_as();

    void add_images();
    void set_selected_image_ignored(bool ignored);
    void remove_selected_image();

    // ---- the point cloud actions ----

    void open_point_cloud_dialog();
    bool open_point_cloud(const std::string& file);
    void save_point_cloud();

    // ---- the reconstruction actions ----

    void image_matching();
    void sparse_reconstruction();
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

    /** @brief Reads the camera of every image from the sparse reconstruction. */
    void load_image_cameras();

    /** @brief Draws the wireframe of every image camera. */
    void update_cameras();

    /** @brief Moves the viewer camera to the pose of one image. */
    void look_through_image(int index);

    /** @brief Moves the camera so that the point cloud fills the window. */
    void fit_screen();

    /** @brief Writes the content of the window into an image file. */
    void snapshot_screen();

    /** @brief Deletes the models of the viewer. */
    void clear_point_cloud();

    // ---- the user interface ----

    void draw_ui();
    void draw_toolbar();
    void draw_side_panel();
    void draw_image_panel();
    void draw_render_panel();
    void draw_log_panel();
    void draw_status_bar();
    void draw_about_window();

    void load_icons();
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

    /** @brief Runs the three steps of a project, see run_project(). */
    void run_project_steps();

private:
    // the project and the point cloud
    Project* project_;
    std::string batch_project_;
    std::string project_file_;
    std::string working_directory_;
    int selected_image_;

    std::shared_ptr<easy3d::PointCloud> point_cloud_;
    easy3d::PointCloud* point_cloud_model_;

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

    // the rendering settings
    bool per_point_color_;
    float point_size_;
    easy3d::vec3 point_color_;

    // the state of the interface
    std::string status_message_;
    double status_time_;
    float progress_;
    bool busy_;
    bool show_about_;
    bool imgui_initialized_;

    // A long action runs after the frame is drawn, so that it can draw new frames while it
    // works and the user sees the progress.
    std::function<void()> pending_action_;
    double last_pump_;

    // the icons of the toolbar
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
    // the panel is drawn over its left side.
    static constexpr float kToolbarHeight = 60.0f;
    static constexpr float kPanelWidth = 300.0f;
    static constexpr float kStatusBarHeight = 26.0f;
};

#endif // MVS_VIEWER_H
