/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of MVStudio.
 \endcond */

#include "mvs_viewer.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>

#include <imgui.h>
#include <backends/imgui_impl_glfw.h>
#include <backends/imgui_impl_opengl3.h>

#include <easy3d/core/point_cloud.h>
#include <easy3d/core/quat.h>
#include <easy3d/fileio/image_io.h>
#include <easy3d/fileio/point_cloud_io.h>
#include <easy3d/util/dialogs.h>
#include <easy3d/util/file_system.h>
#include <easy3d/viewer/camera.h>
#include <easy3d/viewer/manipulated_camera_frame.h>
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
#include "../../3rd_party/sfm/sfm_util.h"



namespace {

    // The user interface has the mouse or the keyboard: the scene must not get the event too.
    bool imgui_wants_mouse() {
        return ImGui::GetCurrentContext() != nullptr && ImGui::GetIO().WantCaptureMouse;
    }

    bool imgui_wants_keyboard() {
        return ImGui::GetCurrentContext() != nullptr && ImGui::GetIO().WantCaptureKeyboard;
    }

} // namespace


MvsLog::MvsLog(const std::string& file_name)
    : file_(file_name, std::ios::out | std::ios::trunc)
    , capture_(text_, scroll_to_bottom_, file_)
    , old_cout_(std::cout.rdbuf(&capture_))
    , old_cerr_(std::cerr.rdbuf(&capture_))
{
    easy3d::append_log(text_, file_, "=== " + easy3d::string::from_current_time() + " ===\n");
}


MvsLog::~MvsLog() {
    std::cout.rdbuf(old_cout_);
    std::cerr.rdbuf(old_cerr_);
}


MvsViewer::MvsViewer()
    : MvsLog("MVStudio.log")
    , easy3d::Viewer("MVStudio")
    , project_(nullptr)
    , working_directory_(".")
    , selected_image_(-1)
    , point_cloud_model_(nullptr)
    , per_point_color_(true)
    , point_size_(3.0f)
    , point_color_(85.0f / 255.0f, 170.0f / 255.0f, 1.0f)
    , status_time_(0.0)
    , progress_(0.0f)
    , busy_(false)
    , show_about_(false)
    , imgui_initialized_(false)
    , last_pump_(0.0)
{
    set_background_color(easy3d::vec4(1.0f, 1.0f, 1.0f, 1.0f));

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
        GLFWwindow* current = glfwGetCurrentContext();
        if (current == window_) {
            pump_frame();
            return;
        }

        glfwMakeContextCurrent(window_);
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


MvsViewer::~MvsViewer() {
    // The destructor of easy3d::Viewer calls its own cleanup(), not this one.
    cleanup();
}


void MvsViewer::init() {
    Viewer::init();

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.IniFilename = nullptr;   // do not write an imgui.ini file

    // A system font, drawn at the resolution of the screen.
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


void MvsViewer::load_icons() {
    const std::string dir = easy3d::file_system::executable_directory() + "/resources/";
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
        clear_point_cloud();
        set_status("Project created");
    }
    else
        set_status("Creating the project failed");
}


void MvsViewer::open_project_dialog() {
    const std::string file = easy3d::dialog::open("Open MVS project", working_directory_,
        { "Project file (*.mvsproj)" });
    if (!file.empty())
        open_project(file);
}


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
    clear_point_cloud();
    load_image_cameras();
    LOG(INFO) << "project loaded" << std::endl;
    set_status("Project loaded");
    return true;
}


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
        LOG(INFO) << "project saved" << std::endl;
        set_status("Project saved");
    }
    else
        set_status("Saving the project failed");
}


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
        LOG(INFO) << "project saved" << std::endl;
        set_status("Project saved");
    }
    else
        set_status("Saving the project failed");
}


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
        set_status("Images added");
    }
    else
        set_status("Too few images in the folder");
}


void MvsViewer::set_selected_image_ignored(bool ignored) {
    if (!project_ || selected_image_ < 0 || selected_image_ >= static_cast<int>(project_->images.size()))
        return;

    project_->images[selected_image_].ignored = ignored;
    project_->set_ignore_image(project_->images[selected_image_].file, ignored);
}


void MvsViewer::remove_selected_image() {
    if (!project_ || selected_image_ < 0 || selected_image_ >= static_cast<int>(project_->images.size()))
        return;

    project_->images.erase(project_->images.begin() + selected_image_);
    selected_image_ = -1;
}


// ---------------------------------------------------------------------------------------------
// the point cloud
// ---------------------------------------------------------------------------------------------


void MvsViewer::open_point_cloud_dialog() {
    const std::string file = easy3d::dialog::open("Open point cloud", working_directory_,
        { "Point cloud format (*.ply)" });
    if (!file.empty())
        open_point_cloud(file);
}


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


void MvsViewer::run_project_steps() {
    LOG(INFO) << "=== image matching ===" << std::endl;
    with_legacy_context([this] {
        ImageMatching matching(project_);
        matching.apply();
    });

    LOG(INFO) << "=== sparse reconstruction ===" << std::endl;
    if (!point_cloud_)
        point_cloud_ = std::make_shared<easy3d::PointCloud>();
    {
        SparseReconstruction sparse(project_);
        sparse.apply(point_cloud_.get());
    }
    load_image_cameras();
    update_point_model();
    fit_screen();

    LOG(INFO) << "=== dense reconstruction ===" << std::endl;
    {
        DenseReconstruction dense(project_);
        dense.run_pmvs(point_cloud_.get());
    }
    update_point_model();
    fit_screen();

    LOG(INFO) << "=== reconstruction done: " << num_points() << " points ===" << std::endl;
    glfwSetWindowShouldClose(window_, GLFW_TRUE);
}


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


void MvsViewer::image_matching() {
    if (!project_) {
        LOG(WARNING) << "empty project" << std::endl;
        return;
    }

    pending_action_ = [this] {
        with_legacy_context([this] {
            ImageMatching matching(project_);
            matching.apply();
        });
        save_project();
        update();
    };
}


void MvsViewer::sparse_reconstruction() {
    if (!project_) {
        LOG(WARNING) << "empty project" << std::endl;
        return;
    }

    pending_action_ = [this] {
        if (!point_cloud_)
            point_cloud_ = std::make_shared<easy3d::PointCloud>();

        SparseReconstruction sparse(project_);
        sparse.apply(point_cloud_.get());

        load_image_cameras();
        update_point_model();
        fit_screen();
    };
}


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

        update_point_model();
        fit_screen();
    };
}


// ---------------------------------------------------------------------------------------------
// the scene
// ---------------------------------------------------------------------------------------------


void MvsViewer::update_point_model() {
    if (point_cloud_model_) {
        delete_model(point_cloud_model_);
        point_cloud_model_ = nullptr;
    }

    if (!point_cloud_ || point_cloud_->n_vertices() == 0) {
        update();
        return;
    }

    easy3d::PointCloud* model = new easy3d::PointCloud();
    model->set_name("point cloud");
    for (auto v : point_cloud_->vertices())
        model->add_vertex(point_cloud_->position(v));

    easy3d::PointsDrawable* points = model->add_points_drawable("points");
    points->update_vertex_buffer(model->points());
    points->set_default_color(point_color_);
    points->set_point_size(point_size_);

    auto colors = point_cloud_->get_vertex_property<easy3d::vec3>("v:color");
    if (per_point_color_ && colors) {
        points->update_color_buffer(colors.vector());
        points->set_per_vertex_color(true);
    }

    point_cloud_model_ = model;
    add_model(model);
    update_cameras();
    update();
}


void MvsViewer::fit_screen() {
    if (point_cloud_model_) {
        Viewer::fit_screen(point_cloud_model_);
        update();
    }
}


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
        int index = -1;
        if (i < files.size()) {
            const std::string name = easy3d::file_system::simple_name(files[i]);
            for (std::size_t j = 0; j < project_->images.size(); ++j) {
                if (easy3d::file_system::simple_name(project_->images[j].file) == name) {
                    index = static_cast<int>(j);
                    break;
                }
            }
        }
        if (index < 0 && i < project_->images.size())
            index = static_cast<int>(i);
        if (index < 0)
            continue;

        ImageCamera& camera = image_cameras_[index];
        camera.valid = true;
        camera.fx = camera.fy = static_cast<float>(cameras[i].f);
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c)
                camera.R(r, c) = static_cast<float>(cameras[i].R[3 * r + c]);
        camera.t = easy3d::vec3(static_cast<float>(cameras[i].t[0]),
            static_cast<float>(cameras[i].t[1]), static_cast<float>(cameras[i].t[2]));

        int width = 0, height = 0, channels = 0;
        if (stbi_info(project_->images[index].file.c_str(), &width, &height, &channels) != 0) {
            camera.width = width;
            camera.height = height;
        }
        else {
            camera.width = 640;
            camera.height = 480;
        }
        camera.cx = 0.5f * camera.width;
        camera.cy = 0.5f * camera.height;
    }
}


void MvsViewer::update_cameras() {
    if (!point_cloud_model_)
        return;

    easy3d::LinesDrawable* lines = point_cloud_model_->lines_drawable("image cameras");
    if (!lines) {
        lines = point_cloud_model_->add_lines_drawable("image cameras");
        lines->set_default_color(easy3d::vec3(0.0f, 0.0f, 1.0f));
    }

    // The frusta take a small part of the scene.
    float size = 1.0f;
    const float diagonal = point_cloud_model_->bounding_box().diagonal();
    if (diagonal > 0.0f)
        size = 0.05f * diagonal;

    std::vector<easy3d::vec3> vertices;
    for (const ImageCamera& camera : image_cameras_) {
        if (!camera.valid)
            continue;

        const easy3d::mat3 Rt = easy3d::transpose(camera.R);
        const easy3d::vec3 center = -Rt * camera.t;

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


void MvsViewer::look_through_image(int index) {
    if (index < 0 || index >= static_cast<int>(image_cameras_.size()))
        return;

    const ImageCamera& pose = image_cameras_[index];
    if (!pose.valid)
        return;

    // The bundle rotation maps world coordinates to camera coordinates.
    const easy3d::mat3 Rt = easy3d::transpose(pose.R);
    const easy3d::vec3 right = Rt * easy3d::vec3(1.0f, 0.0f, 0.0f);
    const easy3d::vec3 up = Rt * easy3d::vec3(0.0f, 1.0f, 0.0f);
    const easy3d::vec3 back = Rt * easy3d::vec3(0.0f, 0.0f, 1.0f);
    const easy3d::vec3 position = -Rt * pose.t;

    easy3d::mat3 rotation;
    rotation.set_col(0, right);
    rotation.set_col(1, up);
    rotation.set_col(2, back);
    easy3d::quat orientation;
    orientation.set_from_rotation_matrix(rotation);

    camera()->frame()->setPosition(position);
    camera()->frame()->setOrientation(orientation);
    if (pose.height > 0 && pose.fy > 0.0f)
        camera()->setFieldOfView(2.0f * std::atan(pose.height / (2.0f * pose.fy)));
    update();
}


void MvsViewer::clear_point_cloud() {
    if (point_cloud_model_) {
        delete_model(point_cloud_model_);
        point_cloud_model_ = nullptr;
    }
    point_cloud_.reset();
    update();
}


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


int MvsViewer::num_points() const {
    return point_cloud_ ? static_cast<int>(point_cloud_->n_vertices()) : 0;
}


// ---------------------------------------------------------------------------------------------
// the logger and the progress
// ---------------------------------------------------------------------------------------------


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


void MvsViewer::set_status(const std::string& msg, double seconds) {
    status_message_ = msg;
    status_time_ = seconds > 0.0 ? glfwGetTime() + seconds : 0.0;
    update();
}


// ---------------------------------------------------------------------------------------------
// the events
// ---------------------------------------------------------------------------------------------


bool MvsViewer::drop_event(const std::vector<std::string>& filenames) {
    if (filenames.empty())
        return false;

    const std::string& file = filenames.front();
    if (easy3d::file_system::extension(file, true) == "mvsproj")
        return open_project(file);
    return open_point_cloud(file);
}


bool MvsViewer::mouse_press_event(int x, int y, int button, int modifiers) {
    if (imgui_wants_mouse())
        return false;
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


bool MvsViewer::char_input_event(unsigned int codepoint) {
    if (imgui_wants_keyboard())
        return false;
    return Viewer::char_input_event(codepoint);
}
