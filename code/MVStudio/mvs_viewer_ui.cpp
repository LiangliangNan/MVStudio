/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of MVStudio.
 \endcond */

// The user interface of MVStudio: a toolbar, a side panel with the image list, the rendering
// settings and the log, and a status bar.

#include "mvs_viewer.h"

#include <cstdio>
#include <string>

#include <imgui.h>

#include <3rd_party/glfw/include/GLFW/glfw3.h>

#include "project.h"



namespace {

    // The flags of the three areas of the interface. Each area is a window that the user
    // cannot move, resize, scroll or hide, and that never covers the others.
    const ImGuiWindowFlags kFixedWindowFlags =
        ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoSavedSettings |
        ImGuiWindowFlags_NoBringToFrontOnFocus;

    // A vertical line between the groups of the toolbar buttons.
    //
    // The line is drawn at the current cursor position, then a space of 12 x 48 pixels keeps
    // the next button away from it. The buttons of the toolbar are 48 pixels high.
    void toolbar_separator() {
        ImGui::SameLine();
        const ImVec2 pos = ImGui::GetCursorScreenPos();
        ImGui::GetWindowDrawList()->AddLine(ImVec2(pos.x + 6.0f, pos.y + 6.0f),
                                            ImVec2(pos.x + 6.0f, pos.y + 42.0f),
                                            IM_COL32(150, 150, 150, 255));
        ImGui::Dummy(ImVec2(12.0f, 48.0f));
        ImGui::SameLine();  // the buttons after the separator stay on the same line
    }

    // A small color square that opens the color picker when the user clicks it.
    // Returns true when the color changes.
    bool color_button(const char* id, easy3d::vec3& color) {
        return ImGui::ColorEdit3(id, &color.x, ImGuiColorEditFlags_NoInputs | ImGuiColorEditFlags_NoLabel);
    }

} // namespace


// Draws the three areas of the window, in this order: toolbar, panel, status bar.
// The About window is drawn last, so it stays on top of the others.
void MvsViewer::draw_ui() {
    // No input while a computation runs.
    if (busy_)
        ImGui::BeginDisabled();

    draw_toolbar();
    draw_side_panel();
    draw_status_bar();

    if (busy_)
        ImGui::EndDisabled();

    if (show_about_)
        draw_about_window();
}


// Draws the bar at the top of the window. It holds the buttons of the project on the left,
// the three steps of the reconstruction in the middle, and the view buttons on the right.
// A button is disabled when its action cannot run: no project, or a missing earlier step.
void MvsViewer::draw_toolbar() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(0.0f, 0.0f));
    ImGui::SetNextWindowSize(ImVec2(display.x, kToolbarHeight));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.0f, 6.0f));
    ImGui::Begin("##toolbar", nullptr, kFixedWindowFlags);

    if (icons::button("##new", icon_new_, "New", true))
        new_project();

    ImGui::SameLine();
    if (icons::button("##open", icon_open_, "Open", true))
        open_project_dialog();

    // Save needs a project; New and Open always work.
    ImGui::SameLine();
    if (icons::button("##save", icon_save_, "Save", project_ != nullptr))
        save_project();

    toolbar_separator();

    // The steps need a project, and each step needs the result of the step before it.
    // A step button is inside ImGui::BeginDisabled() when its step cannot run: ImGui then
    // grays the button out and takes no click. The tooltip of the button says which result is
    // missing.
    // The action does not run here: it is stored and runs after this frame is drawn, so
    // the window can show the progress of the work.
    const auto step_button = [this](const char* id, const Icon& icon, bool ready,
                                    const char* ready_text, const char* blocked_text,
                                    const std::function<void()>& action) {
        ImGui::BeginDisabled(!ready);
        const bool clicked = icons::button(id, icon, "", true);
        ImGui::EndDisabled();

        // The label of the button is drawn here, because ImGui does not report a hover on a
        // disabled item unless the flag says so.
        if (!busy_ && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("%s", ready ? ready_text : blocked_text);

        if (clicked)
            pending_action_ = action;
    };

    step_button("##match", icon_match_, can_match(),
        "Image matching (SIFT)",
        "Image matching: needs an open project with at least 3 images",
        [this] { image_matching(); });

    ImGui::SameLine();
    // The sparse step waits for the result of this session's image matching, and the dense
    // step waits for the result of this session's sparse step.
    step_button("##sparse", icon_sparse_, matching_done_,
        "Sparse reconstruction (SfM)",
        "Sparse reconstruction: run image matching first",
        [this] { sparse_reconstruction(); });

    ImGui::SameLine();
    step_button("##dense", icon_dense_, sparse_done_,
        "Dense reconstruction (PMVS)",
        "Dense reconstruction: run sparse reconstruction first",
        [this] { dense_reconstruction(); });

    toolbar_separator();

    if (icons::button("##fit", icon_fit_, "Fit", true))
        fit_screen();

    ImGui::SameLine();
    if (icons::button("##snapshot", icon_snapshot_, "Snapshot", true))
        snapshot_screen();

    toolbar_separator();

    if (icons::button("##about", icon_about_, "About", true))
        show_about_ = true;

    ImGui::End();
    ImGui::PopStyleVar();
}


// Draws the panel at the left. It fills the height between the toolbar and the status bar,
// and holds the image list, the rendering settings and the log, from top to bottom.
void MvsViewer::draw_side_panel() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(0.0f, kToolbarHeight));
    ImGui::SetNextWindowSize(ImVec2(kPanelWidth, display.y - kToolbarHeight - kStatusBarHeight));
    ImGui::Begin("##side_panel", nullptr, kFixedWindowFlags);

    draw_image_panel();

    ImGui::Separator();
    draw_render_panel();

    ImGui::Separator();
    draw_log_panel();

    ImGui::End();
}


// Draws the image list and the four buttons under it.
//
// The list is a fixed-height child window with one selectable row per image. A row shows the
// file name, with the text "(ignored)" when the project does not use the image. A click on a
// row selects the image; it does not move the viewer camera. The buttons Add, Use, Ignore and
// Remove are disabled when they cannot work: Add needs a project, the other three need a
// selected row.
void MvsViewer::draw_image_panel() {
    const int num_images = project_ ? static_cast<int>(project_->images.size()) : 0;
    ImGui::Text("Images (Total: %d)", num_images);

    ImGui::BeginDisabled(project_ == nullptr);
    if (ImGui::Button("Add", ImVec2(60.0f, 0.0f)))
        add_images();
    ImGui::EndDisabled();

    ImGui::SameLine();
    ImGui::BeginDisabled(selected_image_ < 0);
    if (ImGui::Button("Use", ImVec2(60.0f, 0.0f)))
        set_selected_image_ignored(false);
    ImGui::SameLine();
    if (ImGui::Button("Ignore", ImVec2(60.0f, 0.0f)))
        set_selected_image_ignored(true);
    ImGui::SameLine();
    if (ImGui::Button("Remove", ImVec2(70.0f, 0.0f)))
        remove_selected_image();
    ImGui::EndDisabled();

    // A fixed height keeps the rendering settings and the log visible when the project has
    // many images; the list scrolls inside its child window.
    const float list_height = 150.0f;
    ImGui::BeginChild("##images", ImVec2(0.0f, list_height), true);
    if (project_) {
        for (int i = 0; i < num_images; ++i) {
            const ProjectImage& image = project_->images[i];
            const std::string label = easy3d::file_system::simple_name(image.file) + (image.ignored ? "  (ignored)" : "");
            // The ID keeps the rows apart, because ImGui uses the label as the ID and two
            // images can have the same file name.
            ImGui::PushID(i);
            // The second argument draws the row highlighted when it is the selected row.
            if (ImGui::Selectable(label.c_str(), selected_image_ == i))
                selected_image_ = i;
            ImGui::PopID();
        }
    }
    ImGui::EndChild();

    // The dense step is the slow part of a reconstruction, so its resolution is a choice of
    // the user. Half resolution is much faster and gives coarser points, so the default stays
    // the full resolution. The setting is kept in the project file.
    ImGui::Spacing();
    bool half_resolution = project_ && project_->pmvs_half_resolution;
    ImGui::BeginDisabled(project_ == nullptr);
    if (ImGui::Checkbox("Dense at half resolution", &half_resolution)) {
        project_->pmvs_half_resolution = half_resolution;
        // Keep the choice in the project file, so the next run uses the same resolution.
        if (!project_file_.empty() && easy3d::file_system::is_file(project_file_)
            && !project_->save(project_file_))
            set_status("Saving the project failed");
    }
    ImGui::EndDisabled();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
        ImGui::SetTooltip("Faster, but the points are coarser");
}


// Draws the settings of the point cloud. Each widget rebuilds the model of the scene when
// its value changes, so the window shows the new size or color at once.
void MvsViewer::draw_render_panel() {
    ImGui::AlignTextToFramePadding();
    ImGui::Text("Point size");
    ImGui::SameLine();
    // A fixed width keeps the sliders aligned with the other widgets of the panel.
    ImGui::SetNextItemWidth(50.0f);
    if (ImGui::DragInt("", &point_size_, 1, 1, 10, "%d"))
        update_point_model();

    ImGui::Text("#points: %d", num_points());
}


// Draws the log text in a child window that takes the space left in the panel.
// The text wraps at the width of the panel, and the view stays at the last line.
void MvsViewer::draw_log_panel() {
    ImGui::Text("Log (more details in 'MVStudio.log')");

    // the log takes the space that is left in the panel
    const float log_height = ImGui::GetContentRegionAvail().y;
    ImGui::BeginChild("##log", ImVec2(0.0f, log_height > 40.0f ? log_height : 40.0f), true);
    ImGui::PushTextWrapPos(0.0f);
    ImGui::TextUnformatted(log_text().c_str());
    ImGui::PopTextWrapPos();

    // A new line scrolls the view to it, so the panel shows the newest result. The flag is
    // set by the log capture; a line that the file only gets does not set it.
    if (scroll_to_bottom()) {
        ImGui::SetScrollY(ImGui::GetScrollMaxY());
        scroll_to_bottom() = false;
    }
    ImGui::EndChild();
}


// Draws the bar at the bottom: a message on the left and a progress bar on the right.
// While an action runs the message is replaced by a fixed text; the progress comes from the
// ProgressLogger of the SfM and MVS code through progress_.
void MvsViewer::draw_status_bar() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(0.0f, display.y - kStatusBarHeight));
    ImGui::SetNextWindowSize(ImVec2(display.x, kStatusBarHeight));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.0f, 4.0f));
    ImGui::Begin("##status", nullptr, kFixedWindowFlags);

    // the status message disappears after a few seconds
    if (status_time_ > 0.0 && glfwGetTime() > status_time_)
        status_message_.clear();

    // The bar keeps a fixed width at the right edge, so the text can never push it away.
    const float bar_width = 220.0f;
    const float bar_x = display.x - 8.0f - bar_width;

    // the message does not cover the progress bar
    const ImVec2 start = ImGui::GetCursorScreenPos();
    ImGui::PushClipRect(start, ImVec2(bar_x - 10.0f, start.y + ImGui::GetTextLineHeight() + 4.0f), true);
    if (busy_)
        ImGui::TextUnformatted("Computing, please wait...");
    else
        ImGui::TextUnformatted(status_message_.c_str());
    ImGui::PopClipRect();

    // The text of the bar is empty until the first step reports a value, so a value of 0
    // shows an empty bar and not "0%".
    char percent[16] = "";
    if (progress_ > 0.0f)
        std::snprintf(percent, sizeof(percent), "%.0f%%", progress_ * 100.0f);
    ImGui::SameLine(bar_x);
    ImGui::ProgressBar(progress_, ImVec2(bar_width, 16.0f), progress_ > 0.0f ? percent : "");

    ImGui::End();
    ImGui::PopStyleVar();
}


// Draws the About window in the middle of the screen. The close button of the title bar and
// the Close button both set show_about_ to false.
void MvsViewer::draw_about_window() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowPos(ImVec2(display.x * 0.5f, display.y * 0.5f), ImGuiCond_Always, ImVec2(0.5f, 0.5f));
    ImGui::SetNextWindowSize(ImVec2(520.0f, 0.0f));
    ImGui::Begin("About MVStudio", &show_about_,
                 ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_AlwaysAutoResize);

    // TextWrapped breaks the lines at the width of the window.
    ImGui::TextWrapped(
        "MVStudio is a lightweight, easy-to-use, and integrated SfM (Structure from Motion) "
        "and MVS (Multi-View Stereo) solution. It is intended for learning and researching 3D "
        "computer vision.");
    ImGui::Spacing();
    ImGui::TextWrapped(
        "The SfM implementation was taken from Noah's earlier version of bundler "
        "(with significant improvement and rewriting), and the MVS implementation "
        "was from Yasu's PMVS.");
    ImGui::Spacing();
    ImGui::TextWrapped("Liangliang Nan <liangliang.nan@gmail.com>");
    ImGui::TextWrapped("https://3d.bk.tudelft.nl/liangliang/");

    ImGui::Spacing();
    if (ImGui::Button("Close", ImVec2(90.0f, 0.0f)))
        show_about_ = false;

    ImGui::End();
}
