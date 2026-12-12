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

    const ImGuiWindowFlags kFixedWindowFlags =
        ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoSavedSettings |
        ImGuiWindowFlags_NoBringToFrontOnFocus;

    // A vertical line between the groups of the toolbar buttons.
    void toolbar_separator() {
        ImGui::SameLine();
        const ImVec2 pos = ImGui::GetCursorScreenPos();
        ImGui::GetWindowDrawList()->AddLine(ImVec2(pos.x + 6.0f, pos.y + 6.0f),
                                            ImVec2(pos.x + 6.0f, pos.y + 42.0f),
                                            IM_COL32(150, 150, 150, 255));
        ImGui::Dummy(ImVec2(12.0f, 48.0f));
        ImGui::SameLine();  // the buttons after the separator stay on the same line
    }

    bool color_button(const char* id, easy3d::vec3& color) {
        return ImGui::ColorEdit3(id, &color.x, ImGuiColorEditFlags_NoInputs | ImGuiColorEditFlags_NoLabel);
    }

} // namespace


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

    ImGui::SameLine();
    if (icons::button("##save", icon_save_, "Save", project_ != nullptr))
        save_project();

    toolbar_separator();

    // The steps need a project, and each step needs the result of the step before it.
    if (icons::button("##match", icon_match_, "Match", project_ != nullptr))
        pending_action_ = [this] { image_matching(); };

    ImGui::SameLine();
    if (icons::button("##sparse", icon_sparse_, "Sparse", project_ != nullptr))
        pending_action_ = [this] { sparse_reconstruction(); };

    ImGui::SameLine();
    if (icons::button("##dense", icon_dense_, "Dense", project_ != nullptr))
        pending_action_ = [this] { dense_reconstruction(); };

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

    const float list_height = 150.0f;
    ImGui::BeginChild("##images", ImVec2(0.0f, list_height), true);
    if (project_) {
        for (int i = 0; i < num_images; ++i) {
            const ProjectImage& image = project_->images[i];
            const std::string label = easy3d::file_system::simple_name(image.file) + (image.ignored ? "  (ignored)" : "");
            ImGui::PushID(i);
            if (ImGui::Selectable(label.c_str(), selected_image_ == i)) {
                selected_image_ = i;
                // Show the scene from the view of this image, when its camera is known.
                look_through_image(i);
            }
            ImGui::PopID();
        }
    }
    ImGui::EndChild();
}


void MvsViewer::draw_render_panel() {
    ImGui::Text("Points");
    ImGui::SetNextItemWidth(120.0f);
    if (ImGui::SliderFloat("Size", &point_size_, 0.5f, 20.0f, "%.1f"))
        update_point_model();

    ImGui::AlignTextToFramePadding();
    ImGui::TextUnformatted("Color");
    ImGui::SameLine();
    if (color_button("##point_color", point_color_))
        update_point_model();

    if (ImGui::Checkbox("Per-point color", &per_point_color_))
        update_point_model();

    ImGui::Text("#points: %d", num_points());
}


void MvsViewer::draw_log_panel() {
    ImGui::Text("Log");

    // the log takes the space that is left in the panel
    const float log_height = ImGui::GetContentRegionAvail().y;
    ImGui::BeginChild("##log", ImVec2(0.0f, log_height > 40.0f ? log_height : 40.0f), true);
    ImGui::PushTextWrapPos(0.0f);
    ImGui::TextUnformatted(log_text().c_str());
    ImGui::PopTextWrapPos();
    ImGui::SetScrollHereY(1.0f);
    ImGui::EndChild();
}


void MvsViewer::draw_status_bar() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;

    ImGui::SetNextWindowPos(ImVec2(0.0f, display.y - kStatusBarHeight));
    ImGui::SetNextWindowSize(ImVec2(display.x, kStatusBarHeight));
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(6.0f, 4.0f));
    ImGui::Begin("##status", nullptr, kFixedWindowFlags);

    // the status message disappears after a few seconds
    if (status_time_ > 0.0 && glfwGetTime() > status_time_)
        status_message_.clear();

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

    char percent[16] = "";
    if (progress_ > 0.0f)
        std::snprintf(percent, sizeof(percent), "%.0f%%", progress_ * 100.0f);
    ImGui::SameLine(bar_x);
    ImGui::ProgressBar(progress_, ImVec2(bar_width, 16.0f), progress_ > 0.0f ? percent : "");

    ImGui::End();
    ImGui::PopStyleVar();
}


void MvsViewer::draw_about_window() {
    const ImVec2 display = ImGui::GetIO().DisplaySize;
    ImGui::SetNextWindowPos(ImVec2(display.x * 0.5f, display.y * 0.5f), ImGuiCond_Always, ImVec2(0.5f, 0.5f));
    ImGui::SetNextWindowSize(ImVec2(520.0f, 0.0f));
    ImGui::Begin("About MVStudio", &show_about_,
                 ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_AlwaysAutoResize);

    ImGui::TextWrapped(
        "MVStudio is a lightweight, easy-to-use, and integrated SfM (Structure from Motion) "
        "and MVS (Multi-View Stereo) solution. It is intended for learning and researching 3D "
        "computer vision.");
    ImGui::Spacing();
    ImGui::TextWrapped(
        "The SfM implementation was taken from Noah's earlier version of bundler, and the MVS "
        "implementation was from Yasu's CMVS.");
    ImGui::Spacing();
    ImGui::TextWrapped("Liangliang Nan <liangliang.nan@gmail.com>");
    ImGui::TextWrapped("https://3d.bk.tudelft.nl/liangliang/");

    ImGui::Spacing();
    if (ImGui::Button("Close", ImVec2(90.0f, 0.0f)))
        show_about_ = false;

    ImGui::End();
}
