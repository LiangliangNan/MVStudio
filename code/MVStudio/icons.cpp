/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of MVStudio, adapted from the PolyFit application.
 \endcond */


#include "icons.h"

#include <imgui.h>

#include <easy3d/fileio/image_io.h>
#include <easy3d/viewer/opengl.h>

#include <iostream>
#include <vector>


namespace icons {

    Icon load(const std::string& file_name) {
        Icon icon;

        // four channels (RGBA), with the first row of the image at the top, as the texture
        // coordinates of ImGui expect it
        std::vector<unsigned char> pixels;
        int width = 0, height = 0, channels = 0;
        if (!easy3d::ImageIO::load(file_name, pixels, width, height, channels, 4, false)) {
            std::cerr << "cannot load the icon " << file_name << std::endl;
            return icon;
        }

        GLuint texture = 0;
        glGenTextures(1, &texture);
        glBindTexture(GL_TEXTURE_2D, texture);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
        glBindTexture(GL_TEXTURE_2D, 0);

        icon.texture = texture;
        return icon;
    }


    void release(Icon& icon) {
        if (icon.texture)
            glDeleteTextures(1, &icon.texture);
        icon = Icon();
    }


    bool button(const char* id, const Icon& icon, const char* label, bool enabled) {
        const float icon_size = 48.0f;
        const float size = 72.0f;

        const ImVec2 pos = ImGui::GetCursorScreenPos();
        const bool clicked = ImGui::InvisibleButton(id, ImVec2(size, size)) && enabled;
        const bool hovered = ImGui::IsItemHovered();
        const bool held = enabled && ImGui::IsItemActive();

        ImDrawList* draw_list = ImGui::GetWindowDrawList();
        const ImVec2 end(pos.x + size, pos.y + size);

        ImU32 background = ImGui::GetColorU32(ImGuiCol_Button);
        if (held)
            background = ImGui::GetColorU32(ImGuiCol_ButtonActive);
        else if (hovered)
            background = ImGui::GetColorU32(ImGuiCol_ButtonHovered);
        draw_list->AddRectFilled(pos, end, background, 3.0f);

        if (icon.valid()) {
            const ImU32 tint = enabled ? IM_COL32_WHITE : IM_COL32(255, 255, 255, 110);
            const ImVec2 icon_pos(pos.x + (size - icon_size) * 0.5f, pos.y + (size - icon_size) * 0.5f);
            draw_list->AddImage(static_cast<ImTextureID>(static_cast<intptr_t>(icon.texture)),
                                icon_pos, ImVec2(icon_pos.x + icon_size, icon_pos.y + icon_size),
                                ImVec2(0.0f, 0.0f), ImVec2(1.0f, 1.0f), tint);
        }

        // The label explains the icon, so it appears only when the mouse is over the button.
        if (hovered)
            ImGui::SetTooltip("%s", label);

        return clicked;
    }

} // namespace icons
