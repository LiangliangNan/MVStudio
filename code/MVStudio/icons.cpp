/** \cond LICENSE
 * Copyright (C) 2017 Liangliang Nan <liangliang.nan@gmail.com>
 * https://3d.bk.tudelft.nl/liangliang/
 *
 * This file is part of MVStudio, adapted from the PolyFit application.
 \endcond */

/**
 * @file icons.cpp
 * @brief Implements the toolbar icons: PNG loading, texture release and the icon button.
 *
 * @details An icon is a plain OpenGL texture. The texture is created on the OpenGL context
 *      of the viewer, so the functions of this file must run while that context is current.
 */

#include "icons.h"

#include <imgui.h>

#include <easy3d/fileio/image_io.h>
#include <easy3d/viewer/opengl.h>

#include <iostream>
#include <vector>


namespace icons {

    /**
     * @brief Loads a PNG file and uploads it as an OpenGL 2D texture.
     * @param file_name The path of the image file.
     * @return The icon. When the file cannot be read, the texture stays 0 (invalid icon)
     *      and the error goes to std::cerr. A missing icon does not stop the viewer.
     */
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

        // Linear filters and clamped edges: the icons are small and they are drawn scaled.
        GLuint texture = 0;
        glGenTextures(1, &texture);
        glBindTexture(GL_TEXTURE_2D, texture);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
        // The pixels are tightly packed RGBA bytes, one row after the other.
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA, width, height, 0, GL_RGBA, GL_UNSIGNED_BYTE, pixels.data());
        glBindTexture(GL_TEXTURE_2D, 0);

        icon.texture = texture;
        return icon;
    }


    /**
     * @brief Deletes the texture of an icon and resets it.
     * @param icon The icon. After the call it is invalid; a second call does nothing.
     */
    void release(Icon& icon) {
        if (icon.texture)
            glDeleteTextures(1, &icon.texture);
        icon = Icon();
    }


    /**
     * @brief Draws a square toolbar button that shows only an icon.
     * @details The button is an invisible ImGui item (48x48 logical pixels); this function
     *      draws the background, the icon and the tooltip itself. The background follows the
     *      state of the item (normal, hovered, held). A disabled button draws a faded icon
     *      and never reports a click.
     * @param id The ImGui identifier of the button. It must be unique in the window.
     * @param icon The icon to draw. An invalid icon gives an empty button.
     * @param label The tooltip text; it appears when the mouse is over the button.
     * @param enabled True if the button can be clicked.
     * @return True only on the frame when the button is clicked and it is enabled.
     */
    bool button(const char* id, const Icon& icon, const char* label, bool enabled) {
        const float icon_size = 32.0f;   // the icon inside the button, in logical pixels
        const float size = 48.0f;        // the button itself, in logical pixels

        const ImVec2 pos = ImGui::GetCursorScreenPos();
        const bool clicked = ImGui::InvisibleButton(id, ImVec2(size, size)) && enabled;
        const bool hovered = ImGui::IsItemHovered();
        const bool held = enabled && ImGui::IsItemActive();

        ImDrawList* draw_list = ImGui::GetWindowDrawList();
        const ImVec2 end(pos.x + size, pos.y + size);

        // The background of the theme, one shade brighter when the mouse is over it.
        ImU32 background = ImGui::GetColorU32(ImGuiCol_Button);
        if (held)
            background = ImGui::GetColorU32(ImGuiCol_ButtonActive);
        else if (hovered)
            background = ImGui::GetColorU32(ImGuiCol_ButtonHovered);
        draw_list->AddRectFilled(pos, end, background, 3.0f);

        if (icon.valid()) {
            // The icon is centred in the button; a disabled icon is drawn half transparent.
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
