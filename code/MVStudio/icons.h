#ifndef MVSTUDIO_ICONS_H
#define MVSTUDIO_ICONS_H

/**
 * @file icons.h
 * @brief The icons of the toolbar, drawn as OpenGL textures inside ImGui buttons.
 */

#include <string>

/**
 * @brief An icon of the toolbar: an OpenGL texture loaded from a PNG file.
 */
struct Icon {
    /** @brief The name of the OpenGL texture. It is 0 when the icon is not loaded. */
    unsigned int texture = 0;

    /** @brief Returns true if the icon has been loaded. */
    bool valid() const { return texture != 0; }
};

namespace icons {

    /**
     * @brief Loads a PNG file into an OpenGL texture.
     * @param file_name The name of the file.
     * @return The icon. It is invalid when the loading fails.
     */
    Icon load(const std::string& file_name);

    /**
     * @brief Deletes the texture of an icon.
     * @param icon The icon. It becomes invalid.
     */
    void release(Icon& icon);

    /**
     * @brief Draws a toolbar button with only the icon. The label is the tooltip.
     * @param id The name of the ImGui widget. It must be unique.
     * @param icon The icon of the button.
     * @param label The text that explains the button; it shows when the mouse is over it.
     * @param enabled True if the button can be clicked.
     * @return True when the button is clicked.
     */
    bool button(const char* id, const Icon& icon, const char* label, bool enabled);

} // namespace icons

#endif // MVSTUDIO_ICONS_H
