#ifndef _SFM_IMAGE_SAMPLE_H_
#define _SFM_IMAGE_SAMPLE_H_

#include <algorithm>
#include <vector>


namespace sfm {

    // Reads the color of an 8-bit RGB image at the point (x, y) with bilinear interpolation.
    // The image is stored as width * height * 3 bytes. The result is in [0, 255].
    // The function clamps the point to the image, so a point on the border is safe.
    //
    // Coordinates: x is the column and y is the row. The centre of the top-left
    // pixel is (0, 0), so the caller adds the image offsets before the call.
    //
    // out of range: a point outside the image is moved onto the nearest border
    // pixel, so the result is the color of the border and not black.
    // rgb must point to 3 doubles. A bad image (null size or short buffer) gives
    // the color black.
    inline void sample_rgb(
        const std::vector<unsigned char>& image, int width, int height,
        double x, double y, double rgb[3])
    {
        if (width < 1 || height < 1 || image.size() < std::size_t(width) * height * 3) {
            rgb[0] = rgb[1] = rgb[2] = 0.0;
            return;
        }

        x = std::min(std::max(x, 0.0), width - 1.0);
        y = std::min(std::max(y, 0.0), height - 1.0);

        // The four pixels around the point and the weights of the two axes.
        const int x0 = static_cast<int>(x);
        const int y0 = static_cast<int>(y);
        const int x1 = std::min(x0 + 1, width - 1);
        const int y1 = std::min(y0 + 1, height - 1);
        const double fx = x - x0;
        const double fy = y - y0;

        // Reads channel c of the pixel (px, py). The row stride is width * 3 bytes.
        const auto at = [&](int px, int py, int c) {
            return static_cast<double>(image[(std::size_t(py) * width + px) * 3 + c]);
        };

        for (int c = 0; c < 3; ++c) {
            const double top = (1.0 - fx) * at(x0, y0, c) + fx * at(x1, y0, c);
            const double bottom = (1.0 - fx) * at(x0, y1, c) + fx * at(x1, y1, c);
            rgb[c] = std::min(std::max((1.0 - fy) * top + fy * bottom, 0.0), 255.0);
        }
    }

}

#endif
