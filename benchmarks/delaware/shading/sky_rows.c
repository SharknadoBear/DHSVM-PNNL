/*
 * Sky-view calculation for independent row ranges. Geometry and arithmetic
 * follow DHSVM/program/skyviewBin.c (Pascal Storck, University of Washington).
 * Each worker sees the entire DEM, including terrain beyond its output rows.
 */
#include <math.h>
#include <stddef.h>

#ifdef _WIN32
__declspec(dllexport)
#endif
void sky_rows(const float *elev, float *sky, int rows, int cols, float dx,
              float highest, int first, int last)
{
    const int looks = 8;
    const float lx = cols * dx - dx;
    const float ly = rows * dx - dx;
    float east[8], south[8];
    for (int i = 0; i < looks; ++i) {
        const double theta = 6.283185 / looks * i;
        east[i] = (float)cos(theta) * dx;
        south[i] = (float)sin(theta) * dx;
    }

    for (int row = first; row < last; ++row) {
        for (int col = 0; col < cols; ++col) {
            const size_t cell = (size_t)row * cols + col;
            const float z = elev[cell];
            sky[cell] = 0.0f;
            if (z <= 0.0f)
                continue;
            const float sx = col * dx + 0.5 * dx;
            const float sy = row * dx + 0.5 * dx;
            for (int i = 0; i < looks; ++i) {
                float x = sx, y = sy, peak = 0.0f;
                unsigned count = 0;
                while (x > dx && x < lx && y > dx && y < ly) {
                    x += east[i];
                    y += south[i];
                    const float dz = elev[(size_t)(y / dx) * cols + (int)(x / dx)] - z;
                    ++count;
                    if (dz <= 0.0f && (count & 15))
                        continue;
                    const float dist = sqrt((x - sx) * (x - sx) + (y - sy) * (y - sy));
                    if (dz > 0.0f) {
                        const float ratio = dz / dist;
                        if (ratio > peak)
                            peak = ratio;
                    }
                    /* Distance never decreases along this ray. The global
                     * maximum bounds every subsequent elevation difference. */
                    if (!(count & 15) && (highest - z) / dist <= peak)
                        break;
                }
                /* atan is monotone. Apply it only to the largest tangent. */
                const double factor = cos(atan((double)peak));
                sky[cell] += factor * factor;
            }
            sky[cell] /= looks;
        }
    }
}
