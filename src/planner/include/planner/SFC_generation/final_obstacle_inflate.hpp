#ifndef OBSTACLE_INFLATOR_HPP
#define OBSTACLE_INFLATOR_HPP

#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>

class ObstacleInflator {
public:
    /**
     * @brief Inflate obstacles in a 2D grid map based on drone radius
     *
     * @param map_flat               Row-major occupancy grid (0=free, 1=occupied)
     * @param grid_width             Grid width (cells)
     * @param grid_height            Grid height (cells)
     * @param resolution_m_per_cell  Cell resolution in meters
     * @param droneRadiusCm          Drone radius in centimeters
     *
     * @return Inflated occupancy grid (same layout, same size)
     */
    static std::vector<uint8_t> inflateObstacles(
        const std::vector<uint8_t>& map_flat,
        int grid_width,
        int grid_height,
        double resolution_m_per_cell,
        double droneRadiusCm
    ) {
        if (grid_width <= 0 || grid_height <= 0 ||
            map_flat.size() != static_cast<size_t>(grid_width * grid_height)) {
            return map_flat;
        }

        // Convert drone radius from cm → meters → grid cells
        double droneRadiusM = droneRadiusCm / 100.0;
        int radiusCells = static_cast<int>(
            std::ceil(droneRadiusM / resolution_m_per_cell)
        );
        int radiusSq = radiusCells * radiusCells;

        // Obstacle-driven: stamp a disk of radiusCells around every obstacle cell. Same result as testing every free cell
        // against its whole neighbourhood, but the work is proportional to the number of obstacle cells (the old loop was
        // ~290 operations for every one of the 1,000,000 cells of the map, on every planning step).
        std::vector<uint8_t> safeMap(grid_width * grid_height, 0);

        // half-width of the disk for each row offset
        std::vector<int> halfWidth(radiusCells + 1);
        for (int dy = 0; dy <= radiusCells; ++dy) {
            halfWidth[dy] = static_cast<int>(std::floor(std::sqrt(static_cast<double>(radiusSq - dy * dy))));
        }

        for (int y = 0; y < grid_height; ++y) {
            for (int x = 0; x < grid_width; ++x) {
                if (map_flat[y * grid_width + x] != 1) continue;
                for (int dy = -radiusCells; dy <= radiusCells; ++dy) {
                    const int yy = y + dy;
                    if (yy < 0 || yy >= grid_height) continue;
                    const int hw = halfWidth[std::abs(dy)];
                    const int x0 = std::max(0, x - hw);
                    const int x1 = std::min(grid_width - 1, x + hw);
                    uint8_t* row = &safeMap[yy * grid_width];
                    for (int xx = x0; xx <= x1; ++xx) row[xx] = 1;
                }
            }
        }

        return safeMap;
    }
};

#endif // OBSTACLE_INFLATOR_HPP