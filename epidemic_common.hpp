rm -f epidemic.hpp

cat << 'EOF' > epidemic_common.hpp
#ifndef EPIDEMIC_COMMON_HPP
#define EPIDEMIC_COMMON_HPP

#include <cstdint>
#include <vector>
#include <string>
#include <cmath>

constexpr uint8_t SUSCEPTIBLE = 0;
constexpr uint8_t INFECTED    = 1;
constexpr uint8_t RECOVERED   = 2;

struct SimConfig {
    int rows = 1000;
    int cols = 1000;
    int steps = 200;
    int stat_interval = 20;
    uint64_t seed = 42;
    double p_infect = 0.25;
    double p_recover = 0.10;
    int initial_infected = 25;
    std::string mode = "blocking";
};

inline double cell_random(uint64_t seed, int step, int global_r, int global_c, uint64_t salt) {
    uint64_t x = seed ^ (salt * 0x9e3779b97f4a7c15ULL);
    x ^= static_cast<uint64_t>(step)     * 0xbf58476d1ce4e5b9ULL;
    x ^= static_cast<uint64_t>(global_r) * 0x94d049bb133111ebULL;
    x ^= static_cast<uint64_t>(global_c) * 0xd6e8feb86659fd93ULL;

    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    x = x ^ (x >> 31);

    return (x >> 11) * (1.0 / 9007199254740992.0);
}

inline uint8_t initial_cell_state(const SimConfig& cfg, int global_r, int global_c) {
    int cr = cfg.rows / 2;
    int cc = cfg.cols / 2;
    if (std::abs(global_r - cr) <= 2 && std::abs(global_c - cc) <= 2) {
        return INFECTED;
    }
    double threshold = static_cast<double>(cfg.initial_infected) /
                       (static_cast<double>(cfg.rows) * static_cast<double>(cfg.cols));
    if (cell_random(cfg.seed, 0, global_r, global_c, 999ULL) < threshold) {
        return INFECTED;
    }
    return SUSCEPTIBLE;
}

inline uint64_t compute_grid_checksum(const std::vector<uint8_t>& grid, int rows, int cols) {
    uint64_t hash = 1469598103934665603ULL;
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < cols; c++) {
            uint64_t val = static_cast<uint64_t>(grid[r * cols + c]) + 1ULL;
            hash ^= (val * 1099511628211ULL) + (static_cast<uint64_t>(r) << 16) + c;
            hash *= 1099511628211ULL;
        }
    }
    return hash;
}

#endif
EOF