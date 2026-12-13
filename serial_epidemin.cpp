cat << 'EOF' > serial_epidemic.cpp
#include <iostream>
#include <vector>
#include <chrono>
#include <iomanip>
#include <cstdlib>
#include "epidemic_common.hpp"

SimConfig parse_args(int argc, char** argv) {
    SimConfig cfg;
    for (int i = 1; i < argc; i++) {
        std::string arg = argv[i];
        if (arg == "--rows" && i + 1 < argc) cfg.rows = std::stoi(argv[++i]);
        else if (arg == "--cols" && i + 1 < argc) cfg.cols = std::stoi(argv[++i]);
        else if (arg == "--steps" && i + 1 < argc) cfg.steps = std::stoi(argv[++i]);
        else if (arg == "--k" && i + 1 < argc) cfg.stat_interval = std::stoi(argv[++i]);
        else if (arg == "--seed" && i + 1 < argc) cfg.seed = std::stoull(argv[++i]);
    }
    return cfg;
}

int main(int argc, char** argv) {
    SimConfig cfg = parse_args(argc, argv);

    std::vector<uint8_t> curr(cfg.rows * cfg.cols, SUSCEPTIBLE);
    std::vector<uint8_t> next(cfg.rows * cfg.cols, SUSCEPTIBLE);

    for (int r = 0; r < cfg.rows; r++) {
        for (int c = 0; c < cfg.cols; c++) {
            curr[r * cfg.cols + c] = initial_cell_state(cfg, r, c);
        }
    }

    auto t_start = std::chrono::high_resolution_clock::now();

    long long total_S = 0, total_I = 0, total_R = 0;

    for (int step = 1; step <= cfg.steps; step++) {
        for (int r = 0; r < cfg.rows; r++) {
            for (int c = 0; c < cfg.cols; c++) {
                uint8_t state = curr[r * cfg.cols + c];

                if (state == SUSCEPTIBLE) {
                    int infected_neighbors = 0;
                    if (r > 0            && curr[(r - 1) * cfg.cols + c] == INFECTED) infected_neighbors++;
                    if (r + 1 < cfg.rows && curr[(r + 1) * cfg.cols + c] == INFECTED) infected_neighbors++;
                    if (c > 0            && curr[r * cfg.cols + (c - 1)] == INFECTED) infected_neighbors++;
                    if (c + 1 < cfg.cols && curr[r * cfg.cols + (c + 1)] == INFECTED) infected_neighbors++;

                    if (infected_neighbors > 0) {
                        double p_stay_healthy = 1.0;
                        for (int n = 0; n < infected_neighbors; n++) {
                            p_stay_healthy *= (1.0 - cfg.p_infect);
                        }
                        double p_catch = 1.0 - p_stay_healthy;
                        double roll = cell_random(cfg.seed, step, r, c, 1ULL);
                        next[r * cfg.cols + c] = (roll < p_catch) ? INFECTED : SUSCEPTIBLE;
                    } else {
                        next[r * cfg.cols + c] = SUSCEPTIBLE;
                    }
                } else if (state == INFECTED) {
                    double roll = cell_random(cfg.seed, step, r, c, 2ULL);
                    next[r * cfg.cols + c] = (roll < cfg.p_recover) ? RECOVERED : INFECTED;
                } else {
                    next[r * cfg.cols + c] = RECOVERED;
                }
            }
        }

        std::swap(curr, next);

        if (step % cfg.stat_interval == 0 || step == cfg.steps) {
            total_S = total_I = total_R = 0;
            for (uint8_t v : curr) {
                if (v == SUSCEPTIBLE) total_S++;
                else if (v == INFECTED) total_I++;
                else total_R++;
            }
            std::cout << "[Serial Step " << std::setw(4) << step << "] "
                      << "S=" << total_S << " I=" << total_I << " R=" << total_R << "\n";
        }
    }

    auto t_end = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(t_end - t_start).count();
    uint64_t checksum = compute_grid_checksum(curr, cfg.rows, cfg.cols);

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "FINAL_SUMMARY | mode=serial | ranks=1 | grid=" << cfg.rows << "x" << cfg.cols
              << " | steps=" << cfg.steps
              << " | S=" << total_S << " I=" << total_I << " R=" << total_R
              << " | checksum=" << checksum
              << " | total_time=" << elapsed << "s"
              << " | comp_time=" << elapsed << "s"
              << " | comm_time=0.000000s\n";

    return 0;
}
EOF