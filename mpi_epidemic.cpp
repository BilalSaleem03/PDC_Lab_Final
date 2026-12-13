cat << 'EOF' > mpi_epidemic.cpp
#include <iostream>
#include <vector>
#include <iomanip>
#include <cstdlib>
#include <algorithm>
#include <mpi.h>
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
        else if (arg == "--mode" && i + 1 < argc) cfg.mode = argv[++i];
    }
    return cfg;
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    SimConfig cfg = parse_args(argc, argv);

    int base_rows = cfg.rows / size;
    int remainder = cfg.rows % size;
    int local_rows = base_rows + (rank < remainder ? 1 : 0);
    int start_row  = rank * base_rows + std::min(rank, remainder);

    int up_rank   = (rank > 0)        ? (rank - 1) : MPI_PROC_NULL;
    int down_rank = (rank < size - 1) ? (rank + 1) : MPI_PROC_NULL;

    std::vector<uint8_t> curr((local_rows + 2) * cfg.cols, SUSCEPTIBLE);
    std::vector<uint8_t> next((local_rows + 2) * cfg.cols, SUSCEPTIBLE);

    for (int lr = 1; lr <= local_rows; lr++) {
        int global_r = start_row + (lr - 1);
        for (int c = 0; c < cfg.cols; c++) {
            curr[lr * cfg.cols + c] = initial_cell_state(cfg, global_r, c);
        }
    }

    MPI_Barrier(MPI_COMM_WORLD);
    double t_total_start = MPI_Wtime();
    double comp_time = 0.0;
    double comm_time = 0.0;

    long long global_counts[3] = {0, 0, 0};

    for (int step = 1; step <= cfg.steps; step++) {
        auto compute_single_row = [&](int lr) {
            int global_r = start_row + (lr - 1);
            int cols = cfg.cols;
            for (int c = 0; c < cols; c++) {
                uint8_t state = curr[lr * cols + c];
                if (state == SUSCEPTIBLE) {
                    int infected_neighbors = 0;
                    if ((lr > 1 || up_rank != MPI_PROC_NULL) && curr[(lr - 1) * cols + c] == INFECTED) {
                        infected_neighbors++;
                    }
                    if ((lr < local_rows || down_rank != MPI_PROC_NULL) && curr[(lr + 1) * cols + c] == INFECTED) {
                        infected_neighbors++;
                    }
                    if (c > 0        && curr[lr * cols + (c - 1)] == INFECTED) infected_neighbors++;
                    if (c + 1 < cols && curr[lr * cols + (c + 1)] == INFECTED) infected_neighbors++;

                    if (infected_neighbors > 0) {
                        double p_stay_healthy = 1.0;
                        for (int n = 0; n < infected_neighbors; n++) {
                            p_stay_healthy *= (1.0 - cfg.p_infect);
                        }
                        double p_catch = 1.0 - p_stay_healthy;
                        double roll = cell_random(cfg.seed, step, global_r, c, 1ULL);
                        next[lr * cols + c] = (roll < p_catch) ? INFECTED : SUSCEPTIBLE;
                    } else {
                        next[lr * cols + c] = SUSCEPTIBLE;
                    }
                } else if (state == INFECTED) {
                    double roll = cell_random(cfg.seed, step, global_r, c, 2ULL);
                    next[lr * cols + c] = (roll < cfg.p_recover) ? RECOVERED : INFECTED;
                } else {
                    next[lr * cols + c] = RECOVERED;
                }
            }
        };

        if (cfg.mode == "nonblocking" && local_rows >= 2) {
            double t0 = MPI_Wtime();
            MPI_Request reqs[4];

            MPI_Irecv(&curr[0 * cfg.cols],                cfg.cols, MPI_UINT8_T, up_rank,   1, MPI_COMM_WORLD, &reqs[0]);
            MPI_Irecv(&curr[(local_rows + 1) * cfg.cols], cfg.cols, MPI_UINT8_T, down_rank, 0, MPI_COMM_WORLD, &reqs[1]);

            MPI_Isend(&curr[1 * cfg.cols],                cfg.cols, MPI_UINT8_T, up_rank,   0, MPI_COMM_WORLD, &reqs[2]);
            MPI_Isend(&curr[local_rows * cfg.cols],       cfg.cols, MPI_UINT8_T, down_rank, 1, MPI_COMM_WORLD, &reqs[3]);
            double t1 = MPI_Wtime();
            comm_time += (t1 - t0);

            double tc0 = MPI_Wtime();
            for (int lr = 2; lr <= local_rows - 1; lr++) {
                compute_single_row(lr);
            }
            double tc1 = MPI_Wtime();
            comp_time += (tc1 - tc0);

            double tw0 = MPI_Wtime();
            MPI_Waitall(4, reqs, MPI_STATUSES_IGNORE);
            double tw1 = MPI_Wtime();
            comm_time += (tw1 - tw0);

            double tb0 = MPI_Wtime();
            compute_single_row(1);
            compute_single_row(local_rows);
            double tb1 = MPI_Wtime();
            comp_time += (tb1 - tb0);

        } else {
            double t0 = MPI_Wtime();
            if (local_rows > 0) {
                MPI_Sendrecv(
                    &curr[1 * cfg.cols],                cfg.cols, MPI_UINT8_T, up_rank,   0,
                    &curr[(local_rows + 1) * cfg.cols], cfg.cols, MPI_UINT8_T, down_rank, 0,
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE
                );
                MPI_Sendrecv(
                    &curr[local_rows * cfg.cols],       cfg.cols, MPI_UINT8_T, down_rank, 1,
                    &curr[0 * cfg.cols],                cfg.cols, MPI_UINT8_T, up_rank,   1,
                    MPI_COMM_WORLD, MPI_STATUS_IGNORE
                );
            }
            double t1 = MPI_Wtime();
            comm_time += (t1 - t0);

            double tc0 = MPI_Wtime();
            for (int lr = 1; lr <= local_rows; lr++) {
                compute_single_row(lr);
            }
            double tc1 = MPI_Wtime();
            comp_time += (tc1 - tc0);
        }

        std::swap(curr, next);

        if (step % cfg.stat_interval == 0 || step == cfg.steps) {
            double ts0 = MPI_Wtime();
            long long local_counts[3] = {0, 0, 0};
            for (int lr = 1; lr <= local_rows; lr++) {
                for (int c = 0; c < cfg.cols; c++) {
                    uint8_t v = curr[lr * cfg.cols + c];
                    if (v == SUSCEPTIBLE) local_counts[0]++;
                    else if (v == INFECTED) local_counts[1]++;
                    else local_counts[2]++;
                }
            }

            MPI_Reduce(local_counts, global_counts, 3, MPI_LONG_LONG, MPI_SUM, 0, MPI_COMM_WORLD);
            double ts1 = MPI_Wtime();
            comm_time += (ts1 - ts0);

            if (rank == 0) {
                std::cout << "[MPI-" << cfg.mode << " Step " << std::setw(4) << step << "] "
                          << "S=" << global_counts[0] << " I=" << global_counts[1] << " R=" << global_counts[2] << "\n";
            }
        }
    }

    double tg0 = MPI_Wtime();
    std::vector<uint8_t> full_grid;
    std::vector<int> recvcounts(size, 0);
    std::vector<int> displs(size, 0);

    if (rank == 0) {
        full_grid.resize(cfg.rows * cfg.cols);
        for (int r = 0; r < size; r++) {
            int r_rows = base_rows + (r < remainder ? 1 : 0);
            int r_start = r * base_rows + std::min(r, remainder);
            recvcounts[r] = r_rows * cfg.cols;
            displs[r]     = r_start * cfg.cols;
        }
    }

    const uint8_t* send_ptr = (local_rows > 0) ? &curr[1 * cfg.cols] : nullptr;
    MPI_Gatherv(
        send_ptr, local_rows * cfg.cols, MPI_UINT8_T,
        full_grid.data(), recvcounts.data(), displs.data(), MPI_UINT8_T,
        0, MPI_COMM_WORLD
    );
    double tg1 = MPI_Wtime();
    comm_time += (tg1 - tg0);

    double t_total_end = MPI_Wtime();
    double total_time = t_total_end - t_total_start;

    double max_total = 0.0, max_comp = 0.0, max_comm = 0.0;
    MPI_Reduce(&total_time, &max_total, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&comp_time,  &max_comp,  1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&comm_time,  &max_comm,  1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    if (rank == 0) {
        uint64_t checksum = compute_grid_checksum(full_grid, cfg.rows, cfg.cols);
        std::cout << std::fixed << std::setprecision(6);
        std::cout << "FINAL_SUMMARY | mode=" << cfg.mode << " | ranks=" << size
                  << " | grid=" << cfg.rows << "x" << cfg.cols
                  << " | steps=" << cfg.steps
                  << " | S=" << global_counts[0] << " I=" << global_counts[1] << " R=" << global_counts[2]
                  << " | checksum=" << checksum
                  << " | total_time=" << max_total << "s"
                  << " | comp_time=" << max_comp << "s"
                  << " | comm_time=" << max_comm << "s\n";
    }

    MPI_Finalize();
    return 0;
}
EOF