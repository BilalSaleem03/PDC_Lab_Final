# Project 4: Epidemic Spread on a City Grid (Distributed Simulation with MPI)

**Course:** CSC-334: Parallel and Distributed Computing (Lab)  
**Department:** Department of Computer Science, COMSATS University Islamabad  
**Section:** BCS-8B  
**Instructor:** Miss Anum Zehra  
**Team Members:** Bilal Saleem (Partner A) & [Partner Name] (Partner B)  

---

## 1. Overview

This project implements a distributed-memory Susceptible–Infected–Recovered (**SIR**) epidemic simulation across a 2D city grid ($R \times C$ cells) over $T$ discrete time steps using C++17 and Open MPI. 

### Key Features
* **Serial Baseline (`serial_epidemic.cpp`):** Single-process ground-truth implementation with double-buffered grid updates (`curr` and `next`).
* **1D Horizontal Strip Decomposition (`mpi_epidemic.cpp`):** Partitions the grid across $p$ MPI ranks, cleanly handling uneven grid dimensions via remainder distribution and `MPI_Gatherv`.
* **Two Halo Exchange Implementations:**
  * `--mode blocking`: Paired `MPI_Sendrecv` calls with `MPI_PROC_NULL` boundary handling to guarantee deadlock-free communication.
  * `--mode nonblocking`: Overlaps communication with computation by posting `MPI_Irecv`/`MPI_Isend`, computing interior rows (`2 .. local_rows - 1`) while halo rows are in transit, synchronizing with `MPI_Waitall`, and then updating the 2 border rows.
* **Rank-Independent Deterministic RNG (`epidemic_common.hpp`):** Uses a counter-based SplitMix64 hash keyed on `(seed, step, global_r, global_c)` so simulations produce bit-for-bit identical results across `1, 2, 4, and 8` ranks.
* **Periodic Global Collectives:** Aggregates city-wide `(S, I, R)` counts every $k$ steps via `MPI_Reduce` and reconstructs the final grid onto Rank 0 via `MPI_Gatherv`.

---

## 2. Repository Structure

```text
csc334_project4/
├── epidemic_common.hpp     # Shared SIR constants, SplitMix64 RNG, and 64-bit checksum
├── serial_epidemic.cpp     # Single-process serial baseline
├── mpi_epidemic.cpp        # Distributed MPI version (blocking & non-blocking modes)
├── Makefile                # Compilation rules (-O3 -std=c++17 -Wall)
├── run_benchmarks.sh       # Automated correctness verifier & strong/weak scaling script
├── results.csv             # Generated benchmark timing output
└── README.md               # Build, verification, and execution instructions
```

---

## 3. Prerequisites & Hardware Environment

* **OS / Environment:** Ubuntu Linux (WSL2 on Windows 11)
* **Compiler:** `g++` and `mpic++` (GCC supporting C++17)
* **MPI Implementation:** Open MPI (`mpiexec`)
* **Benchmark Hardware:** 6 Physical CPU Cores (12 Logical Threads). Note that running `8` MPI ranks (`-n 8`) uses `--oversubscribe` because $p = 8$ exceeds the 6 physical cores.

To verify your environment before building:
```bash
g++ --version
mpic++ --version
mpiexec --version
```

---

## 4. Build Instructions

Compile both the serial baseline (`serial_epidemic`) and the distributed MPI executable (`mpi_epidemic`) using the provided `Makefile`:

```bash
make
```

To clean all compiled binaries and generated CSV files:
```bash
make clean
```

---

## 5. Running the Simulation

### Command-Line Arguments
Both executables accept the following optional flags:
* `--rows <int>` : Grid height $R$ (default: `1000`)
* `--cols <int>` : Grid width $C$ (default: `1000`)
* `--steps <int>` : Number of simulation time steps $T$ (default: `200`)
* `--k <int>` : Interval $k$ for collecting global `(S, I, R)` statistics (default: `20`)
* `--seed <uint64>` : Deterministic RNG seed (default: `42`)
* `--mode <blocking|nonblocking>` : Halo exchange mode for `mpi_epidemic` (default: `blocking`)

### Example Single Runs
```bash
# 1. Run the serial baseline
./serial_epidemic --rows 500 --cols 500 --steps 100 --k 25

# 2. Run MPI with blocking halo exchange (MPI_Sendrecv) on 4 processes
mpiexec -n 4 ./mpi_epidemic --rows 500 --cols 500 --steps 100 --k 25 --mode blocking

# 3. Run MPI with non-blocking overlapped halo exchange (MPI_Isend/Irecv/Waitall) on 4 processes
mpiexec -n 4 ./mpi_epidemic --rows 500 --cols 500 --steps 100 --k 25 --mode nonblocking
```
*(Verify that all three runs output identical `S`, `I`, `R` counts at steps `25, 50, 75, 100` and identical 64-bit `checksum` values.)*

---

## 6. Automated Correctness Verification & Benchmarking

The `run_benchmarks.sh` script automates three test suites:
1. **Correctness Check (Awkward Prime Grid `303 x 307`):** Verifies exact 64-bit checksum agreement against `serial_epidemic` across `1, 2, 4, and 8` ranks for both `blocking` and `nonblocking` modes.
2. **Strong Scaling Benchmark:** Fixed `2000 x 2000` grid (200 steps) across `1, 2, 4, and 8` ranks.
3. **Weak Scaling Benchmark:** Fixed workload of `500 x 2000` cells per rank (`500x2000` at $p=1$ up to `4000x2000` at $p=8$).

### Run Once
```bash
chmod +x run_benchmarks.sh
./run_benchmarks.sh
```
All timings (`total_time`, `comp_time`, `comm_time`) are saved to `results.csv`.

### Run 5 Trials (For Median Benchmarking)
To reproduce the 5-trial median results reported in the final document:
```bash
for i in 1 2 3 4 5; do
    echo "=== Benchmark Trial $i / 5 ==="
    ./run_benchmarks.sh
    cp results.csv "run${i}.csv"
done
```