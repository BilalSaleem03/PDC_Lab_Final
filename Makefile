cat << 'EOF' > Makefile
CXX = g++
MPICXX = mpic++
CXXFLAGS = -O3 -std=c++17 -Wall

all: serial_epidemic mpi_epidemic

serial_epidemic: serial_epidemic.cpp epidemic_common.hpp
	$(CXX) $(CXXFLAGS) serial_epidemic.cpp -o serial_epidemic

mpi_epidemic: mpi_epidemic.cpp epidemic_common.hpp
	$(MPICXX) $(CXXFLAGS) mpi_epidemic.cpp -o mpi_epidemic

clean:
	rm -f serial_epidemic mpi_epidemic results.csv
EOF

cat << 'EOF' > run_benchmarks.sh
#!/bin/bash
set -e

make

echo "========================================================"
echo "1. CORRECTNESS VERIFICATION (Awkward Grid: 303x307)"
echo "========================================================"
SERIAL_OUT=$(./serial_epidemic --rows 303 --cols 307 --steps 100 --k 50 | grep "FINAL_SUMMARY")
SERIAL_CHK=$(echo "$SERIAL_OUT" | sed -n 's/.*checksum=\([0-9]*\).*/\1/p')
echo "Serial Checksum: $SERIAL_CHK"

for MODE in blocking nonblocking; do
    for P in 1 2 4 8; do
        MPI_OUT=$(mpiexec --oversubscribe -n $P ./mpi_epidemic --rows 303 --cols 307 --steps 100 --k 50 --mode $MODE | grep "FINAL_SUMMARY")
        MPI_CHK=$(echo "$MPI_OUT" | sed -n 's/.*checksum=\([0-9]*\).*/\1/p')
        if [ "$SERIAL_CHK" == "$MPI_CHK" ]; then
            echo "[PASS] mode=$MODE ranks=$P -> Checksum matches ($MPI_CHK)"
        else
            echo "[FAIL] mode=$MODE ranks=$P -> Expected $SERIAL_CHK, got $MPI_CHK"
            exit 1
        fi
    done
done

echo ""
echo "========================================================"
echo "2. STRONG SCALING BENCHMARK (Fixed 2000x2000 Grid, 200 Steps)"
echo "========================================================"
echo "experiment,mode,ranks,grid,total_time,comp_time,comm_time" > results.csv

./serial_epidemic --rows 2000 --cols 2000 --steps 200 --k 50 | grep "FINAL_SUMMARY"
for MODE in blocking nonblocking; do
    for P in 1 2 4 8; do
        LINE=$(mpiexec --oversubscribe -n $P ./mpi_epidemic --rows 2000 --cols 2000 --steps 200 --k 50 --mode $MODE | grep "FINAL_SUMMARY")
        echo "$LINE"
        T_TOT=$(echo "$LINE" | sed -n 's/.*total_time=\([0-9.]*\)s.*/\1/p')
        T_CMP=$(echo "$LINE" | sed -n 's/.*comp_time=\([0-9.]*\)s.*/\1/p')
        T_CMM=$(echo "$LINE" | sed -n 's/.*comm_time=\([0-9.]*\)s.*/\1/p')
        echo "strong,$MODE,$P,2000x2000,$T_TOT,$T_CMP,$T_CMM" >> results.csv
    done
done

echo ""
echo "========================================================"
echo "3. WEAK SCALING BENCHMARK (500 Rows per Rank x 2000 Cols)"
echo "========================================================"
for MODE in blocking nonblocking; do
    for P in 1 2 4 8; do
        ROWS=$((500 * P))
        LINE=$(mpiexec --oversubscribe -n $P ./mpi_epidemic --rows $ROWS --cols 2000 --steps 200 --k 50 --mode $MODE | grep "FINAL_SUMMARY")
        echo "$LINE"
        T_TOT=$(echo "$LINE" | sed -n 's/.*total_time=\([0-9.]*\)s.*/\1/p')
        T_CMP=$(echo "$LINE" | sed -n 's/.*comp_time=\([0-9.]*\)s.*/\1/p')
        T_CMM=$(echo "$LINE" | sed -n 's/.*comm_time=\([0-9.]*\)s.*/\1/p')
        echo "weak,$MODE,$P,${ROWS}x2000,$T_TOT,$T_CMP,$T_CMM" >> results.csv
    done
done

echo ""
echo "Saved all benchmark timings to results.csv!"
EOF

chmod +x run_benchmarks.sh
make