#!/bin/bash

# This script compiles the C++ code and runs simulations for various matrix sizes.
# The output is saved to a CSV file for easy plotting.

# --- Configuration ---
# The C++ source file name
SOURCE_FILE="matrix_multiplication.cpp"
# The name of the compiled executable
EXECUTABLE="matrix_multiply"
# The output file for timing results
OUTPUT_FILE="results.csv"
# The number of times to run the multiplication for each dimension to get an average
NUM_RUNS=5

# A list of matrix dimensions to test.
# Choose a range that demonstrates the performance characteristics.
# Start small and increase. The step size can grow for larger dimensions.
DIMENSIONS="8 16 24 32 48 64 97 125 182 236 384 512 537"

# --- Compilation ---
echo "Compiling ${SOURCE_FILE}..."
# Use g++ with the C++17 standard and level 2 optimization for performance.
g++ -std=c++17 -O2 "${SOURCE_FILE}" -o "${EXECUTABLE}"

# Check if compilation was successful
if [ $? -ne 0 ]; then
    echo "Compilation failed. Please check the C++ code for errors."
    exit 1
fi
echo "Compilation successful. Executable created: ${EXECUTABLE}"
echo ""

# --- Simulation ---
echo "Running simulations... This may take a while."

# Create or clear the output file and add a header
echo "dimension,algorithm,time_microseconds" > "${OUTPUT_FILE}"

# Loop through each specified dimension
for N in ${DIMENSIONS}; do
    echo "Testing dimension n = ${N}..."
    # Run the C++ program with the current dimension and number of runs,
    # and append its output to the results file.
    ./"${EXECUTABLE}" "${N}" "${NUM_RUNS}" >> "${OUTPUT_FILE}"
done

# --- Cleanup ---
echo ""
echo "Simulations complete."
echo "Results have been saved to ${OUTPUT_FILE}."
echo "You can now use a plotting tool (like Gnuplot or Python's Matplotlib) to visualize the data."
# You can optionally remove the executable after the script finishes.
# rm "${EXECUTABLE}"
