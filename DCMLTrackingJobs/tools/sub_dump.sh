#!/bin/bash

# Base directory containing train, validation, test folders
BASE_DIR="."

# Dataset splits and their manual process counts
declare -A PROCESS_COUNTS
PROCESS_COUNTS["train"]=100     # Number of processes for train
PROCESS_COUNTS["validation"]=25  # Number of processes for validation
PROCESS_COUNTS["test"]=10        # Number of processes for test

# Dataset splits
SPLITS=("train" "validation" "test")

# Particle names (from your Python script)
PARTICLES=("e-" "e+")

# Iterate over each split
for split in "${SPLITS[@]}"; do
    SCRIPT_DIR="${BASE_DIR}/${split}/csv/scripts"
    
    # Check if script directory exists
    if [ ! -d "$SCRIPT_DIR" ]; then
        echo "Warning: Directory $SCRIPT_DIR does not exist. Skipping..."
        continue
    fi
    
    # Set the number of processes for this split
    N_PROCESSES=${PROCESS_COUNTS[$split]}
    if [ -z "$N_PROCESSES" ]; then
        echo "Error: No process count defined for $split. Skipping..."
        continue
    fi
    
    # Iterate over each particle
    for particle in "${PARTICLES[@]}"; do
        # Define base script name pattern
        SCRIPT_BASE="${SCRIPT_DIR}/dump_${particle}_"
        LOG_BASE="${SCRIPT_DIR}/dump_${particle}_"
        ERR_BASE="${SCRIPT_DIR}/dump_${particle}_"
        
        # Submit job for this particle
        echo "Submitting job for $particle in $split with -n $N_PROCESSES"
        hep_sub map_func.sh \
            -argu "${SCRIPT_BASE}%{ProcId}.txt" \
            -n "$N_PROCESSES" \
            -o "${LOG_BASE}%{ProcId}.txt.log" \
            -e "${LOG_BASE}%{ProcId}.txt.err"
        
        if [ $? -eq 0 ]; then
            echo "Successfully submitted: $particle jobs in $split"
        else
            echo "Error submitting: $particle jobs in $split"
        fi
    done
done

echo "All simulation jobs submitted."
