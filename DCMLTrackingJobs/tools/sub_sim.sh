#!/bin/bash

# Base directory containing train, validation, test folders
BASE_DIR="/sharefs/bes/lyqian1220/dataset/pipi4RL"

# Dataset splits
# SPLITS=("train" "validation" "test")
SPLITS=("train" "validation" "test")

# Particle names (需与生成的sim_xxx_*.txt中的粒子名一致)
PARTICLES=("pi-" "pi+")  # 这里根据你的实际粒子名修改（原示例是mu-和mu+）

# 遍历每个数据集目录
for split in "${SPLITS[@]}"; do
    SCRIPT_DIR="${BASE_DIR}/${split}"
    
    # 检查目录是否存在
    if [ ! -d "$SCRIPT_DIR" ]; then
        echo "Warning: Directory $SCRIPT_DIR does not exist. Skipping..."
        continue
    fi
    
    # 遍历每个粒子
    for particle in "${PARTICLES[@]}"; do
        # 匹配当前粒子的所有txt文件（格式：sim_粒子名_数字.txt）
        # 使用ls统计文件数量，并提取最大序号（确保覆盖所有文件）
        txt_files=$(ls -1 "${SCRIPT_DIR}/sim_${particle}_"*.txt 2>/dev/null)
        
        # 如果没有找到对应文件，跳过
        if [ -z "$txt_files" ]; then
            echo "Warning: No txt files found for $particle in $split. Skipping..."
            continue
        fi
        
        # 统计文件数量（即需要提交的进程数）
        N_PROCESSES=$(echo "$txt_files" | wc -l)
        
        # 输出统计信息
        echo "Found $N_PROCESSES files for $particle in $split"
        
        # 提交作业（%{ProcId}会自动匹配0到N_PROCESSES-1的序号）
        SCRIPT_BASE="${SCRIPT_DIR}/sim_${particle}_"
        LOG_BASE="${SCRIPT_DIR}/sim_${particle}_"
        
        echo "Submitting $N_PROCESSES jobs for $particle in $split !!!!!!"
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