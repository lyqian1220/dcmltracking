#!/bin/bash

# Base directory containing train, validation, test folders
BASE_DIR="/sharefs/bes/lyqian1220/dataset/dataset_test"

# Dataset splits
SPLITS=("train" "validation" "test")

# 遍历每个数据集目录
for split in "${SPLITS[@]}"; do
    SCRIPT_DIR="${BASE_DIR}/${split}"
    
    # 检查目录是否存在
    if [ ! -d "$SCRIPT_DIR" ]; then
        echo "Warning: Directory $SCRIPT_DIR does not exist. Skipping..."
        continue
    fi
    
    # 匹配当前目录下所有的 txt 文件（排除日志文件）
    txt_files=$(ls -1 "${SCRIPT_DIR}/sim_"*.txt 2>/dev/null | grep -vE "\.log$|\.err$")
    
    # 如果没有找到对应文件，跳过
    if [ -z "$txt_files" ]; then
        echo "Warning: No simulation txt files found in $SCRIPT_DIR. Skipping..."
        continue
    fi
    
    # 统计文件数量（即需要提交的进程数）
    N_PROCESSES=$(echo "$txt_files" | wc -l)
    
    # 提取基础文件名（用于构建提交参数）
    # 假设文件名格式统一为 sim_xxx_数字.txt，提取前缀部分
    first_file=$(echo "$txt_files" | head -n 1)
    SCRIPT_BASE=$(echo "$first_file" | sed -E 's/(sim_.+_)[:digit:]+\.txt/\1/')
    
    # 输出统计信息
    echo "Found $N_PROCESSES simulation files in $SCRIPT_DIR"
    
    # 提交作业
    LOG_BASE="${SCRIPT_DIR}/sim_"
    
    echo "Submitting $N_PROCESSES jobs in $split !!!!!!"
    hep_sub map_func.sh \
        -argu "${SCRIPT_BASE}%{ProcId}.txt" \
        -n "$N_PROCESSES" \
        -o "${LOG_BASE}%{ProcId}.txt.log" \
        -e "${LOG_BASE}%{ProcId}.txt.err"
    
    if [ $? -eq 0 ]; then
        echo "Successfully submitted jobs in $split"
    else
        echo "Error submitting jobs in $split"
    fi
done

echo "All simulation jobs submitted."