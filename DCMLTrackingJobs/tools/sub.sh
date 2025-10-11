#!/bin/bash

# 基础目录
BASE_DIR="/sharefs/bes/lyqian1220/dataset_v1/single/pipi_curl1"
# 数据集拆分
SPLITS=("train" "validation")
# 粒子类型变量（可根据需要添加其他类型，如e+、e-等）
PARTICLES=("pi+")

# 遍历每个数据集目录
for split in "${SPLITS[@]}"; do
    SCRIPT_DIR="${BASE_DIR}/${split}"
    
    # 检查目录是否存在
    if [ ! -d "$SCRIPT_DIR" ]; then
        echo "Warning: Directory $SCRIPT_DIR does not exist. Skipping..."
        continue
    fi
    
    # 遍历每种粒子类型
    for particle in "${PARTICLES[@]}"; do
        # 匹配当前粒子类型的txt文件（排除日志和错误文件）
        txt_files=$(find "$SCRIPT_DIR" -maxdepth 1 -type f -name "sim_${particle}_*.txt" ! -name "*.log" ! -name "*.err" | sort -V)
        
        # 如果没有找到对应文件，跳过
        if [ -z "$txt_files" ]; then
            echo "Warning: No simulation files for $particle in $SCRIPT_DIR. Skipping..."
            continue
        fi
        
        # 统计文件数量
        N_PROCESSES=$(echo "$txt_files" | wc -l)
        
        # 生成作业参数模板和日志模板
        first_file=$(echo "$txt_files" | head -n 1)
        SCRIPT_TEMPLATE=$(echo "$first_file" | sed -E "s/(_)[0-9]+\.txt$/\1%{ProcId}.txt/")
        LOG_BASE=$(echo "$first_file" | sed -E "s/([0-9]+\.txt)$/%{ProcId}.txt/")
        
        # 输出信息并提交作业
        echo "Found $N_PROCESSES $particle files in $SCRIPT_DIR"
        echo "Submitting $N_PROCESSES jobs for $particle in $split !!!!!!"
        
        hep_sub map_func.sh \
            -argu "$SCRIPT_TEMPLATE" \
            -n "$N_PROCESSES" \
            -o "${LOG_BASE}.log" \
            -e "${LOG_BASE}.err"
        
        if [ $? -eq 0 ]; then
            echo "Successfully submitted $particle jobs in $split"
        else
            echo "Error submitting $particle jobs in $split"
        fi
    done
done

echo "All simulation jobs submitted."
