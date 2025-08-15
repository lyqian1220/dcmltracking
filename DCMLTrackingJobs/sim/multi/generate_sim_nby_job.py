import os
import random
import datetime
import shutil

def generate_sim_nby_job(base_output_dir, total_data_set, dataset_division, max_events_per_script, overwrite_all=False):
    current_dir = os.path.dirname(os.path.abspath(__file__))

    
    particles = ['211 -211']
    particle_names = ['nby']
    n_particles = len(particles)

    # 计算每个粒子在每个数据集的事件数
    train_events = int(total_data_set * dataset_division[0] / n_particles)
    validation_events = int(total_data_set * dataset_division[1] / n_particles)
    test_events = int(total_data_set * dataset_division[2] / n_particles)

    # 定义数据集类型与对应的事件数
    splits = [
        ("train", train_events),
        ("validation", validation_events),
        ("test", test_events)
    ]

    # 获取源文件 run.mac 的路径
    source_mac = os.path.join(current_dir, "run.mac")
    if not os.path.exists(source_mac):
        print(f"Error: run.mac not found in {current_dir}")
        return

    # 为每个数据集生成作业文件
    for split_name, events in splits:
        # 数据集主目录（train/validation/test）
        split_dir = os.path.join(base_output_dir, split_name)
        os.makedirs(split_dir, exist_ok=True)

        # 创建 csv 和 rtraw 子目录
        csv_dir = os.path.join(split_dir, "csv")
        rtraw_dir = os.path.join(split_dir, "rtraw")
        os.makedirs(csv_dir, exist_ok=True)
        os.makedirs(rtraw_dir, exist_ok=True)
        print(f"Ensured subdirectories: {csv_dir}, {rtraw_dir}")

        # 复制 run.mac 到数据集主目录
        dest_mac = os.path.join(split_dir, "run.mac")
        if not os.path.exists(dest_mac) or overwrite_all:
            shutil.copy(source_mac, dest_mac)
            print(f"Copied run.mac to {split_dir}")
        else:
            print(f"Skipping existing run.mac in {split_dir}")

        # 计算脚本数量
        if events <= 0:
            print(f"Skipping {split_name} (0 events)")
            continue
            
        if events < max_events_per_script:
            num_scripts = 1
            evt_per_script = events
        else:
            num_scripts = (events + max_events_per_script - 1) // max_events_per_script
            evt_per_script = max_events_per_script

        print(f"Generating {num_scripts} scripts for {split_name} with {events} total events")

        # 生成每个脚本文件
        for script_id in range(num_scripts):
            if script_id == num_scripts - 1 and events % max_events_per_script != 0:
                evt_per_script = events % max_events_per_script

            # ********** 生成随机 MinPhi 和 MaxPhi **********
            # 约束1：MinPhi 最大为 3.14 - 0.5（确保 MaxPhi 至少比它大0.5且不超过3.14）
            min_phi_min = -3.14
            min_phi_max = 3.14 - 0.5  # 2.64
            min_phi = random.uniform(min_phi_min, min_phi_max)

            # 约束2：MaxPhi 需在 [min_phi + 0.5, min_phi + 1] 之间，且不超过3.14
            max_phi_min = min_phi + 0.5
            max_phi_max = min(min_phi + 1, 3.14)  # 防止超过上限
            max_phi = random.uniform(max_phi_min, max_phi_max)

            # 保留6位小数，避免浮点数精度问题
            min_phi = round(min_phi, 2)
            max_phi = round(max_phi, 2)

            for k in range(n_particles):
                sim_output_file = os.path.join(
                    split_dir,
                    f"sim_{particle_names[k]}_{script_id}.txt"
                )

                if os.path.exists(sim_output_file) and not overwrite_all:
                    print(f"Skipping existing file: {sim_output_file}")
                    continue

                # 生成随机种子
                random_offset = random.randint(0, 1000000)
                seed = int(datetime.datetime.now().timestamp()) + random_offset

                # 读取模板内容
                sim_template_path = os.path.join(current_dir, "template_sim_nby.txt")
                with open(sim_template_path, "r") as f:
                    sim_content = f.read()

                # 替换模板变量（新增 MinPhi 和 MaxPhi 的替换）
                sim_content = sim_content.replace("PARTICLEPDG", particles[k])
                sim_content = sim_content.replace("PARTICLENAME", particle_names[k])
                sim_content = sim_content.replace("SEED", str(seed))
                sim_content = sim_content.replace("FILEID", str(script_id))
                sim_content = sim_content.replace("EVTMAX", str(evt_per_script))
                sim_content = sim_content.replace("OUTPUTDIR", split_dir)
                # 替换 MinPhi 和 MaxPhi
                sim_content = sim_content.replace("MINPHI", str(min_phi))
                sim_content = sim_content.replace("MAXPHI", str(max_phi))

                # 写入脚本文件
                with open(sim_output_file, "w") as f:
                    f.write(sim_content)

                print(f"Generated: {sim_output_file} (MinPhi: {min_phi}, MaxPhi: {max_phi})")

    print("Job option files generated successfully.")

if __name__ == "__main__":
    generate_sim_nby_job(  # 注意函数名修正为 generate_sim_nby_job
        base_output_dir="your_output_dir",
        total_data_set=1_000_000,
        dataset_division=[0.9, 0.05, 0.05],
        max_events_per_script=2000,
        overwrite_all=True
    )