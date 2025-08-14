import os
import random
import datetime
import shutil

def generate_sim_job(base_output_dir, total_data_set, dataset_division, max_events_per_script, overwrite_all=False):
    current_dir = os.path.dirname(os.path.abspath(__file__))

    # 定义粒子 PDG 码和名称列表
    # particles = ['11', '-11', '13', '-13', '211', '-211', '321', '-321', '2212', '-2212']
    # particle_names = ['e-', 'e+', 'mu-', 'mu+', 'pi+', 'pi-', 'K+', 'K-', 'p+', 'p-']
    particles = ['2212', '-2212']
    particle_names = ['p+', 'p-']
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

        # ********** 关键：创建 csv 和 rtraw 子目录 **********
        # 因为模板中已写死 "OUTPUTDIR/csv/..."，所以必须确保这两个目录存在
        csv_dir = os.path.join(split_dir, "csv")  # 对应模板中的 OUTPUTDIR/csv
        rtraw_dir = os.path.join(split_dir, "rtraw")  # 对应模板中的 OUTPUTDIR/rtraw
        os.makedirs(csv_dir, exist_ok=True)  # 自动创建目录（如果不存在）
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

                # 读取模板内容（模板中已包含 csv/ 和 rtraw/ 路径）
                sim_template_path = os.path.join(current_dir, "template_sim_single.txt")
                with open(sim_template_path, "r") as f:
                    sim_content = f.read()

                # 替换模板变量（无需额外处理 csv/rtraw 路径，因为模板已写死）
                sim_content = sim_content.replace("PARTICLEPDG", particles[k])
                sim_content = sim_content.replace("PARTICLENAME", particle_names[k])
                sim_content = sim_content.replace("SEED", str(seed))
                sim_content = sim_content.replace("FILEID", str(script_id))
                sim_content = sim_content.replace("EVTMAX", str(evt_per_script))
                sim_content = sim_content.replace("OUTPUTDIR", split_dir)  # 仅替换基础目录

                # 写入脚本文件
                with open(sim_output_file, "w") as f:
                    f.write(sim_content)

                print(f"Generated: {sim_output_file}")

    print("Job option files generated successfully.")

if __name__ == "__main__":
    generate_sim_job(
        base_output_dir="your_output_dir",
        total_data_set=1_000_000,
        dataset_division=[0.9, 0.05, 0.05],
        max_events_per_script=2000,
        overwrite_all=True
    )