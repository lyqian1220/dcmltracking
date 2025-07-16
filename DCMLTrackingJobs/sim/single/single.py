# generate_sim_job.py
import os
import random
import datetime
import shutil

def generate_sim_job(base_output_dir, total_data_set, dataset_division, max_events_per_script, overwrite_all=False):
    current_dir = os.path.dirname(os.path.abspath(__file__))

    # 定义粒子 PDG 码列表
    particles = ["11", "-11", "13", "-13", "211", "-211", "321", "-321", "2212", "-2212"]
    particle_names = ["e-", "e+", "mu-", "mu+", "pion+", "pion-", "Kaon+", "Kaon-", "proton", "anti-proton"]
    # particles = ['13', '-13' ]
    # particle_names = ['mu-', 'mu+' ]

    n_particles = len(particles)


    # 计算每个数据集的事件数
    train_events = int(total_data_set * dataset_division[0]/n_particles)
    validation_events = int(total_data_set * dataset_division[1]/n_particles)
    test_events = int(total_data_set * dataset_division[2]/n_particles)

    # 创建目录结构
    splits = ["train", "validation", "test"]
    for split, events in zip(splits, [train_events, validation_events, test_events]):
        sim_output_dir = os.path.join(base_output_dir, split, "sim")
        os.makedirs(sim_output_dir, exist_ok=True)

        #copy generated files to the sim output directory
        current_dir = os.path.dirname(os.path.abspath(__file__))
        source_file = os.path.join(current_dir, "run.mac")
        destination_file = os.path.join(sim_output_dir, "run.mac")
        shutil.copy(source_file, destination_file)

        # 生成作业文件
        if events < max_events_per_script:
            num_scripts = 1
            evt_max = events
        else:
            num_scripts = (events + max_events_per_script - 1) // max_events_per_script
            evt_max = max_events_per_script
        print(f"Generating {num_scripts} scripts for {split} with {events} events.")
        print('total events:', events, 'max events per script:', max_events_per_script, 'evt_max:', evt_max)
        for script_id in range(num_scripts):
            for k in range(n_particles):
                # 生成新的 job option 文件
                sim_output_file = os.path.join(sim_output_dir, f"sim_{particle_names[k]}_{script_id}.txt")

                # 检查文件是否存在
                if os.path.exists(sim_output_file) and not overwrite_all:
                    print(f"Skipping existing file: {sim_output_file}")
                    continue

                random_offset = random.randint(0, 1000000)
                seed = int(datetime.datetime.now().timestamp()) + random_offset

                # 读取模板文件内容
                sim_template_path = os.path.join(current_dir, "template_sim_single.txt")
                with open(sim_template_path, "r") as f:
                    sim_content = f.read()

                # 替换模板文件中的变量
                sim_content = sim_content.replace("PARTICLEPDG", particles[k])
                sim_content = sim_content.replace("PARTICLENAME", particle_names[k])
                sim_content = sim_content.replace("SEED", str(seed))
                sim_content = sim_content.replace("FILEID", str(script_id))
                sim_content = sim_content.replace("EVTMAX", str(evt_max))
                sim_content = sim_content.replace("OUTPUTDIR", sim_output_dir)

                with open(sim_output_file, "w") as f:
                    f.write(sim_content)

                print(f"Generated: {sim_output_file}")

                # 生成新的 dump job option 文件
                dump_output_dir = os.path.join(base_output_dir, split)
                dump_output_file = os.path.join(dump_output_dir, f"dump_{particle_names[k]}_{script_id}.txt")

                dump_template_path = os.path.join(current_dir, "template_dump_single.txt")
                with open(dump_template_path, "r") as f:
                    dump_content = f.read()

                dump_content = dump_content.replace("PARTICLENAME", particle_names[k])
                dump_content = dump_content.replace("SEED", str(seed))
                dump_content = dump_content.replace("FILEID", str(script_id))
                dump_content = dump_content.replace("EVTMAX", str(-1))  # 使用 -1 表示处理所有事件
                dump_content = dump_content.replace("INPUTDIR", sim_output_dir)
                dump_content = dump_content.replace("OUTPUTDIR", dump_output_dir)

                with open(dump_output_file, "w") as f:
                    f.write(dump_content)

                print(f"Generated: {dump_output_file}")

if __name__ == "__main__":
    # 示例调用
    generate_sim_job(
        base_output_dir="your_output_dir",
        total_data_set=1_000_000,
        dataset_division=[0.9, 0.05, 0.05],
        max_events_per_script=2000,
        overwrite_all=True
    )