import os
import random
import datetime

#--------------
# User setup
sim_output_dir = "."
dump_input_dir = sim_output_dir
dump_output_dir = "."
sim_evtmax = 10000
dump_evtmax = -1
#--------------

# 定义粒子 PDG 码列表
particle = ["-11", "11", "-13", "13", "211", "-211", "321", "-321", "2212", "-2212"]
particle_name = ["e-", "e+", "mu-", "mu+", "pion+", "pion-", "Kaon+", "Kaon-", "proton", "anti-proton"]

base_seed = int(datetime.datetime.now().timestamp())

overwrite_all = False

# 遍历粒子 PDG 码列表
for k in range(len(particle)):
    # 生成新的 joboption 文件
    sim_output_file = f"sim_displaced_{particle_name[k]}.txt"

    # 检查文件是否存在
    if os.path.exists(sim_output_file):
        if not overwrite_all:
            response = input(f"The file {sim_output_file} already exists. Do you want to overwrite it? (y/N/a): ").strip().lower()
            if response == 'a':
                overwrite_all = True
            elif response != 'y':
                print(f"Skipping the generation of {sim_output_file}.")
                continue

    random_offset = random.randint(0, 1000000)
    seed = base_seed + random_offset

    # 读取模板文件内容
    with open("template_sim_displaced.txt", "r") as f:
        sim_content = f.read()

    # 替换模板文件中的变量
    sim_content = sim_content.replace("PARTICLEPDG", particle[k])
    sim_content = sim_content.replace("PARTICLENAME", particle_name[k])
    sim_content = sim_content.replace("SEED", str(seed))
    sim_content = sim_content.replace("EVTMAX", str(sim_evtmax))
    sim_content = sim_content.replace("OUTPUTDIR", sim_output_dir)

    with open(sim_output_file, "w") as f:
        f.write(sim_content)

    print(sim_output_file)

    # 生成新的 dump joboption 文件
    dump_output_file = f"dump_displaced_{particle_name[k]}.txt"

    # 读取模板文件内容
    with open("template_dump_displaced.txt", "r") as f:
        dump_content = f.read()

    dump_content = dump_content.replace("PARTICLENAME", particle_name[k])
    dump_content = dump_content.replace("SEED", str(seed))
    dump_content = dump_content.replace("EVTMAX", str(dump_evtmax))
    dump_content = dump_content.replace("INPUTDIR", sim_output_dir)
    dump_content = dump_content.replace("OUTPUTDIR", dump_output_dir)

    with open(dump_output_file, "w") as f:
        f.write(dump_content)


    print(dump_output_file)

print("Job option files generated successfully.")
