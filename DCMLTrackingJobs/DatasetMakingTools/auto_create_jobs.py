import os
import random
import datetime

# User setup
base_output_dir = "/sharefs/bes/lyqian1220/dataset/250713_ee"  # Base directory for train/validation/test
train_scripts = 100     # Number of simulation scripts for train dataset
validation_scripts = 25 # Number of simulation scripts for validation dataset
test_scripts = 10      # Number of simulation scripts for test dataset
events_per_script = 1000  # Number of events per simulation script
dump_evtmax = -1      # Use -1 for dump to process all events

# Define particle PDG codes and names
# particle = ["11", "-11", "13", "-13", "211", "-211", "321", "-321", "2212", "-2212"]
# particle_name = ["e-", "e+", "mu-", "mu+", "pion+", "pion-", "Kaon+", "Kaon-", "proton", "anti-proton"]
particle = ["11", "-11"]
particle_name = ["e-", "e+"]

# Base seed for reproducibility
base_seed = int(datetime.datetime.now().timestamp())

# Define dataset splits and their script counts
splits = {
    "train": train_scripts,
    "validation": validation_scripts,
    "test": test_scripts
}

# Create directory structure for train, validation, test
for split in splits:
    os.makedirs(os.path.join(base_output_dir, split, "sim", "scripts"), exist_ok=True)
    os.makedirs(os.path.join(base_output_dir, split, "csv", "scripts"), exist_ok=True)
    os.makedirs(os.path.join(base_output_dir, split, "csv", "rtraw"), exist_ok=True)

# Process each split
for split, num_scripts in splits.items():
    sim_output_dir = os.path.join(base_output_dir, split, "sim")
    csv_output_dir = os.path.join(base_output_dir, split, "csv")
    rtraw_output_dir = os.path.join(csv_output_dir, "rtraw")
    sim_scripts_dir = os.path.join(base_output_dir, split, "sim", "scripts")
    csv_scripts_dir = os.path.join(base_output_dir, split, "csv", "scripts")
    
    # Generate job option files for each particle and script
    for script_id in range(num_scripts):
        for k in range(len(particle)):
            # Generate simulation job option file
            sim_output_file = os.path.join(sim_scripts_dir, f"sim_{particle_name[k]}_{script_id}.txt")
            
            # Generate unique seed for this split, script, and particle
            random_offset = random.randint(0, 1000000)
            seed = base_seed + random_offset + hash(split + str(script_id)) % 1000000
            
            # Read simulation template
            with open("template_sim_single.txt", "r") as f:
                sim_content = f.read()
            
            # Replace template placeholders
            sim_content = sim_content.replace("PARTICLEPDG", particle[k])
            sim_content = sim_content.replace("PARTICLENAME", f"{particle_name[k]}_{script_id}")
            sim_content = sim_content.replace("SEED", str(seed))
            sim_content = sim_content.replace("EVTMAX", str(events_per_script))
            sim_content = sim_content.replace("OUTPUTDIR", sim_output_dir)
            
            # Write simulation job option file
            with open(sim_output_file, "w") as f:
                f.write(sim_content)
            
            print(f"Generated: {sim_output_file}")
            
            # Generate dump job option file
            dump_output_file = os.path.join(csv_scripts_dir, f"dump_{particle_name[k]}_{script_id}.txt")
            
            # Read dump template
            with open("template_dump_single.txt", "r") as f:
                dump_content = f.read()
            
            # Replace template placeholders
            dump_content = dump_content.replace("PARTICLENAME", f"{particle_name[k]}_{script_id}")
            dump_content = dump_content.replace("SEED", str(seed))
            dump_content = dump_content.replace("EVTMAX", str(dump_evtmax))
            dump_content = dump_content.replace("INPUTDIR", sim_output_dir)
            dump_content = dump_content.replace("OUTPUTCSVDIR", csv_output_dir)
            dump_content = dump_content.replace("OUTPUTRTRAWDIR", rtraw_output_dir)

            # Write dump job option file
            with open(dump_output_file, "w") as f:
                f.write(dump_content)
            
            print(f"Generated: {dump_output_file}")

print("Job option files for train, validation, and test datasets generated successfully.")