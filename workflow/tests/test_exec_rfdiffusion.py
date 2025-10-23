import os
import sys
from pathlib import Path
import subprocess

# Add project root to Python path
project_root = str(Path(__file__).parent.parent.parent)
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from datetime import datetime, timezone
from workflow.scripts.exec_rfdiffusion import run

# RFdiffusion parameters
target = "Trop2"
num_designs = 3
contigs = "[A32-268/0 16-20]"
# hotspot_res = "A237,A238,A239,A240,A241,A242,A243,A244,A245,A246,A247,A248,A249,A250,A251,A252"
hotspot_res = ""
noise_scale_ca = 1
noise_scale_frame = 1

# Input target pdb file path
input_target_pdb_path = f"input/{target}.pdb"

# Run RFdiffusion
rfdiffusion_res = run(input_target_pdb_path, contigs, hotspot_res, num_designs, noise_scale_ca, noise_scale_frame)

# Creating output directory if it doesn't exist
if not os.path.exists(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/rfdiffusion_output"):
    os.makedirs(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/rfdiffusion_output")

# with open(f"workflow/tests/output/{target}/rfdiffusion_output/output.zip", 'wb') as f:
#     f.write(rfdiffusion_res)

# Writing output pdb files
counter = 0
for key in rfdiffusion_res.keys():
    if key.endswith('.pdb'):
        counter += 1
        output_pdb_content = rfdiffusion_res[key]
        with open(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/rfdiffusion_output/output_{counter}.pdb", 'w') as f:
            f.write(output_pdb_content)

# Running contactbased_scoring.py
cmd_str = "python3 /home/ubuntu/peptide_design/workflow/scripts/contactbased_scoring.py"
cmd_str += " --n-required 3 --cutoff 5.0"
if hotspot_res != "":
    cmd_str += f" --hotspots {hotspot_res}"
cmd_str += f" --output /home/ubuntu/peptide_design/workflow/tests/output/{target}/rfdiffusion_output/contact_based_scores.csv"
cmd_str += f" /home/ubuntu/peptide_design/workflow/tests/output/{target}/rfdiffusion_output/*.pdb"
subprocess.run(
    cmd_str.split(),
    check=True
)

# Write current date and time to file
with open(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/rfdiffusion_completed.txt", 'w') as f:
    f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
