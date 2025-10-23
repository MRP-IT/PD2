import os
from datetime import datetime, timezone
import sys
from pathlib import Path

# Add project root to Python path
project_root = str(Path(__file__).parent.parent.parent)
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from workflow.scripts.exec_proteinmpnn import run

target = "Trop2"
input_pdb_files_path = f"/home/ubuntu/peptide_design/workflow/tests/input/rfdiffusion_output.pdb"

# Reading input pdb file content
with open(input_pdb_files_path, 'r') as f:
    input_pdb_content = ''.join([line for line in f if line.startswith('ATOM') and line[21] == 'A'])

# ProteinMPNN parameters
num_seq_per_struct = 3
sampling_temp = 0.1

# Running proteinmpnn
proteinmpnn_res = run(sampling_temperature=sampling_temp, num_seq_per_struct=num_seq_per_struct, input_pdb_content=input_pdb_content)

# Creating output directory if it doesn't exist
if not os.path.exists(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/proteinmpnn_output"):
    os.makedirs(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/proteinmpnn_output")

# Writing output fa files
for key in proteinmpnn_res.keys():
    if key.endswith('.fa'):
        output_fa_content = proteinmpnn_res[key]
        with open(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/proteinmpnn_output/output.fa", 'w') as f:
            f.write(output_fa_content)

# Extracting sequences from output.fa into a txt file
first = True
with open(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/proteinmpnn_output/output.fa", 'r') as f, \
    open(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/proteinmpnn_output/sequences.txt", 'w') as o:
    for line in f:
        if line.startswith('>'):
            continue
        if not first:
            o.write(line.strip() + '\n')
        first = False
        

# with open(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/proteinmpnn_output/output.zip", 'wb') as f:
#      f.write(proteinmpnn_res)

# Write current date and time to file
with open(f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/proteinmpnn_completed.txt", 'w') as f:
    f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
