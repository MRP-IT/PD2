import os
from datetime import datetime, timezone
import sys
from pathlib import Path

# Add project root to Python path
project_root = str(Path(__file__).parent.parent.parent)
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from workflow.scripts.exec_alphafold_multi import run, extract_sequence


def read_peptide_sequence():

    seqs = []
    for line in open(f"/home/ubuntu/peptide_design/workflow/tests/input/proteinmpnn_sequences.txt", 'r'):
        seqs.append(line.strip())

    return seqs[0]


def read_target_sequence():

    for line in open(f"/home/ubuntu/peptide_design/workflow/tests/input/Trop2_sequence.txt", 'r'):
        return line.strip()


target = "Trop2"
target_sequence = read_target_sequence()

print(target_sequence)

# Creating output directory if it doesn't exist
outdir = f"/home/ubuntu/peptide_design/workflow/tests/output/{target}/alphafold_multimer_output"
if not os.path.exists(outdir):
    os.makedirs(outdir)

binder_sequence = read_peptide_sequence()

# Running Alphafold Multimer
alphafold_multimer_res = run(target_sequence=target_sequence, binder_sequence=binder_sequence, add_sortase_motif=True)
        
# Writing output zip file
with open(f"{outdir}/output.zip", 'wb') as f:
    f.write(alphafold_multimer_res)
        
# Write current date and time to file
with open(f"{outdir}/completed.txt", 'w') as f:
    f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))

