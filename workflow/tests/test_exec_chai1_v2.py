import os
import sys
from datetime import datetime, timezone
import modal
import hashlib
import json
from pathlib import Path
from uuid import uuid4
from Bio.PDB import MMCIFParser, PDBIO

# Add project root to Python path
project_root = str(Path(__file__).parent.parent.parent)
if project_root not in sys.path:
    sys.path.insert(0, project_root)

from workflow.scripts.exec_chai1 import run


parser = MMCIFParser()
io = PDBIO()


# Reading binder sequences from a txt file
def read_binder_sequences(fn):
    
    with open(fn, 'r') as f:
        lines = f.readlines()
    return [line.strip() for line in lines]


def read_target_sequence():

    for line in open(f"/home/ubuntu/peptide_design/workflow/tests/input/Trop2_sequence.txt", 'r'):
        return line.strip()


# # Running Chai-1 inference for a single binder sequence
# def run(target_sequence: str, binder_sequence: str, output_dir: str):

#     # Creating input fasta file
#     fasta_file = "chai1_input.fasta"
#     with open(fasta_file, 'w') as f:
#         f.write('>protein|name=myprotein\n')
#         f.write(f'{target_sequence}\n')
#         f.write('>protein|name=mypeptide\n')
#         f.write(f'{binder_sequence}\n')
#     print(f"🧬 Created input fasta file")
    
#     print(f"🧬 running Chai inference on {fasta_file}")
#     fasta_content = Path(fasta_file).read_text()
#     inference_config_file = "chai1_default_inference.json"
#     print(f"🧬 loading Chai inference config from {inference_config_file}")
#     inference_config = json.loads(Path(inference_config_file).read_text())
#     run_id = hashlib.sha256(uuid4().bytes).hexdigest()[:8]  # short id
#     print(f"🧬 running inference with {run_id=}")

#     # Running Chai inference
#     f_chai1 = modal.Function.from_name("chai1_app", "chai1_inference")
#     results = f_chai1.remote(fasta_content, inference_config, run_id)

#     # Saving results
#     output_dir = Path(output_dir)
#     output_dir.mkdir(parents=True, exist_ok=True)
#     print(f"🧬 saving results to disk locally in {output_dir}")
#     for ii, (scores, cif) in enumerate(results):
#         (Path(output_dir) / f"{run_id}-scores.model_idx_{ii}.npz").write_bytes(scores)
#         (Path(output_dir) / f"{run_id}-preds.model_idx_{ii}.cif").write_text(cif)

#     # Converting cif files to pdb files
#     print(f"🧬 Converting cif files to pdb files:")
#     for file in output_dir.glob("*.cif"):
#         print(f"🧬 Converting {file} to pdb")
#         structure = parser.get_structure("structure", file)
#         io.set_structure(structure)
#         io.save(file.with_suffix(".pdb"))


# Running Chai-1 inference for a batch of binder sequences
def run_batch(index: int, bindersequences_fn: str, target_sequence: str):

    binder_sequences = read_binder_sequences(bindersequences_fn)

    for binder_sequence in binder_sequences:
        print(f"\nRunning Chai inference on {binder_sequence}\n")
        run(
            target_sequence=target_sequence, 
            binder_sequence=binder_sequence,
            output_dir=f"results/{target}/chai1_output/{index}"
        )
        

if __name__ == "__main__":


    # Remove this part later:
    target_sequence = 'GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEAGSHTVQRMYGCDVGSDWRFLRGYHQYAYDGKDYIALKEDLRSWTAADMAAQTTKHKWEAAHVAEQLRAYLEGTCVEWLRRYLENGKETLQRTDAPKTHMTHHAVSDHEATLRCWALSFYPAEITLTWQRDGEDQTQDTELVETRPAGDGTFQKWAAVVVPSGQEQRYTCHVQHEGLPKPLTLRWEP'
    binder_sequence = 'FLNKDLEVDGHFVTM'
    run(
        target_sequence=target_sequence, 
        binder_sequence=binder_sequence,
        output_dir=f"results/validation/4u6y/chai1_output"
    )
    quit()


    target = "Trop2"

    outdir = "/home/ubuntu/peptide_design/workflow/tests/output/{target}/chai1_output"
    inputdir = "/home/ubuntu/peptide_design/workflow/tests/input/chai1_input"

    # Reading target sequence from file
    target_sequence = read_target_sequence()

    # Creating output directory if it doesn't exist
    if not os.path.exists(outdir):
        os.makedirs(outdir)  

    # Running Chai-1 inference for each proteinmpnn output
    for root, dirs, _ in os.walk(inputdir):
        for dir_name in dirs:
            dir_path = os.path.join(root, dir_name)
            run_batch(
                index=dir_name,
                bindersequences_fn=os.path.join(dir_path, "sequences.txt"),
                target_sequence=target_sequence
            )

    # Write current date and time to file
    with open(f"results/{target}/chai1_completed.txt", 'w') as f:
        f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))


