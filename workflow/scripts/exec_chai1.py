import os
from datetime import datetime, timezone
import modal
import hashlib
import json
from pathlib import Path
from uuid import uuid4
from Bio.PDB import MMCIFParser, PDBIO


parser = MMCIFParser()
io = PDBIO()


# Reading binder sequences from a txt file
def read_binder_sequences(fn):
    
    with open(fn, 'r') as f:
        lines = f.readlines()
    return [line.strip() for line in lines]


def extract_sequence(content):

    lines = content.splitlines()

    sequence = None
    header_count = 0
    for line in lines:
        line = line.strip()
        if line.startswith('>'):
            header_count += 1
            continue
        if header_count == 2:
            sequence = line
            break

    if sequence:
        return sequence
    else:
        raise ValueError("Second sequence not found.")


def read_target_sequence(target):

    fa_path = f"resources/targets/{target}_sequence.txt"
    for line in open(fa_path, 'r'):
        return line.strip()


# Running Chai-1 inference for a single binder sequence
def run(target_sequence: str, binder_sequence: str, output_dir: str):

    # Creating input fasta file
    fasta_file = "chai1_input.fasta"
    with open(fasta_file, 'w') as f:
        f.write('>protein|name=myprotein\n')
        f.write(f'{target_sequence}\n')
        f.write('>protein|name=mypeptide\n')
        f.write(f'{binder_sequence}\n')
    print(f"🧬 Created input fasta file")
    
    print(f"🧬 running Chai inference on {fasta_file}")
    fasta_content = Path(fasta_file).read_text()
    inference_config_file = "workflow/scripts/chai1_default_inference.json"
    print(f"🧬 loading Chai inference config from {inference_config_file}")
    inference_config = json.loads(Path(inference_config_file).read_text())
    run_id = hashlib.sha256(uuid4().bytes).hexdigest()[:8]  # short id
    print(f"🧬 running inference with {run_id=}")

    # Running Chai inference
    f_chai1 = modal.Function.from_name("chai1_app", "chai1_inference")
    results = f_chai1.remote(fasta_content, inference_config, run_id)

    # Saving results
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    print(f"🧬 saving results to disk locally in {output_dir}")
    for ii, (scores, cif) in enumerate(results):
        (Path(output_dir) / f"{run_id}-scores.model_idx_{ii}.npz").write_bytes(scores)
        (Path(output_dir) / f"{run_id}-preds.model_idx_{ii}.cif").write_text(cif)
        
        file = Path(output_dir) / f"{run_id}-preds.model_idx_{ii}.cif"
        structure = parser.get_structure("structure", file)
        io.set_structure(structure)
        io.save(str(file.with_suffix(".pdb")))

    # # Converting cif files to pdb files
    # print(f"🧬 Converting cif files to pdb files:")
    # for file in output_dir.glob("*.cif"):
    #     print(f"🧬 Converting {file} to pdb")
    #     structure = parser.get_structure("structure", file)
    #     io.set_structure(structure)
    #     io.save(str(file.with_suffix(".pdb")))


# Running Chai-1 inference for a batch of binder sequences
def run_batch(index: int, bindersequences_fn: str, target_sequence: str, results_dir: str):

    binder_sequences = read_binder_sequences(bindersequences_fn)

    for binder_sequence in binder_sequences:
        run(
            target_sequence=target_sequence, 
            binder_sequence=binder_sequence,
            output_dir=f"{results_dir}/{target}/chai1_output/{index}"
        )
        

if __name__ == "__main__":

    # Snakemake input, output and params
    input_files = snakemake.input
    output_files = snakemake.output
    params = snakemake.params

    # Output dir
    results_dir = params.results_dir

    # Extracting target name
    input_file_path = input_files[0]
    target = input_file_path.split("/")[-2]

    # Reading target sequence from file
    target_sequence = read_target_sequence(target)

    outdir = f" {results_dir}/{target}/chai1_output"
    inputdir = f"{results_dir}/{target}/proteinmpnn_output"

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
                target_sequence=target_sequence,
                results_dir=results_dir
            )

    # Write current date and time to file
    with open(f"{results_dir}/{target}/chai1_completed.txt", 'w') as f:
        f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
