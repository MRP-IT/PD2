import os
from datetime import datetime, timezone
import subprocess


def compare(pdb_path, ref_pdb_path, out_prefix):
    
    path = os.path.dirname(os.path.abspath(__file__))

    # Running compare_complexes.py
    cmd = f'python {path}/compare_complexes.py --use_ca --out_prefix {out_prefix} --ref_protein_chain B --ref_peptide_chain A {ref_pdb_path} {pdb_path}'
    result = subprocess.run(cmd.split(), capture_output=True, text=True)

    # print('Standard output:')
    # print(result.stdout)
    # print('Standard error:')
    # print(result.stderr)


if __name__ == "__main__":

    # Snakemake input, output and params
    input_files = snakemake.input
    output_files = snakemake.output
    params = snakemake.params

    # Extracting target name
    input_file_path = input_files[0]
    target = input_file_path.split("/")[-2]

    # Output dir
    results_dir = params.results_dir
    outdir = f"{results_dir}/{target}/comparecomplexes_output"

    # Other parameters
    num_of_rfdiffusion_designs = params.num_of_rfdiffusion_designs

    # Creating output directory if it doesn't exist
    if not os.path.exists(outdir):
        os.makedirs(outdir)  

    # Iterating over rfdiffusion designs
    for rfdiffusion_id in range(1, num_of_rfdiffusion_designs+1):
        chai1_path = f"{results_dir}/{target}/chai1_output/{rfdiffusion_id}/"
                
        # Iterating over chai1 designs
        for fn in os.listdir(chai1_path):
            if not fn.endswith('.pdb'):
                continue
            protein_mpnn_id = fn.split(".")[0].split("-")[0]
            chai1_id = fn.split(".")[-2].split("_")[-1]
            
            # PDB path (Chai-1 output)
            pdb_path = f"{chai1_path}{fn}"

            # Reference pdb path (RFdiffusion output)
            ref_pdb_path = f"{results_dir}/{target}/rfdiffusion_output/output_{rfdiffusion_id}.pdb"

            # Out prefix
            out_prefix = f"{outdir}/{rfdiffusion_id}_{protein_mpnn_id}_{chai1_id}"

            # Comparing complexes
            compare(pdb_path, ref_pdb_path, out_prefix)

    # Write current date and time to file
    with open(f"{results_dir}/{target}/comparecomplexes_completed.txt", 'w') as f:
        f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
