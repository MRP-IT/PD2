import os
from datetime import datetime, timezone
import modal
import subprocess


def run(input_target_pdb_path, contigs, hotspot_residues, num_designs, noise_scale_ca, noise_scale_frame):

    # Reading input pdb file content
    with open(input_target_pdb_path, 'r') as f:
        target_pdb_content = f.read()

    # Retrieving RFdiffusion modal function
    f_rfdiffusion = modal.Function.from_name("rfdiffusion_app", "run_rfdiffusion")
    
    # Running RFdiffusion modal function remotely
    rfdiffusion_res = f_rfdiffusion.remote(
        contigs=contigs,
        hotspot_residues= '['+', '.join(hotspot_residues.split(','))+']',
        num_designs=num_designs,
        input_pdb_content=target_pdb_content,
        noise_scale_ca=noise_scale_ca,
        noise_scale_frame=noise_scale_frame,
    )

    return rfdiffusion_res


if __name__ == "__main__":
    # Snakemake input, output and params
    input_files = snakemake.input
    output_files = snakemake.output
    params = snakemake.params

    # Output dir
    results_dir = params.results_dir

    # Input target pdb file path, and extracting target name
    input_target_pdb_path = input_files[0]
    target = input_target_pdb_path.split("/")[-1].split(".")[0]

    # Running RFdiffusion
    rfdiffusion_res = run(
        input_target_pdb_path=input_target_pdb_path,
        contigs=params.contigs,
        hotspot_residues=params.hotspot_residues,
        num_designs=params.num_designs,
        noise_scale_ca=params.noise_scale_ca,
        noise_scale_frame=params.noise_scale_frame
    )

    # Creating output directory if it doesn't exist
    if not os.path.exists(f"{results_dir}/{target}/rfdiffusion_output"):
        os.makedirs(f"{results_dir}/{target}/rfdiffusion_output")

    # with open(f"{results_dir}/{target}/rfdiffusion_output/output.zip", 'wb') as f:
    #     f.write(rfdiffusion_res)

    # Writing output pdb files
    counter = 0
    for key in rfdiffusion_res.keys():
        if key.endswith('.pdb'):
            counter += 1
            output_pdb_content = rfdiffusion_res[key]
            with open(f"{results_dir}/{target}/rfdiffusion_output/output_{counter}.pdb", 'w') as f:
                f.write(output_pdb_content)

    # Running contactbased_scoring.py
    cmd = [
        "python3",
        "/home/ubuntu/peptide_design/workflow/scripts/contactbased_scoring.py",
        "--n-required", "3",
        "--cutoff", "5.0"
    ]
    if params.hotspot_residues != "":
        cmd.extend(["--hotspots", params.hotspot_residues])
    cmd.extend([
        "--output", f"{results_dir}/{target}/rfdiffusion_output/contact_based_scores.csv",
        f"{results_dir}/{target}/rfdiffusion_output/*.pdb"
    ])
    subprocess.run(
        cmd,
        check=True
    )

    # Write current date and time to file
    with open(f"{results_dir}/{target}/rfdiffusion_completed.txt", 'w') as f:
        f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
