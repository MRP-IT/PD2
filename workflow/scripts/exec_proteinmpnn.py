import os
from datetime import datetime, timezone
import modal


def run(sampling_temperature, num_seq_per_struct, input_pdb_content):

    # Retrieving proteinmpnn modal function
    f_proteinmpnn = modal.Function.from_name("proteinmpnn_app", "run_proteinmpnn")
    
    # Running proteinmpnn modal function remotely
    proteinmpnn_res = f_proteinmpnn.remote(
        sampling_temperature=sampling_temperature,
        num_seq_per_struct=num_seq_per_struct,
        input_pdb_content=input_pdb_content
    )

    return proteinmpnn_res


if __name__ == "__main__":
    
    # Snakemake input, output and params
    input_files = snakemake.input
    output_files = snakemake.output
    params = snakemake.params

    # Output dir
    results_dir = params.results_dir

    # Extracting target name
    target = input_files[0].split("/")[-2]

    # Iterating over input pdb files
    input_pdb_files_path = f"{results_dir}/{target}/rfdiffusion_output"
    for fn in os.listdir(input_pdb_files_path):
        if fn.endswith(".pdb"):

            idx = fn.split(".")[0].split("_")[-1]

            # Reading input pdb file content
            with open(os.path.join(input_pdb_files_path, fn), 'r') as f:
                input_pdb_content = ''.join([line for line in f if line.startswith('ATOM') and line[21] == 'A'])

            # Running proteinmpnn
            proteinmpnn_res = run(sampling_temperature=params.sampling_temperature, num_seq_per_struct=params.num_seq_per_struct, input_pdb_content=input_pdb_content)

            # Creating output directory if it doesn't exist
            if not os.path.exists(f"{results_dir}/{target}/proteinmpnn_output/{idx}"):
                os.makedirs(f"{results_dir}/{target}/proteinmpnn_output/{idx}")
            
            # Writing output fa files
            for key in proteinmpnn_res.keys():
                if key.endswith('.fa'):
                    output_fa_content = proteinmpnn_res[key]
                    with open(f"{results_dir}/{target}/proteinmpnn_output/{idx}/output.fa", 'w') as f:
                        f.write(output_fa_content)

            # Extracting sequences from output.fa into a txt file
            first = True
            with open(f"{results_dir}/{target}/proteinmpnn_output/{idx}/output.fa", 'r') as f, \
                open(f"{results_dir}/{target}/proteinmpnn_output/{idx}/sequences.txt", 'w') as o:
                for line in f:
                    if line.startswith('>'):
                        continue
                    if not first:
                        o.write(line.strip() + '\n')
                    first = False
        

    # Write current date and time to file
    with open(f"{results_dir}/{target}/proteinmpnn_completed.txt", 'w') as f:
        f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
