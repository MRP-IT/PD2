from pathlib import Path
import os
import modal
import zipfile


MINUTES = 60  # seconds

# Modal app initialization
app = modal.App(name="proteinmpnn_app")

# Image
image_proteinmpnn = modal.Image.from_dockerfile("docker/Dockerfile_proteinmpnn")


# Modal function for running ProteinMPNN
@app.function(
    image=image_proteinmpnn,
    timeout=600 * MINUTES,
    gpu="A100",
)
def run_proteinmpnn(sampling_temperature, num_seq_per_struct, input_pdb_content):
    
    print('Running ProteinMPNN')

    import subprocess

    model = 'All Atom, Insoluble'

    if model == 'All Atom, Insoluble':
        soluble = False
        ca_only = False
    elif model == 'All Atom, Soluble':
        soluble = True
        ca_only = False
    else:
        soluble = False
        ca_only = True

    with open('/app/input.pdb', 'w') as f:
        f.write(input_pdb_content)

    # Build ProteinMPNN command
    cmd = f'python /app/ProteinMPNN/protein_mpnn_run.py --pdb_path /app/input.pdb --sampling_temp {sampling_temperature} --seed 42 --num_seq_per_target {num_seq_per_struct} --out_folder /app/proteinmpnn_output '
    if ca_only:
        cmd += '--ca_only '
    if soluble:
        cmd += '--use_soluble_model'

    # Run ProteinMPNN
    result = subprocess.run(cmd.split(), capture_output=True, text=True)

    print('ProteinMPNN standard output:')
    print(result.stdout)
    print('ProteinMPNN standard error:')
    print(result.stderr)
    
    # zip_folder('/app/proteinmpnn_output', '/app/proteinmpnn_output.zip')
    # return read_zip_binary('/app/proteinmpnn_output.zip')

    return get_output_files('/app/proteinmpnn_output/seqs')


# Helper functions

def get_output_files(output_dir):

    output_files = {}
    
    # Get the absolute path of the output directory to compute relative paths
    output_dir_abs = os.path.abspath(output_dir)
    
    # Walk through the output directory and read all PDB and FASTA files
    for root, _, files in os.walk(output_dir):
        for filename in files:
            print(filename)
            # Skip files that don't have allowed extensions
            if not filename.lower().endswith('.fa'):
                continue
            
            # Get the absolute path of the current file
            file_path = os.path.join(root, filename)
            
            # Compute the relative path from output_dir to the current file
            rel_path = os.path.relpath(file_path, output_dir_abs)
            
            try:
                with open(file_path, 'r', encoding='utf-8') as f:
                    output_files[rel_path] = f.read()
            except Exception as e:
                print(f"Error reading file {rel_path}: {str(e)}")

    return output_files



def zip_folder(folder_path, output_zip=None):
    """
    Creates a zip file containing all files and subdirectories from the given folder.
    
    Args:
        folder_path (str): Path to the folder to zip
        output_zip (str, optional): Path for the output zip file. If not provided,
                                   will use folder_path + '.zip'
    
    Returns:
        str: Path to the created zip file
    """
    # If no output path specified, use folder_path + '.zip'
    if output_zip is None:
        output_zip = folder_path.rstrip('/') + '.zip'
    
    # Convert to absolute paths
    folder_path = os.path.abspath(folder_path)
    output_zip = os.path.abspath(output_zip)
    
    # Create zip file
    with zipfile.ZipFile(output_zip, 'w', zipfile.ZIP_DEFLATED) as zipf:
        # Walk through all files and subdirectories
        for root, _, files in os.walk(folder_path):
            for file in files:
                # Get the full path of the file
                file_path = os.path.join(root, file)
                # Calculate path relative to the folder being zipped
                arcname = os.path.relpath(file_path, folder_path)
                # Add file to zip
                zipf.write(file_path, arcname)
    
    return output_zip


def read_zip_binary(zip_path):
    """
    Reads a zip file and returns its binary content.
    
    Args:
        zip_path (str): Path to the zip file
        
    Returns:
        bytes: Binary content of the zip file
    """
    with open(zip_path, 'rb') as f:
        return f.read()