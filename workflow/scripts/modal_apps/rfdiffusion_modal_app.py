from pathlib import Path
import os
import modal
import zipfile

MINUTES = 60  # seconds

# Modal app initialization
app = modal.App(name="rfdiffusion_app")

# Images
image_download_rfdiffusion = modal.Image.from_dockerfile("docker/Dockerfile_download_rfdiffusion")
image_rfdiffusion = modal.Image.from_dockerfile("docker/Dockerfile_rfdiffusion")

# Volume for storing RFdiffusion model
rfdiffusion_data_volume = modal.Volume.from_name(
    "rfdiffusion_data_volume", create_if_missing=True
)
rfdiffusion_data_dir = Path("/rfdiffusion_data_dir")


# Modal function for running RFdiffusion
@app.function(
    image=image_rfdiffusion,
    timeout=12*60*MINUTES,
    volumes={rfdiffusion_data_dir: rfdiffusion_data_volume},
    gpu="A100",
)
def run_rfdiffusion(contigs, hotspot_residues, num_designs, input_pdb_content, noise_scale_ca, noise_scale_frame):
    
    import subprocess

    print('Running RFdiffusion')

    # Write the PDB content to file, ensuring proper line endings
    with open('/app/input.pdb', 'w') as f:
        f.write(input_pdb_content)

    # Build RFdiffusion command with multiple parameters
    cmd = [
        '/app/RFdiffusion/scripts/run_inference.py',
        'inference.input_pdb=/app/input.pdb',
        'inference.model_directory_path=/rfdiffusion_data_dir'
    ]
    if contigs != "":
        cmd.append(f'contigmap.contigs={contigs}')
    if hotspot_residues != "[]":
        cmd.append(f'ppi.hotspot_res={hotspot_residues}')
    cmd.append(f'inference.num_designs={num_designs}')
    cmd.append(f'denoiser.noise_scale_ca={noise_scale_ca}')
    cmd.append(f'denoiser.noise_scale_frame={noise_scale_frame}')
    cmd.append('inference.output_prefix=/app/rfdiffusion_output/output')

    print(cmd)

    # Run RFdiffusion
    result = subprocess.run(cmd, capture_output=True, text=True)

    print('RFdiffusion standard output:')
    print(result.stdout)
    print('RFdiffusion standard error:')
    print(result.stderr)

    # zip_folder('/app/rfdiffusion_output', '/app/rfdiffusion_output.zip')
    # return read_zip_binary('/app/rfdiffusion_output.zip')
    
    return get_output_files('/app/rfdiffusion_output')


# Modal function for downloading RFdiffusion data
@app.function(
    image=image_download_rfdiffusion,
    volumes={rfdiffusion_data_dir: rfdiffusion_data_volume},
    timeout=1440 * MINUTES
)
def download_rfdiffusion_data():
    
    import subprocess

    print('Downloading RFdiffusion data')

    # Run RFdiffusion download command
    cmd = 'bash /app/RFdiffusion/scripts/download_models.sh /rfdiffusion_data_dir'
    result = subprocess.run(cmd.split(), capture_output=True, text=True)

    print('RFdiffusion standard output:')
    print(result.stdout)
    print('RFdiffusion standard error:')
    print(result.stderr)
    
    print('Done downloading RFdiffusion data')


# Helper function

def get_output_files(output_dir):

    output_files = {}
    
    # Get the absolute path of the output directory to compute relative paths
    output_dir_abs = os.path.abspath(output_dir)
    
    # Walk through the output directory and read all PDB and FASTA files
    for root, _, files in os.walk(output_dir):
        for filename in files:
            print(filename)
            # Skip files that don't have allowed extensions
            if not filename.lower().endswith('.pdb'):
                continue

            if filename.lower().endswith('traj.pdb'):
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