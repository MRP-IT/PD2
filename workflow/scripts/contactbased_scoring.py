# Standard library imports
import glob, json, sys
import argparse
import csv

# Scientific computing imports
import numpy as np
from Bio.PDB import PDBParser  # For parsing PDB structure files

def parse_hotspots(hotspot_str):
    """Parse comma-separated hotspot IDs like 'B35,B38,B41' into list of tuples.
    
    Args:
        hotspot_str (str): Comma-separated hotspot IDs (e.g., 'B35,B38,B41')
        
    Returns:
        list: List of tuples in format [(chain_id, residue_number), ...]
    """
    hotspots = []
    for h in hotspot_str.split(','):
        chain = h[0]        # First character is chain ID (e.g., 'B')
        residue = int(h[1:]) # Remaining characters are residue number (e.g., 35)
        hotspots.append((chain, residue))
    return hotspots 

def calculate_euclidean_distance(coord1, coord2):
    """Calculate Euclidean distance between two 3D coordinates.
    
    Args:
        coord1 (numpy.ndarray): First 3D coordinate
        coord2 (numpy.ndarray): Second 3D coordinate
        
    Returns:
        float: Euclidean distance between the coordinates
    """
    return np.sqrt(np.sum((coord1 - coord2)**2))

def main():
    """Main function to filter RFdiffusion results based on hotspot contacts."""
    
    # Set up command-line argument parsing
    parser = argparse.ArgumentParser(description='Filter RFdiffusion results based on hotspot contacts')
    parser.add_argument('pdb_glob', help='Glob pattern for PDB files (e.g., "*.pdb")')
    parser.add_argument('--hotspots', default=None, help='Comma-separated list of hotspot IDs (e.g., A35,A38,A41)')
    parser.add_argument('--n-required', type=int, default=3, help='Minimum number of peptide residues that must be contacted')
    parser.add_argument('--cutoff', type=float, default=5.0, help='Distance cutoff in Angstroms for contact detection')
    parser.add_argument('--output', default='passing_backbones.csv', help='Output CSV file containing results')
    
    # Parse command-line arguments
    args = parser.parse_args()

    # Convert string inputs to appropriate data structures
    if args.hotspots:
        hotspot_ids = parse_hotspots(args.hotspots)  # Convert to list of (chain, residue) tuples
    else:
        hotspot_ids = []
    
    # Initialize PDB parser and results storage
    pdb_parser = PDBParser(QUIET=True)  # Suppress warnings for cleaner output
    results = []  # Will store dictionaries with pdb path, touched residue count, and keep status
    passing_count = 0  # Track how many structures pass the filter

    # Process each PDB file matching the glob pattern
    for pdb in glob.glob(args.pdb_glob):
        try:
            # Load the PDB structure (take first model if multiple models exist)
            s = pdb_parser.get_structure("model", pdb)[0]
            
            # Verify required chains exist
            if 'A' not in s or 'B' not in s:
                print(f"Warning: Required chains A and B not found in {pdb}. Skipping.")
                continue

            # Get CA atoms from hotspots or all residues if hotspots is empty
            target_hotspot_ca_atoms = []
            for res in s['B']:
                # If hotspots is empty or residue is in hotspots list
                if not args.hotspots or res.id[1] in [ri for ci, ri in hotspot_ids]:
                    if 'CA' not in res:
                        print(f"Warning: CA atom missing in residue {res.id[1]} in chain B of {pdb}")
                        continue
                    target_hotspot_ca_atoms.append(res['CA'])
                    
            if not target_hotspot_ca_atoms:
                print(f"Warning: No valid hotspot CA atoms found in {pdb}. Skipping.")
                continue

            # Track which peptide residues are within cutoff of any hotspot
            contacted_peptide_residues = set()

            # Check binder chain for contacts with hotspots
            for res in s['A']:  # Iterate through all residues in this chain
                if 'CA' not in res:   # Skip gaps or incomplete residues
                    continue
                ca = res['CA']  # Get CA atom coordinates

                # Calculate Euclidean distances from this CA to all hotspot CAs
                d = np.fromiter(
                    (calculate_euclidean_distance(ca.get_coord(), h.get_coord()) 
                     for h in target_hotspot_ca_atoms),
                    float
                )
                
                # If this peptide residue is within cutoff of any hotspot, add it to the set
                if np.any(d < args.cutoff):
                    contacted_peptide_residues.add(res.id[1])

        except Exception as e:
            print(f"Error processing {pdb}: {str(e)}")
            continue
        
        # Count how many peptide residues were within cutoff distance
        n_contacted = len(contacted_peptide_residues)
        
        # Determine if structure passes the filter
        keep = n_contacted >= args.n_required
        if keep:
            passing_count += 1
        
        # Add all structures to results (not just passing ones)
        results.append({
            'pdb': pdb.split('/')[-1],
            'contacted_peptide_residues': n_contacted,
            'keep': keep
        })

    # Print summary of filtering results
    total_structures = len(results)
    print(f"Kept {passing_count}/{total_structures} peptide backbones.")
    
    # Write results to CSV file with structure paths, contact counts, and keep status
    with open(args.output, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['pdb', 'contacted_peptide_residues', 'keep'])
        writer.writeheader()  # Write column headers
        writer.writerows(results)  # Write data rows
    
    print(f"Results written to {args.output}")

# Entry point: run main function when script is executed directly
if __name__ == '__main__':
    main()
