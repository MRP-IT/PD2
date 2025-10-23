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

def main():
    """Main function to filter RFdiffusion results based on hotspot contacts."""
    
    # Set up command-line argument parsing
    parser = argparse.ArgumentParser(description='Filter RFdiffusion results based on hotspot contacts')
    parser.add_argument('pdb_glob', help='Glob pattern for PDB files (e.g., "*.pdb")')
    parser.add_argument('--hotspots', default='B35,B38,B41', 
                      help='Comma-separated list of hotspot IDs (e.g., B35,B38,B41)')
    parser.add_argument('--n-required', type=int, default=3,
                      help='Minimum number of hotspots that must be contacted')
    parser.add_argument('--cutoff', type=float, default=10.0,
                      help='Distance cutoff in Angstroms for contact detection')
    parser.add_argument('--output', default='passing_backbones.csv',
                      help='Output CSV file containing results')
    
    # Parse command-line arguments
    args = parser.parse_args()

    
    # Convert string inputs to appropriate data structures
    hotspot_ids = parse_hotspots(args.hotspots)  # Convert to list of (chain, residue) tuples
    
    # Initialize PDB parser and results storage
    pdb_parser = PDBParser(QUIET=True)  # Suppress warnings for cleaner output
    results = []  # Will store dictionaries with pdb path, touched residue count, and keep status
    passing_count = 0  # Track how many structures pass the filter


    # Process each PDB file matching the glob pattern
    for pdb in glob.glob(args.pdb_glob):
        # Load the PDB structure (take first model if multiple models exist)
        s = pdb_parser.get_structure("model", pdb)[0]

        hotspots = [ri for ci, ri in hotspot_ids] 
        target_hotspot_ca_atoms = [res['CA'] for res in s['B'] if res.id[1] in hotspots]

        # Track which hotspots are contacted (within cutoff distance)
        touched = set()

        # Check binder chain for contacts with hotspots
        for res in s['A']:  # Iterate through all residues in this chain
            if 'CA' not in res:   # Skip gaps or incomplete residues
                continue
            ca = res['CA']  # Get CA atom coordinates

            # Calculate distances from this CA to all hotspot CAs
            d = np.fromiter((ca - h for h in target_hotspot_ca_atoms), float)
                
            # Find hotspots within cutoff distance and add their indices to touched set
            touched.update(np.where(d < args.cutoff)[0])
        
        # Count how many unique hotspots were contacted
        n_touched = len(touched)
        
        # Determine if structure passes the filter
        keep = n_touched >= args.n_required
        if keep:
            passing_count += 1
        
        # Add all structures to results (not just passing ones)
        results.append({
            'pdb': pdb.split('/')[-1],
            'touched_hotspot_residues': n_touched,
            'keep': keep
        })

    # Print summary of filtering results
    total_structures = len(results)
    print(f"Kept {passing_count}/{total_structures} backbones.")
    
    # Write results to CSV file with structure paths, contact counts, and keep status
    with open(args.output, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['pdb', 'touched_hotspot_residues', 'keep'])
        writer.writeheader()  # Write column headers
        writer.writerows(results)  # Write data rows
    
    print(f"Results written to {args.output}")

# Entry point: run main function when script is executed directly
if __name__ == '__main__':
    main()
