import pandas as pd
import os
from datetime import datetime, timezone


# Parsing a csv file
def parse_csv(csv_fn):

    df = pd.read_csv(csv_fn, delimiter=",", header=None)
    df.columns = ['Metric', 'Value']
    return df.set_index('Metric')['Value'].to_dict()


# Creating the dataframe
def create_table(candidates):

    df = pd.DataFrame()
    for csv_fn in candidates:
        key = csv_fn.split("/")[-1].split('_metrics.')[0]

        rfdiffusion_id, protein_mpnn_id, chai1_id = key.split("_")

        complex_comparison_metrics = parse_csv(csv_fn)
        other_metrics = read_other_metrics(rfdiffusion_id, protein_mpnn_id, chai1_id)

        all_metrics = complex_comparison_metrics | other_metrics

        row = pd.Series(all_metrics, name=key)
        row['rfdiffusion_id'] = rfdiffusion_id
        row['protein_mpnn_id'] = protein_mpnn_id
        row['chai1_id'] = chai1_id
        df = pd.concat([df, row.rename(lambda x: x.lower().replace(" ", "_")).to_frame().T], ignore_index=False)

    df.columns = [col.split('_(')[0].replace("_/_", "/") for col in df.columns.to_list()]
    column_order = ['rfdiffusion_id', 'protein_mpnn_id', 'chai1_id'] + [col for col in df.columns if col not in ['rfdiffusion_id', 'protein_mpnn_id', 'chai1_id']]
    df = df[column_order]

    df = df.sort_values(by=['rfdiffusion_id', 'protein_mpnn_id', 'chai1_id'])

    return df


# Filtering the dataframe
def perform_filtering(df, params):

    return df[df.apply(lambda x: accept(x, params), axis=1)]
    

# Accept function used for filtering the dataframe
def accept(x, params):

    return True


def read_other_metrics(rfdiffusion_id, protein_mpnn_id, chai1_id):

    return {}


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

    # Dirs
    comparecomplexes_dir = f"{results_dir}/{target}/comparecomplexes_output"
    outdir = f"{results_dir}/{target}/filter_output"

    # Creating output directory if it doesn't exist
    if not os.path.exists(outdir):
        os.makedirs(outdir)  
    
    candidates = []
    for file_name in os.listdir(comparecomplexes_dir):
        if file_name.endswith(".csv"):
            fn = f"{comparecomplexes_dir}/{file_name}"
            candidates.append(fn)
            
    # Creating the metrics table file        
    df = create_table(candidates)
    df.to_csv(f"{outdir}/full_table.csv", index=False)

    # Performing filtering
    filtered_df = perform_filtering(df, params)
    filtered_df.to_csv(f"{outdir}/filtered_table.csv", index=False)
    
    # Write current date and time to file
    with open(f"{results_dir}/{target}/filtering_completed.txt", 'w') as f:
        f.write(datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
