# Imports
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
import scanorama
from scipy.sparse import csr_matrix
import argparse


def arg_parse():
    parser = argparse.ArgumentParser(
        prog="Integration",
        description="""Integrate h5ad single cell samples.""",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--input_h5ads",
        "-i",
        help="""Input h5ads to integrate. Input space-separated file paths.""",
        type=str,
        nargs="+"
    )
    

    parser.add_argument(
        "--output_h5ad",
        "-o",
        help="""Output h5ad of integrated samples.""",
        type=str,
    )
    parser.add_argument(
        "--qc_folder",
        "-q",
        help="""QC folder, if not specified, QC won't be run.""",
        type=str,
        required=False,
        default=None
    )
    parser.add_argument(
        "--timepoint",
        "-t",
        help="""Timepoint.""",
        type=str,
        required=False,
        default=None
    )
   
    
    return parser.parse_args()


def read_in_samples(sample_list):
    
    read_in_adata = []
    for sample_file in sample_list:
        read_in_adata.append(sc.read_h5ad(sample_file))
    
    return read_in_adata


    
def integrate(samples):
    for adata in samples:
        adata.X = csr_matrix(adata.X)

    scanorama.integrate_scanpy(samples)
    new_adata = sc.concat(samples, index_unique='_')
    # Get all the integrated matrices.
    scanorama_int = [ad.obsm['X_scanorama'] for ad in samples]

    # make into one matrix.
    new_adata.obsm["Scanorama"] = np.concatenate(scanorama_int)

    return new_adata


def post_process(int_sample, output_h5ad):
    sc.pp.neighbors(int_sample, use_rep='X_scanorama', n_neighbors=15)
    sc.tl.leiden(int_sample, resolution=1, flavor="igraph" , n_iterations=2)
    sc.tl.umap(int_sample)
    int_sample.obs["DKCC"] = int_sample.obs["DKCC"].replace("NPC-like", "unassigned") # Reclassify NPC-like as unassigned.
    int_sample.obs["LineageID"] = int_sample.obs["LineageID"].replace("NPC-like", "unassigned") # Reclassify NPC-like as unassigned.
    int_sample.write_h5ad(output_h5ad, compression="gzip")

    return int_sample


def integration_qc(int_sample, plot_loc):
    plot_loc = Path(plot_loc)
    plot_loc.mkdir(exist_ok=True)
    age = int_sample.obs["age"].unique()[0]
    sc.pl.umap(int_sample, color=['sample', 'leiden',  "phase", "DKCC"], show=False)
    plt.savefig(plot_loc / f"{age}_umap.png", dpi=300, bbox_inches="tight")

    
    
def main():
    args = arg_parse()
    samples_to_integrate = read_in_samples(args.input_h5ads)
    integrated_sample = integrate(samples_to_integrate)
    if args.timepoint:
        integrated_sample.obs["age"] = args.timepoint
    processed_sample = post_process(integrated_sample, args.output_h5ad)
    if args.qc_folder is not None:
        integration_qc(processed_sample, args.qc_folder)


if __name__ == "__main__": 
    main()
