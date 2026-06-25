#!/usr/bin/env python
"""
Preprocessing of 10x single cell dataset. 
Performs doublet removal, QC and cell cycle regression.
Usage: python preprocessing.py -i {metadata.csv} -o {output_location}
"""
import argparse
import scanpy as sc
import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.pyplot import rc_context
import scrublet as scr
from scipy.sparse import csr_matrix
import seaborn as sns
import mygene
import random

random.seed(42)
sc.set_figure_params(dpi=100)
sc.settings.verbosity = 3             # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.logging.print_header()
sc.settings.set_figure_params(dpi=80, facecolor='white')


def arg_parse():
    parser = argparse.ArgumentParser(
        prog="Preprocessing",
        description="""Preprocesses 10x Single Cell samples.""",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--input_h5ad",
        "-i",
        help="""Input metadata.""",
        type=str,
        required=True
    )
    parser.add_argument(
        "--output_folder",
        "-o",
        help="""Output folder for QC images and pre-processed h5ad.""",
        type=str,
        required=True
    )
    parser.add_argument(
        "--sample_name",
        "-s",
        help="""Specific sample name, if none provided will use filename of h5ad.""",
        type=str,
        required=False,
        default=None
    )
    
    return parser.parse_args()



def run_scrublet_new(adata_in, plot_loc, expected_rate=0.08):
    # Extract the expression matrix
    counts_matrix = adata_in.X.toarray()
    num_cells = len(adata_in.obs)
    print("num cells = ", num_cells)
    print("expected rate = ", expected_rate)                               
    scrub = scr.Scrublet(counts_matrix, expected_doublet_rate=expected_rate, random_state=0)
    doublet_scores, predicted_doublets = scrub.scrub_doublets()
    scrub.plot_histogram()
    plt.savefig(f"{plot_loc}/scrublet_histogram.png")
    plt.close()
                                                           
    adata_in.obs['scrublet_score'] = doublet_scores
    adata_in.obs['scrublet_pred'] = predicted_doublets
    
    

    print('Running UMAP...')
    scrub.set_embedding('UMAP', scr.get_umap(scrub.manifold_obs_, 10, min_dist=0.3))
    scrub.plot_embedding('UMAP', order_points=True)
    plt.savefig(f"{plot_loc}/scrublet_umap.png")
    plt.close()

    return adata_in


def run_scrublet(adata_in, plot_loc):
    # Extract the expression matrix
    counts_matrix = adata_in.X.toarray()

    scrub = scr.Scrublet(counts_matrix, expected_doublet_rate=0.08, random_state=0)

    doublet_scores, predicted_doublets = scrub.scrub_doublets(min_counts=2, 
                                                              min_cells=25, 
                                                              min_gene_variability_pctl=85, 
                                                              n_prin_comps=30,
                                                             )
                                                              
    predicted_doublets  = scrub.call_doublets(threshold=0.28)

    print(type(doublet_scores))
    print(len(doublet_scores))
    
    
    # Add the Scrublet scores to the AnnData object
    adata_in.obs['scrublet_score'] = doublet_scores
    
    # Add the predicted doublets to the AnnData object
    adata_in.obs['scrublet_pred'] = predicted_doublets
    
    #Visualize Scrublet results (optional)
    scrub.plot_histogram()
    plt.savefig(f"{plot_loc}/scrublet_histogram_old.png")
    plt.close()
    print('Running UMAP...')
    scrub.set_embedding('UMAP', scr.get_umap(scrub.manifold_obs_, 10, min_dist=0.3))
    scrub.plot_embedding('UMAP', order_points=True)
    plt.savefig(f"{plot_loc}/scrublet_umap_old.png")
    plt.close()

    return adata_in


def regress_cell_cycle(adata_in):
    cell_cycle_genes = pd.read_csv("https://raw.githubusercontent.com/hbc/tinyatlas/master/cell_cycle/Homo_sapiens.csv")
    mg = mygene.MyGeneInfo()
    results = mg.querymany(cell_cycle_genes["geneID"].tolist(),
                           scopes="ensembl.gene", fields="symbol", species="human")
    id_to_symbol = {r["query"]: r.get("symbol") for r in results}
    cell_cycle_genes["Symbol"] = cell_cycle_genes["geneID"].map(id_to_symbol)
    cell_cycle_genes_g2m = list(cell_cycle_genes[cell_cycle_genes.phase == "G2/M"].Symbol)
    cell_cycle_genes_s = list(cell_cycle_genes[cell_cycle_genes.phase == "S"].Symbol)
    
    sc.tl.score_genes_cell_cycle(adata_in, s_genes=cell_cycle_genes_s, g2m_genes=cell_cycle_genes_g2m, copy=False)
    adata_in.obs["cell_cycle_diff"] = adata_in.obs["S_score"] - adata_in.obs["G2M_score"]
    
    adata_out = sc.pp.regress_out(adata_in, ['S_score', 'G2M_score', "total_counts"], copy=True)

    return adata_out


def plot_qc_markers(adata_in, qc_folder, mt_high, quant_high, quant_low):
    sns.displot(adata_in.obs["total_counts"], bins=100, kde=False)
    plt.savefig(qc_folder / "total_counts.png", bbox_inches="tight")
    plt.close()
    sns.displot(adata_in.obs["total_counts"], bins=100, kde=False, binrange=[0, 20000])
    plt.savefig(qc_folder / "total_counts_zoomin.png", bbox_inches="tight")
    plt.close()

    sc.pl.violin(adata_in, "pct_counts_mt", show=False)
    plt.axhline(y=mt_high) 
    plt.savefig(qc_folder / "pct_counts_mt.png", bbox_inches="tight")
    plt.close()
    p3 = sc.pl.scatter(adata_in, "total_counts", "n_genes_by_counts", color="pct_counts_mt", show=False)


    p3.axhline(y=quant_low)
    p3.axhline(y=quant_high)
    p3.axvline(x=2500)
    plt.savefig(qc_folder /"total_counts_vs_ngenes_v_counts.png", bbox_inches="tight")
    plt.close()
    
    return


def pp(path, qc_loc, sample):

    if path.endswith("h5ad"):
        adata = sc.read_h5ad(path)
    elif path.endswith(".h5"):
        adata = sc.read_10x_h5(path)
    else:
        adata = sc.read_10x_mtx(path, var_names="gene_symbols", cache=True)

    adata.obs["sample"] = sample
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    axs = sc.pl.highest_expr_genes(adata, n_top=20, show=False)
    axs.set_title(sample)
    plt.savefig(f"{qc_loc}/raw_highly_exp_genes.png", bbox_inches="tight")
    plt.close()
    # matches
    sc.pp.filter_cells(adata, min_genes=250)
    sc.pp.filter_genes(adata, min_cells=3)

    adata = run_scrublet_new(adata, qc_loc)
    #matches
    num_doublets = len(adata[adata.obs["scrublet_pred"]])
    num_cells = len(adata.obs)
    percent_doublets = np.round((num_doublets / num_cells) * 100, 1)
    print("Removing ", num_doublets, " doublets...(", percent_doublets, "%) of cells")
    adata = adata[~adata.obs['scrublet_pred']]

    adata.var['mt'] = adata.var_names.str.startswith('MT-')  # annotate the group of mitochondrial genes as 'mt'
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL")) #annotate ribosomal genes as ribo
    adata.var["hb"] = adata.var_names.str.contains(("^HB[^(P)]")) # annotate haemoglobin genes as hb
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=[20], log1p=True)


    mt_percent = 4
    upper_lim = np.quantile(adata.obs.n_genes_by_counts.values, .98)
    lower_lim = np.quantile(adata.obs.n_genes_by_counts.values, .02)

    plot_qc_markers(adata, qc_loc, mt_percent, upper_lim, lower_lim)

    adata = adata[adata.obs.n_genes_by_counts < upper_lim]
    adata = adata[adata.obs.n_genes_by_counts > lower_lim]
    adata = adata[adata.obs.pct_counts_mt < mt_percent]
    adata = adata[adata.obs.total_counts > 2500]
    
    sc.pp.normalize_total(adata, inplace=True)
    sc.pp.log1p(adata)


    sc.pp.highly_variable_genes(adata, flavor="seurat")
    sc.pl.highly_variable_genes(adata, show=False, log=False)
    plt.savefig(qc_loc / "highly_variable_post_regression.png", bbox_inches="tight")
    adata.raw = adata # Save raw slot before filtering for highly variable genes

    adata = adata[:, adata.var.highly_variable] 


    adata = regress_cell_cycle(adata)

    sc.pp.scale(adata)
    sc.tl.pca(adata)

    adata.X = csr_matrix(adata.X)

    sc.pp.neighbors(adata, n_neighbors=15)
    sc.tl.leiden(adata, resolution=1, flavor="igraph" , n_iterations=2)
    sc.tl.umap(adata)
    
    with rc_context({'figure.figsize': (8, 8)}):
        sc.pl.umap(adata, color = ["DKCC", "total_counts", "leiden", "pct_counts_mt", "phase"], s = 20, show=False, ncols=5)
    plt.savefig(qc_loc / "umap.png", bbox_inches="tight")

    return adata
    

def main():
    args = arg_parse()
    results_loc = Path(args.output_folder)
    results_loc.mkdir(exist_ok=True)

    qc_folder = results_loc / "qc_plots"
    qc_folder.mkdir(exist_ok=True)

    if args.sample_name is not None:
        sample_name = args.sample_name
    else:
        sample_name = Path(args.input_h5ad).stem
   
    save_name = results_loc / f"{sample_name}.h5ad"
    if save_name.exists():
        print(f"WARNING: {save_name} EXISTS. OVERWRITING.")
    adata_out = pp(args.input_h5ad, qc_folder, sample_name)
        
    adata_out.write_h5ad(filename=save_name, compression="gzip")


if __name__ == "__main__":
    main()
    
