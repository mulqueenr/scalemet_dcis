#run in ipython
import glob
import sys
import argparse
from pathlib import Path

import anndata as ad
import cospar as cs
import IPython
import numpy as np
import pandas as pd
from ete3 import Tree
from matplotlib import pyplot as plt

from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score

def parse_args():
    parser = argparse.ArgumentParser(description="Run MethylTree lineage analysis.")
    
    # Path arguments
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path("/sbio_data/rmulqueen/projects/scalebio_dcis/data/250815_milestone_v1/05_methyltree/05_methyltree/BCMDCIS41T"),
        help="Base sample directory containing raw_data/"
    )
    parser.add_argument(
        "--methyltree-path",
        type=str,
        default="/MethylTree",
        help="Path to the MethylTree repository"
    )

    parser.add_argument(
        "--cnv-excluded",
        action="store_true",
        default=False,
        help="Use <sample>.cnv_excluded.data.tsv.gz instead of <sample>.data.tsv.gz (default: False)"
    )
    
    # Metadata & naming arguments
    parser.add_argument("--save-des", type=str, default="methyltree", help="Prefix for saved outputs")
    parser.add_argument("--clone-key", type=str, default="Clone_key", help="Column name for CNV clone annotations")
    parser.add_argument("--celltype-key", type=str, default="Celltype_key", help="Column name for cell type annotations")
    
    # Algorithm parameters
    parser.add_argument("--similarity-method", type=str, default="correlation", help="Similarity metric (e.g., correlation)")
    parser.add_argument("--tree-method", type=str, default="UPGMA", help="Hierarchical clustering method (e.g., UPGMA)")
    parser.add_argument("--initial-weight-threshold", type=float, default=0.345, help="Initial clone inference threshold")
    parser.add_argument("--cores", type=int, default=100, help="Number of CPU cores for bootstrapping")

    return parser.parse_args()

args = parse_args()
sys.path.append(args.methyltree_path)
import methyltree


# Map parsed args to your existing variable names
DATA_DIR = args.data_dir
RAW_DIR = DATA_DIR / "raw_data"
OUT_DIR = DATA_DIR / "methyltree_data"
FIG_DIR = DATA_DIR / "methyltree_figure"

OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

DATA_DES = DATA_DIR.name
CLONE_KEY = args.clone_key
CELLTYPE_KEY = args.celltype_key
SIMILARITY_METHOD = args.similarity_method
TREE_METHOD = args.tree_method
INITIAL_WEIGHT_THRESHOLD = args.initial_weight_threshold
CORES = args.cores

CNV_EXCLUDED = args.cnv_excluded

if CNV_EXCLUDED:
    input_file = RAW_DIR / f"{DATA_DES}.cnv_excluded.data.tsv.gz"
    SAVE_DES = f"{args.save_des}_cnv_excluded"
else:
    input_file = RAW_DIR / f"{DATA_DES}.data.tsv.gz"
    SAVE_DES = args.save_des

#load data
print(f"Loading methylation matrix from: {input_file}")
data_df = pd.read_csv(input_file, sep="\t")
sample_info = pd.read_csv(RAW_DIR / "sample_sheet.tsv.gz", sep="\t")

# Filter to high-quality (HQ) cells
sample_info["HQ"] = sample_info["HQ"].astype(bool)
sample_info = sample_info[sample_info["HQ"]].set_index("sample")

# Pivot long-format methylation table into a cell x genomic_region matrix
# Unobserved regions remain NaN (MethylTree uses pairwise shared sites without imputation)
mat_df = data_df.pivot(index="cell_id", columns="genomic_region_id", values="value")
shared_cells = mat_df.index.intersection(sample_info.index)
mat_df = mat_df.loc[shared_cells]
sample_info = sample_info.loc[shared_cells]
adata = ad.AnnData(X=mat_df.to_numpy(dtype=np.float32), obs=sample_info)
adata.var_names = mat_df.columns.astype(str)

#run similarity matrix
raw_sim_key = f"X_similarity_{SIMILARITY_METHOD}_raw"
X_sim, shared_sites = methyltree.similarity.compute_similarity_matrix(adata.X, method=SIMILARITY_METHOD)

adata.obsm[raw_sim_key] = X_sim
adata.obsm["X_shared_sites"] = shared_sites
adata.obsm["X_similarity"] = X_sim.copy()

#run methyltree wrapper function
adata_final, stat_out = methyltree.analysis.comprehensive_lineage_analysis(
                                    str(OUT_DIR),
                                    str(RAW_DIR),
                                    SAVE_DES,
                                    CLONE_KEY,
                                    adata_orig=adata,
                                    clone_color_dict=None,
                                    heatmap_additional_key_list=[CELLTYPE_KEY, CLONE_KEY],
                                    compute_similarity=False,
                                    update_sample_info=False,
                                    similarity_correction=True,
                                    remove_celltype_signal=True,
                                    cell_type_key=CELLTYPE_KEY,
                                    optimize_tree=False,
                                    optimize_background_cutoff=0.2,
                                    heatmap_vmax_percentile=99,
                                    heatmap_vmin_percentile=70,
                                    heatmap_figsize=(10, 9.5),
                                    heatmap_show_label=True,
                                    heatmap_show_legend=True,
                                    heatmap_fontsize=2,
                                    fig_dir=str(FIG_DIR),
                                    data_des=DATA_DES,
                                    perform_clone_inference=True,
                                    clone_inference_threshold=INITIAL_WEIGHT_THRESHOLD,
                                    clone_inference_print=True,
                                    perform_memory_analysis=True,
                                    save_adata=True,
                                    perform_depth_analysis=True)

#Compute support value of the tree
methyltree.lineage.bootstrap_lineage_tree(
    adata_final,
    str(OUT_DIR),
    SAVE_DES,
    clone_key=CLONE_KEY,
    num_iterations=20,
    sample_fraction=0.8,
    similarity_correction=True,
    remove_celltype_signal=True,
    cell_type_key=CELLTYPE_KEY,
    heatmap_ordering_method=TREE_METHOD,
    recompute=False,
    cores=CORES,)

cs.settings.set_figure_params(fontsize=13)
tree_path = OUT_DIR / f"lineage_tree_{CLONE_KEY}_{SAVE_DES}_{TREE_METHOD}_support.txt"

methyltree.plotting.plot_tree_with_support(
    str(tree_path), leaf_name_map=None, figsize=(10, 30)
)


# ==========================================
# automated threshold sweep & clone merging
# ==========================================
tree_files = glob.glob(str(OUT_DIR / f"lineage_tree_{CLONE_KEY}_{SAVE_DES}_*_support.txt"))
my_tree = Tree(tree_files[0], format=1)

# Strip "-celltype-clone" suffix so leaf names match integer cell indices
rename_leaf_map = {leaf.name.split("-")[0]: leaf.name for leaf in my_tree}
for leaf in my_tree:
    leaf.name = leaf.name.split("-")[0]

X_sim_final = adata_final.obsm["X_similarity"]

# 1. Determine target clone count from CNV annotations
target_n_clones = adata_final.obs[CLONE_KEY].dropna().nunique()
print(f"Target CNV clone count ({CLONE_KEY}): {target_n_clones}")

X_sim_final = adata_final.obsm["X_similarity"]
dist_mat = np.clip(1.0 - np.nan_to_num(X_sim_final, nan=0.0), 0.0, None)
np.fill_diagonal(dist_mat, 0.0)

Z = linkage(squareform(dist_mat, checks=False), method="average")
true_labels = adata_final.obs[CLONE_KEY].astype(str)

sweep_rows = []
for k in range(2, 21):
    clusters = fcluster(Z, t=k, criterion="maxclust").astype(str); sweep_rows.append({
        "k": k,
        "ARI": adjusted_rand_score(true_labels, clusters),
        "NMI": normalized_mutual_info_score(true_labels, clusters) })

sweep_df = pd.DataFrame(sweep_rows).sort_values("ARI", ascending=False)
print("\nTree Cut Concordance Sweep (Sorted by ARI):")
print(sweep_df.to_string(index=False))

best_k = int(sweep_df.iloc[0]["k"])
adata_final.obs["epiclone"] = fcluster(Z, t=best_k, criterion="maxclust").astype(str)

print(f"\nOptimal Cut (k={best_k}) CNV vs. epiclone Methylation Clones:")
print(pd.crosstab(true_labels, adata_final.obs["epiclone"]))

# --- 1. Merge small outlier groups (< 20 cells) into nearest large clone ---
MIN_CLONE_SIZE = 20
s = adata_final.obs["epiclone"].copy()
vc = s.value_counts()
big_clones = vc[vc >= MIN_CLONE_SIZE].index

for sm in vc[vc < MIN_CLONE_SIZE].index:
    idx = np.where(s == sm)[0]
    best_big = big_clones[
        np.argmax([np.nanmean(X_sim_final[np.ix_(idx, np.where(s == b)[0])]) for b in big_clones])
    ]
    s.iloc[idx] = best_big

adata_final.obs["epiclone"] = s
print(pd.crosstab(adata_final.obs[CLONE_KEY], adata_final.obs["epiclone"]))

from scipy.cluster.hierarchy import leaves_list, to_tree

# Helper to convert SciPy linkage Z (509 cells) to Newick string with real barcodes
def linkage_to_newick(Z, labels):
    tree_node, _ = to_tree(Z, rd=True)
    def build_newick(node, parent_dist):
        if node.is_leaf():
            return f"{labels[node.id]}:{parent_dist - node.dist:.6f}"
        left = build_newick(node.left, node.dist)
        right = build_newick(node.right, node.dist)
        return f"({left},{right}):{parent_dist - node.dist:.6f}"
    return build_newick(tree_node, tree_node.dist) + ";"

# 1. Get exact leaf order for ALL 509 cells from your linkage matrix Z
full_leaf_indices = leaves_list(Z)
ordered_cells_509 = adata_final.obs_names[full_leaf_indices]

# 2. Save full 509-tip Newick tree with real cell barcodes
tree_ordered_out = OUT_DIR / f"{DATA_DES}_{SAVE_DES}_ordered_tree.nwk"
with open(tree_ordered_out, "w") as f:
    f.write(linkage_to_newick(Z, adata_final.obs_names.tolist()) + "\n")

# 3. Slice BOTH rows and columns of X_sim_final to 509 x 509 in leaf order
X_sim_509 = X_sim_final[np.ix_(full_leaf_indices, full_leaf_indices)]

sim_df = pd.DataFrame(X_sim_509, index=ordered_cells_509, columns=ordered_cells_509)
meta_df = adata_final.obs.loc[ordered_cells_509, [CLONE_KEY, "epiclone", CELLTYPE_KEY]]

# 4. Save all 509 cells cleanly
sim_out  = OUT_DIR / f"{DATA_DES}_{SAVE_DES}_similarity_matrix.tsv.gz"
meta_out = OUT_DIR / f"{DATA_DES}_{SAVE_DES}_annotations.tsv"
h5ad_out = DATA_DIR / f"{DATA_DES}_{SAVE_DES}.h5ad"

sim_df.to_csv(sim_out, sep="\t", compression="gzip")
meta_df.to_csv(meta_out, sep="\t")

adata_ordered = adata_final[ordered_cells_509].copy()
adata_ordered.obsm["X_similarity"] = X_sim_509
adata_ordered.write(h5ad_out)
