#!/usr/bin/env python3

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap, BoundaryNorm
import scipy.cluster.hierarchy as sch
import argparse
import os
import numpy as np
from upsetplot import UpSet
import warnings
import sys
import upsetplot.plotting as _upset_plotting
import types as _types

parser = argparse.ArgumentParser(description="Generate gene presence/absence plots.")
parser.add_argument("-i", "--input", required=True, help="Path to matrix.csv (Gene presence/absence matrix)")
parser.add_argument("-o", "--output_path", default=".", help="Output path to store figures")
parser.add_argument("-g", "--query_genome", required=True, help="Name of query genome")
args = parser.parse_args()

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['axes.unicode_minus'] = False

input_matrix = args.input
path = args.output_path
target_genome = args.query_genome

sys.setrecursionlimit(10000)
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=pd.errors.ChainedAssignmentError)

df_raw = pd.read_csv(input_matrix, low_memory=False)
genome_matrix_raw = df_raw.iloc[:, 14:].copy()
genome_matrix_raw.columns = [col.replace('_', ' ') for col in genome_matrix_raw.columns]
genome_cols = list(genome_matrix_raw.columns)

def get_copy_number(val):
    val = str(val).strip()
    if not val or val == "" or val == "0" or val == "nan":
        return 0
    if " " in val:
        return 2
    return 1

numeric_df = genome_matrix_raw.applymap(get_copy_number)
keep_rows = numeric_df.sum(axis=1) > 0
numeric_df = numeric_df[keep_rows]
df_filtered = df_raw[keep_rows].copy()

partitions = df_filtered["Non-unique Gene name"].astype(str).str.strip().str.lower()

# Heatmap

partition_palette = {
    "persistent": "#0a7a11",
    "shell": "#f28005",
    "cloud": "#e9f507"
}

default_color = "#cccccc"
mapped_colors = partitions.map(partition_palette).fillna(default_color)

row_linkage = sch.linkage(numeric_df, method="average", metric="euclidean")
row_order = sch.leaves_list(row_linkage)
R_row = sch.dendrogram(row_linkage, no_plot=True)

col_linkage = sch.linkage(numeric_df.T, method="average", metric="euclidean")
col_order = sch.leaves_list(col_linkage)
R_col = sch.dendrogram(col_linkage, no_plot=True)

ordered_df = numeric_df.iloc[row_order, col_order]
ordered_colors = mapped_colors.iloc[row_order].tolist()

M = ordered_df.shape[1]
N = ordered_df.shape[0]

fig, ax = plt.subplots(figsize=(24, 24), subplot_kw={'projection': 'polar'})

colors = ["#FFE4C4", "#836FFF", "#CD0000"]
my_cmap = ListedColormap(colors)
bounds = [-0.5, 0.5, 1.5, 2.5]
norm = BoundaryNorm(bounds, my_cmap.N)

theta = np.linspace(np.pi / 2, 2 * np.pi, N + 1)
theta_width = (1.5 * np.pi) / N
theta_centers = theta[:-1] + theta_width / 2

inner_r = max(25, M * 0.6)
ring_width = 2.0
r = np.linspace(inner_r, inner_r + M * ring_width, M + 1)
R_out = inner_r + M * ring_width

Theta, R = np.meshgrid(theta, r)
Z = ordered_df.T.values

ax.set_rasterization_zorder(0)
ax.grid(False)

c = ax.pcolormesh(
    Theta, R, Z, 
    cmap=my_cmap, norm=norm, 
    edgecolors='none', 
    zorder=-2
)

for r_val in r:
    ax.plot(theta, np.full_like(theta, r_val), color='black', lw=0.5, zorder=1)

ax.plot([theta[0], theta[0]], [inner_r, R_out], color='black', lw=0.5, zorder=1)
ax.plot([theta[-1], theta[-1]], [inner_r, R_out], color='black', lw=0.5, zorder=1)

partition_bar_width = ring_width * 1.0
dendro_outer_r = inner_r - partition_bar_width

ax.bar(
    x=theta_centers, height=partition_bar_width, bottom=dendro_outer_r, 
    width=theta_width, color=ordered_colors, edgecolor='none', 
    zorder=-1
)

ax.plot(theta, np.full_like(theta, dendro_outer_r), color='black', lw=0.5, zorder=1)

max_y_gene = max([max(y) for y in R_row['dcoord']]) if R_row['dcoord'] else 1
lw_gene = max(0.1, min(0.5, 2000 / N))

for x_arr, y_arr in zip(R_row['icoord'], R_row['dcoord']):
    idx = (np.array(x_arr) - 5) / 10
    angles = np.pi / 2 + (idx + 0.5) * theta_width
    radii = dendro_outer_r - (np.array(y_arr) / max_y_gene) * (dendro_outer_r * 0.9)
    ax.plot([angles[0], angles[1]], [radii[0], radii[1]], color='black', lw=lw_gene, zorder=-1)
    ax.plot([angles[2], angles[3]], [radii[2], radii[3]], color='black', lw=lw_gene, zorder=-1)
    arc_th = np.linspace(angles[1], angles[2], 50)
    arc_r = np.full_like(arc_th, radii[1])
    ax.plot(arc_th, arc_r, color='black', lw=lw_gene, zorder=-1)

max_y_col = max([max(y) for y in R_col['dcoord']]) if R_col['dcoord'] else 1
lw_col = max(0.2, min(1.0, 50 / M))
x_offset = R_out * 0.8
tree_width = R_out * 0.7

def plot_cart_line(ax, x1, y1, x2, y2, color, lw, zorder):
    xs = np.linspace(x1, x2, 20)
    ys = np.linspace(y1, y2, 20)
    rads = np.sqrt(xs**2 + ys**2)
    angles = np.arctan2(ys, xs)
    ax.plot(angles, rads, color=color, lw=lw, zorder=zorder)

for x_arr, y_arr in zip(R_col['icoord'], R_col['dcoord']):
    idx = (np.array(x_arr) - 5) / 10
    
    Y = inner_r + idx * ring_width + ring_width / 2
    X = x_offset + (np.array(y_arr) / max_y_col) * tree_width
    
    plot_cart_line(ax, X[0], Y[0], X[1], Y[1], color='black', lw=lw_col, zorder=1)
    plot_cart_line(ax, X[1], Y[1], X[2], Y[2], color='black', lw=lw_col, zorder=1)
    plot_cart_line(ax, X[2], Y[2], X[3], Y[3], color='black', lw=lw_col, zorder=1)

ax.set_frame_on(False)
ax.set_xticks([])
ax.set_yticks([])

max_radius_needed = np.sqrt((x_offset + tree_width)**2 + R_out**2)
ax.set_ylim(0, max_radius_needed * 1.05)

font_size = max(4, min(12, 600 / M))

for i, genome_name in enumerate(ordered_df.columns):
    radius = inner_r + i * ring_width + (ring_width / 2)
    weight = 'bold' if genome_name == target_genome.replace('_', ' ') else 'normal'
    
    ax.text(np.pi / 2, radius, f"   {genome_name}", ha='left', va='center', 
            fontsize=font_size, rotation=0, weight=weight)

partition_radius = dendro_outer_r + (partition_bar_width / 2)
ax.text(np.pi / 2, partition_radius, "   Partition", ha='left', va='center', 
        fontsize=font_size, rotation=0, weight='bold')

legend_labels = {
    "Absent": colors[0],
    "Single copy": colors[1],
    "Multiple copies": colors[2]
}
patches_pa = [mpatches.Patch(color=color, label=label) for label, color in legend_labels.items()]

leg_pa = ax.legend(
    handles=patches_pa, 
    title="Copy Number",
    title_fontsize=18,
    bbox_to_anchor=(1.05, 0.9), 
    loc='upper left', 
    borderaxespad=0., 
    fontsize=16,
    frameon=False
)
ax.add_artist(leg_pa)

present_partitions = partitions.unique()
partition_labels = {
    str(p).capitalize(): partition_palette.get(str(p).lower(), default_color) 
    for p in present_partitions if str(p).lower() in partition_palette
}

patches_part = [mpatches.Patch(color=color, label=label) for label, color in partition_labels.items()]

ax.legend(
    handles=patches_part, 
    title="Gene family partition",
    title_fontsize=18,
    bbox_to_anchor=(1.05, 0.82),
    loc='upper left', 
    borderaxespad=0., 
    fontsize=16,
    frameon=False
)

output_file = os.path.join(path, "Gene_presence_absence_heatmap.pdf")
plt.savefig(output_file, bbox_inches='tight', dpi=300, transparent=True)
plt.close(fig)

# UpSet plot

total_bars_limit = 30
bar_color = "dodgerblue" 
matrix_color = "black"

binary_df = ((genome_matrix_raw.notna()) & (genome_matrix_raw != "") & (genome_matrix_raw != "0")).astype(bool)
counts = binary_df.groupby(genome_cols).size()
counts = counts[counts.index.to_frame(index=False).any(axis=1).values]
index_df = counts.index.to_frame(index=False)
degree = index_df.sum(axis=1).values

target_clean = target_genome.replace('_', ' ')
if target_clean not in genome_cols:
    print(f"Error: Target '{target_clean}' not found in genome columns.")
    print(f"Available genomes: {genome_cols}")
    sys.exit(1)

singleton_idx = counts[degree == 1].index

is_target_present =[tuple_item[genome_cols.index(target_clean)] for tuple_item in counts.index.to_list()]
target_mask = pd.Series(is_target_present, index=counts.index)

target_shared_idx = counts[(degree > 1) & target_mask].sort_values(ascending=False).head(
    max(0, total_bars_limit - len(genome_cols))
).index

selected_indices = singleton_idx.union(target_shared_idx)
plot_data_raw = counts.loc[selected_indices].sort_values(ascending=False)

pure_tuples = list(plot_data_raw.index.values)
safe_index = pd.MultiIndex.from_tuples(
    pure_tuples,
    names=genome_cols
).map(lambda x: tuple(bool(i) for i in x)) 

safe_index.names = genome_cols

plot_data = pd.Series(plot_data_raw.values, index=safe_index)

upset = UpSet(
    plot_data,
    sort_by='cardinality',
    facecolor=matrix_color,
    shading_color="lightgray",
    with_lines=True,
    show_counts=True,
    element_size=None,
    totals_plot_elements=0
)

fig = plt.figure(figsize=(30, 20))

axes = upset.plot(fig)

for patch in axes['intersections'].patches:
    patch.set_facecolor(bar_color)
    patch.set_edgecolor(bar_color)

axes['matrix'].tick_params(axis='y', labelsize=25)
axes['intersections'].set_ylabel("Intersection Size", fontsize=25)
axes['intersections'].tick_params(axis='y', labelsize=18)

for text in axes['intersections'].texts:
    text.set_fontsize(18)
    text.set_fontweight('bold')

upset_out_filename = f'{path}/Gene_presence_absence_upset'
os.path.join(path, ".pdf")
plt.savefig(f'{upset_out_filename}.pdf', bbox_inches='tight', dpi=800, transparent=True)
plt.close('all')

# Unique and multi-copy genes

row_presence_sum = binary_df.sum(axis=1)

is_unique = (binary_df[target_clean]) & (row_presence_sum == 1)
unique_rows = df_filtered[is_unique]

is_multi = numeric_df[target_clean] > 1
multi_rows = df_filtered[is_multi]

unique_list = []
if not unique_rows.empty:
    for _, row in unique_rows.iterrows():
        ids = str(row[target_genome]).split()
        for gene_id in ids:
            unique_list.append({"Gene_ID": gene_id, "Annotation": row["Annotation"]})
    
    unique_df = pd.DataFrame(unique_list)
    unique_df.to_csv(os.path.join(path, f"{target_genome}_unique.tsv"), sep='\t', index=False)

multi_list = []
if not multi_rows.empty:
    for _, row in multi_rows.iterrows():
        ids = str(row[target_genome]).split()
        for gene_id in ids:
            multi_list.append({"Gene_ID": gene_id, "Annotation": row["Annotation"]})
            
    multi_df = pd.DataFrame(multi_list)
    multi_df.to_csv(os.path.join(path, f"{target_genome}_multicopy.tsv"), sep='\t', index=False)