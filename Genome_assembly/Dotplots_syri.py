#!/usr/bin/env python3

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import argparse

parser = argparse.ArgumentParser(description="Create dot plot of assembled genome and closely-related reference genome")
parser.add_argument("-i", "--input", required=True, help="Input .coords file")
parser.add_argument("-o", "--output", required=True, help="Path to output plots")
parser.add_argument("-s", "--strain", required=True, help="Name of reference strain (X-axis)")
parser.add_argument("-r", "--refstrain", required=True, help="Name of query strain/DMSS5 (Y-axis)")
args = parser.parse_args()

input_file = args.input
output_path = args.output
strain_name = args.strain
ref_strain = args.refstrain

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['axes.unicode_minus'] = False

cols = [
    "rstart", "rend", "qstart", "qend", "ralen", "qalen",
    "pident", "rstrand", "qstrand", "rtag", "qtag"
]

with open(input_file, 'r') as fp:
    first_line = fp.readline()

skip = 4 if first_line.startswith(('/', '[')) else 0
df = pd.read_csv(input_file, sep="\t", skiprows=skip, header=None, names=cols)

vmin = df["pident"].min()
vmax = df["pident"].max()
if vmin == vmax:
    vmin -= 0.1
    vmax += 0.1

norm = Normalize(vmin=vmin, vmax=vmax)
cmap = plt.cm.viridis_r

refseq_label = df["rtag"].iloc[0]
qryseq_label = df["qtag"].iloc[0]

fig, ax = plt.subplots(figsize=(12, 10))

for _, row in df.iterrows():
    ax.plot(
        [row["rstart"], row["rend"]], [row["qstart"], row["qend"]],
        color=cmap(norm(row["pident"])),
        linewidth=2,
        alpha=1
    )

sm = ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar = fig.colorbar(sm, ax=ax)
cbar.set_label("Percent Identity (%)", fontsize=18)
cbar.ax.tick_params(labelsize=12)

ax.set_xlim(left=0)
ax.set_ylim(bottom=0)

x_strain = strain_name.replace('_', ' ')
y_strain = ref_strain.replace('_', ' ')

ax.set_xlabel(f"Reference Genome: {x_strain} ({refseq_label})", fontsize=18)
ax.set_ylabel(f"Query Genome: {y_strain}", fontsize=18)

plot_title = x_strain.replace(' ', '_') + "_vs_" + y_strain.replace(' ', '_')

ax.tick_params(axis='both', which='major', labelsize=12)
ax.grid(True, linestyle="--", alpha=0.5)

plt.tight_layout()
plt.savefig(f'{output_path}/{plot_title}_dotplot.pdf', dpi=600, bbox_inches="tight")
plt.savefig(f'{output_path}/{plot_title}_dotplot.svg', dpi=600, bbox_inches="tight")
plt.close()