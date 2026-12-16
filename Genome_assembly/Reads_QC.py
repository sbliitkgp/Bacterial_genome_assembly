#!/usr/bin/env python3

import numpy as np
import bionumpy as bnp
import re
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import tempfile
import argparse
import matplotlib.patches as mpatches
from Bio import SeqIO
import gzip
import os
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.stats import gaussian_kde
from concurrent.futures import ThreadPoolExecutor
import kaleido

parser = argparse.ArgumentParser(description='Quality check of Illumina and Nanopore reads')
parser.add_argument('--out', required=True, help='Path in which output files will be stored')
parser.add_argument('--ont', required=True, help='Path containing the Nanopore reads')
parser.add_argument('--ifor', required=True, help='Path containing the Illumina forward reads')
parser.add_argument('--irev', required=True, help='Path containing the Illumina reverse reads')
parser.add_argument('--mod', required=True, help='Are these raw reads or modified reads?')
parser.add_argument('--cores', required=True, help='Number of CPU cores')
args = parser.parse_args()

path = args.out
ont_path = args.ont
illu_for_path = args.ifor
illu_rev_path = args.irev
mod_status = args.mod
cores = int(args.cores)

## Nanopore reads--------------------------------------------------------------------------------------------------------

with bnp.open(ont_path) as f:
    lengths_list = []
    qualities_list = []

    for chunk in f:
        lengths_list.append(chunk.sequence.lengths)
        mean_qs = np.mean(chunk.quality, axis=-1)
        qualities_list.append(mean_qs)

all_lengths = np.concatenate(lengths_list)
all_qualities = np.concatenate(qualities_list)
del lengths_list, qualities_list

# Read length distribution

plt.figure(figsize=(10, 6))
sns.histplot(all_lengths, bins=100, color="seagreen", log_scale=True, kde=True)
plt.xlabel("Read Length (bp)", fontsize=14)
plt.ylabel("Number of Reads", fontsize=14)
plt.gca().xaxis.set_major_formatter(plt.matplotlib.ticker.ScalarFormatter())

if mod_status == "raw":
    plt.savefig(f'{path}/Nanopore_raw_LengthDist.pdf')
elif mod_status == "modified":
    plt.savefig(f'{path}/Nanopore_corrected_LengthDist.pdf')

# Read length N50

sns.set_theme(style="whitegrid")
sorted_lengths = np.sort(all_lengths)

cumulative_yield = np.cumsum(sorted_lengths)
cumulative_yield_kb = cumulative_yield / 1e3 
total_yield_kb = cumulative_yield_kb[-1]
half_yield_kb = total_yield_kb / 2.0
n50_index = np.searchsorted(cumulative_yield_kb, half_yield_kb)
n50_length = sorted_lengths[n50_index]

plt.figure(figsize=(10, 6))
plt.plot(sorted_lengths, cumulative_yield_kb, color="seagreen", linewidth=2)

plt.plot([0, n50_length], [half_yield_kb, half_yield_kb], color="red", linestyle="--", linewidth=1.5)
plt.plot([n50_length, n50_length], [0, half_yield_kb], color="red", linestyle="--", linewidth=1.5)

plt.text(n50_length * 1.05, (half_yield_kb-2), f"N50: {n50_length:,.0f} bp", 
         color="red", fontsize=12, fontweight='bold')

x_max = np.percentile(sorted_lengths, 99.5)
plt.xlim(0, x_max)
plt.ylim(0, total_yield_kb)

plt.xlabel("Read Length (bp)", fontsize=14)
plt.ylabel("Cumulative Yield (kbp)", fontsize=14)

plt.gca().xaxis.set_major_formatter(plt.matplotlib.ticker.StrMethodFormatter('{x:,.0f}'))

if mod_status == "raw":
    plt.savefig(f'{path}/Nanopore_raw_N50.pdf')
elif mod_status == "modified":
    plt.savefig(f'{path}/Nanopore_corrected_N50.pdf')

# Read length v.s. quality bivariate plot

log_lengths = np.log10(all_lengths)
grid = 200

x_min, x_max = log_lengths.min(), np.ceil(log_lengths.max())
y_min, y_max = 0, 50

xi = np.linspace(x_min, x_max, grid)
yi = np.linspace(y_min, y_max, grid)
Xi, Yi = np.meshgrid(xi, yi)
grid_pts = np.vstack([Xi.ravel(), Yi.ravel()])

kde = gaussian_kde(
    np.vstack([log_lengths, all_qualities]),
    bw_method='scott'
)

chunks = np.array_split(grid_pts, cores, axis=1)

with ThreadPoolExecutor(max_workers=cores) as pool:
    results = list(pool.map(kde, chunks))

Z = np.concatenate(results).reshape(grid, grid)

kde_x = gaussian_kde(log_lengths, bw_method='scott')
kde_y = gaussian_kde(all_qualities, bw_method='scott')
marg_x = kde_x(xi)
marg_y = kde_y(yi)

fig = make_subplots(
    rows=2, cols=2,
    column_widths=[0.8, 0.2],
    row_heights=[0.2, 0.8],
    shared_xaxes=True,
    shared_yaxes=True,
)

fig.add_trace(
    go.Scatter(x=xi, y=marg_x, fill='tozeroy', line=dict(color='seagreen'),
               fillcolor='rgba(46,139,87,0.3)', name='Length dist'),
    row=1, col=1
)

fig.add_trace(
    go.Contour(
        x=xi, y=yi, z=Z,
        colorscale='Greens',
        ncontours=15,
        contours=dict(coloring='fill', showlines=True),
        line=dict(width=0.5),
        showscale=False,
        name='Density',
    ),
    row=2, col=1
)

fig.add_trace(
    go.Scatter(x=marg_y, y=yi, fill='tozerox', line=dict(color='seagreen'),
               fillcolor='rgba(46,139,87,0.3)', name='Quality dist'),
    row=2, col=2
)

tick_vals  = np.arange(np.floor(x_min), x_max + 1)
tick_texts = [f"10<sup>{int(v)}</sup>" for v in tick_vals]

fig.update_layout(
    height=700, width=700,
    showlegend=False,
    plot_bgcolor='white',
    paper_bgcolor='white',
)

fig.update_xaxes(tickfont=dict(size=14))
fig.update_yaxes(tickfont=dict(size=14))

fig.update_xaxes(
    tickmode='array', tickvals=tick_vals, ticktext=tick_texts,
    title_text='Read Length (bp)',
    title_font=dict(size=18),
    row=2, col=1
)
fig.update_yaxes(
    title_text='Average Quality Score',
    range=[y_min, y_max],
    title_font=dict(size=18),
    row=2, col=1
)

if mod_status == "raw":
    fig.write_image(f'{path}/Nanopore_raw_avgQuality.pdf')
    fig.write_html(f'{path}/Nanopore_raw_avgQuality.html', include_plotlyjs=True)
elif mod_status == "modified":
    fig.write_image(f'{path}/Nanopore_corrected_avgQuality.pdf')
    fig.write_html(f'{path}/Nanopore_corrected_avgQuality.html', include_plotlyjs=True)

## Illumina reads---------------------------------------------------------------------------------------------------------------------------------------------

def get_average_qualities(filepath):

    total_sum = np.array([], dtype=np.float64)
    total_count = np.array([], dtype=np.float64)
    gc_list = []
    
    for chunk in bnp.open(filepath).read_chunks():
    
        chunk_sum = np.sum(chunk.quality, axis=0)
        chunk_count = np.sum(chunk.quality >= 0, axis=0)
        max_len = max(len(total_sum), len(chunk_sum))
        
        if len(total_sum) < max_len:
            total_sum = np.pad(total_sum, (0, max_len - len(total_sum)))
            total_count = np.pad(total_count, (0, max_len - len(total_count)))
            
        if len(chunk_sum) < max_len:
            chunk_sum = np.pad(chunk_sum, (0, max_len - len(chunk_sum)))
            chunk_count = np.pad(chunk_count, (0, max_len - len(chunk_count)))
            
        total_sum += chunk_sum
        total_count += chunk_count

        is_gc = (chunk.sequence == 'G') | (chunk.sequence == 'C')
        gc_perc = np.mean(is_gc, axis=-1) * 100
        gc_list.append(gc_perc)
        
    with np.errstate(invalid='ignore'):
        avg_qualities = total_sum / total_count

    all_gc = np.concatenate(gc_list)
    del total_sum, total_count, gc_list
        
    return avg_qualities, all_gc

scores_for, gc_for = get_average_qualities(illu_for_path)
scores_rev, gc_rev = get_average_qualities(illu_rev_path)

# Read position v.s. quality

plt.figure(figsize=(10, 6))
sns.lineplot(x=np.arange(1, len(scores_for) + 1), y=scores_for, label='Forward Reads', color='blue')
sns.lineplot(x=np.arange(1, len(scores_rev) + 1), y=scores_rev, label='Reverse Reads', color='purple')

plt.xlabel('Read Position', fontsize=18)
plt.ylabel('Average Quality Score', fontsize=18)
plt.xticks(fontsize=14)
plt.yticks(fontsize=14)
plt.ylim(20, 40) 
plt.legend(fontsize=14)
plt.tight_layout()

if mod_status == "raw":
    plt.savefig(f'{path}/Illumina_raw_qualScore.pdf')
elif mod_status == "modified":
    plt.savefig(f'{path}/Illumina_filtered_qualScore.pdf')

# GC-content histogram

mean_gc_for = np.mean(gc_for)
mean_gc_rev = np.mean(gc_rev)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 12), sharex=True)
fig.subplots_adjust(hspace=0)

sns.histplot(gc_for, bins=100, kde=True, color='blue', ax=ax1, alpha=0.4)
ax1.set_ylabel('Frequency', fontsize=14)
ax1.axvline(mean_gc_for, color='darkblue', linestyle='--', linewidth=2)
y_max1 = ax1.get_ylim()[1]
ax1.text(mean_gc_for - 10, y_max1 * 0.9, f'Mean: {mean_gc_for:.2f}%', 
         color='darkblue', fontweight='bold', ha='center', 
         bbox=dict(facecolor='white', alpha=0.7, edgecolor='none'))

sns.histplot(gc_rev, bins=100, kde=True, color='purple', ax=ax2, alpha=0.4)
ax2.set_ylabel('Frequency', fontsize=14)
ax2.set_xlabel('GC content of a read (%)', fontsize=14)
ax2.axvline(mean_gc_rev, color='indigo', linestyle='--', linewidth=2)
y_max2 = ax2.get_ylim()[1]
ax2.text(mean_gc_rev - 10, y_max2 * 0.9, f'Mean: {mean_gc_rev:.2f}%', 
         color='indigo', fontweight='bold', ha='center',
         bbox=dict(facecolor='white', alpha=0.7, edgecolor='none'))

plt.xlim(0, 100)

blue_patch = mpatches.Patch(color='blue', label='Forward reads')
purple_patch = mpatches.Patch(color='purple', label='Reverse reads')
ax1.legend(handles=[blue_patch, purple_patch], loc='upper right', fontsize=12)

if mod_status == "raw":
    plt.savefig(f'{path}/Illumina_raw_GCcontent.pdf')
elif mod_status == "modified":
    plt.savefig(f'{path}/Illumina_filtered_GCcontent.pdf')