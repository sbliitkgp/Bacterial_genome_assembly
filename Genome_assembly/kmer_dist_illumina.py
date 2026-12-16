#!/usr/bin/env python3

import bionumpy as bnp
import numpy as np
import argparse
import os
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd

parser = argparse.ArgumentParser(description='Plot k-mer frequency distribution')
parser.add_argument('--kmer', required=True, help='Input file (k-mer frequency table)')
parser.add_argument('--out', required=True, help='Output path')
parser.add_argument('--ifor', required=True, help='Forward Illumina reads (trimmed and filtered)')
parser.add_argument('--irev', required=True, help='Reverse Illumina reads (trimmed and filtered)')
parser.add_argument('--iunp', required=True, help='Unpaired Illumina reads (trimmed and filtered)')
parser.add_argument('--ont', required=True, help='Nanopore reads (corrected and trimmed)')
parser.add_argument('--stats', required=True, help='Path to log file')
args = parser.parse_args()

freq_table = args.kmer
output_path = args.out
stats_file = args.stats
for_fastq = args.ifor
rev_fastq = args.irev
unp_fastq = args.iunp
nano_fastq = args.ont

data = pd.read_csv(freq_table, sep=' ', header=None, names=['depth', 'count'])

# Estimating genome size

min_depth_for_peak = 10
filtered_data = data[data['depth'] >= min_depth_for_peak]

peak_idx = filtered_data['count'].idxmax()
kmer_depth = data.loc[peak_idx, 'depth']
total_kmers = (data['depth'] * data['count']).sum()

estimated_genome_size = total_kmers / kmer_depth

data['freq_percent'] = (data['count'] / data['count'].sum()) * 100

plt.figure(figsize=(10, 6))
plt.plot(data['depth'], data['freq_percent'], color='blueviolet', linewidth=2)
plt.axvline(x=kmer_depth, color='firebrick', linestyle='--', label=f'Peak Depth: {kmer_depth}x')
plt.xlim(0, kmer_depth * 3)
plt.ylim(0, data.loc[peak_idx:, 'freq_percent'].max() * 1.2)
plt.xlabel('K-mer Depth (Coverage)')
plt.ylabel('K-mer Frequency (%)')
plt.legend()
plt.grid(alpha=0.3)
plt.savefig(f'{output_path}/k-mer_distribution_Illumina_reads.pdf')

# Estimating read coverage

def count_total_bases(file_path):
    total_bases = 0
    with bnp.open(file_path) as f:
        for chunk in f:
            total_bases += chunk.sequence.size
    return total_bases

illumina_bases = count_total_bases(for_fastq) + count_total_bases(rev_fastq) + count_total_bases(unp_fastq)
illumina_coverage = illumina_bases / estimated_genome_size

nanopore_bases = count_total_bases(nano_fastq)
nanopore_coverage = nanopore_bases / estimated_genome_size

with open(stats_file, 'a') as fp:
    fp.write('Estimations from k-mer frequency analysis of Illumina reads:\n')
    fp.write(f'Estimated genome size = {estimated_genome_size / 1e6:.2f} Mbp\n')
    fp.write(f'Illumina reads coverage = {illumina_coverage:.2f}X\n')
    fp.write(f'Nanopore reads coverage = {nanopore_coverage:.2f}X\n')
    fp.write('\n')