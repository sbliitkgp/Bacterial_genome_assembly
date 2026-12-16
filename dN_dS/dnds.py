#!/opt/anaconda3/bin/python3 -w

## Calculation of dN and dS values of a pair of gene sequences using the Pamilo-Bianchi-Li algorithm (along with Kumar's modification)
# For details of the algorithm for calculation of dN/dS, refer to https://doi.org/10.1093/bioinformatics/17.12.1244 

import numpy as np
import math
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import scipy.stats as stats
from itertools import permutations
from Bio import AlignIO
import pandas as pd
import argparse
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
import subprocess
import tempfile
import shutil

parser = argparse.ArgumentParser(description="Calculate dN and dS of all coding sequences shared between strains.")
parser.add_argument("-i", "--input", required=True, help="Path to matrix.csv (Gene presence/absence matrix)")
parser.add_argument("-g", "--genes", required=True, help="Path to shared gene sequences FASTA file")
parser.add_argument("-o", "--output_path", default=".", help="Output path")
parser.add_argument("-qs", "--query_strain", required=True, help="Name of query strain, whose dN/dS values needs to be calculated")
parser.add_argument("-rs", "--ref_strain", required=True, help="Name of reference strain (if multiple, separate by ';')")
parser.add_argument("-c", "--cores", required=True, help="Number of CPU cores for parallel processing")
args = parser.parse_args()

input_matrix = args.input
input_fasta = args.genes
path = args.output_path
query_strain = args.query_strain
ref_strains = args.ref_strain
n_workers = int(args.cores)

def write_fasta(dna1, header1, strain1, dna2, header2, strain2, output_filename):

    record1 = SeqRecord(Seq(dna1), id=f'{header1}', description=f'{strain1}')
    record2 = SeqRecord(Seq(dna2), id=f'{header2}', description=f'{strain2}')

    records = [record1, record2]
    SeqIO.write(records, output_filename, "fasta")

def read_aligned_fasta(file):

    alignment = AlignIO.read(file, "fasta")

    aligned_record1 = alignment[0]
    aligned_record2 = alignment[1]

    if query_strain in aligned_record1.description:
        return str(aligned_record1.seq), str(aligned_record2.seq)
    elif query_strain in aligned_record2.description:
        return str(aligned_record2.seq), str(aligned_record1.seq)
    else:
        return str(aligned_record1.seq), str(aligned_record2.seq)

def pairwise_deletion(aligned_dna1, aligned_dna2):

    """
    If there is a set of gaps in either sequence, remove the corresponding codon(s) in the other sequence
    """

    filtered_dna1 =[]
    filtered_dna2 =[]
    
    for i in range(0, len(aligned_dna1), 3):
        codon1 = aligned_dna1[i:i+3]
        codon2 = aligned_dna2[i:i+3]
        
        if '-' not in codon1 and '-' not in codon2:
            filtered_dna1.append(codon1)
            filtered_dna2.append(codon2)
            
    return "".join(filtered_dna1), "".join(filtered_dna2)

def split_seq(sequence):

    """Split a sequence into its codons"""

    codons_list = [sequence[i:i+3] for i in range(0, len(sequence), 3)]

    return codons_list

def translate(codon):

    """Get the amino acid corresponding to a particular codon"""
    
    return Seq(codon).translate(table='Bacterial')

def substitution_type(base1, base2):

    """Check if a substitution from base1 to base2 is a transition or a transversion"""

    purines = {'A', 'G'}
    pyrimidines = {'C', 'T'}

    if (base1 in purines and base2 in purines) or (base1 in pyrimidines and base2 in pyrimidines):
        return 'transition'
    elif (base1 in purines and base2 in pyrimidines) or (base1 in pyrimidines and base2 in purines):
        return 'transversion'
    else:
        return None

def get_degeneracy(sequence):

    """Find degeneracy of a particular position of the sequence"""

    codons = split_seq(sequence)

    # A list to store the degeneracy of each position of the sequence
    pos_degen = []

    for codon in codons:
        for i in range(3):
            original_base = codon[i]
            original_aa = translate(codon)

            synonymous_count = 0
            transition = False

            # Change base at this position to other 3 bases
            # Check if changes are degenerate

            for base in 'ATGC':
                if base != original_base:
                    new_codon = codon[:i] + base + codon[i+1:]
                    new_aa = translate(new_codon)

                    if new_aa == original_aa:
                        synonymous_count += 1
                        if substitution_type(original_base, base) == 'transition':
                            transition = True

                else:
                    continue

            if synonymous_count == 0:    # 0-fold degenerate
                pos_degen.append('l0')
            elif synonymous_count == 1:  # 2-fold degenerate
                if transition:           
                    pos_degen.append('l2s')   # If transitional change is synonymous, then simple 2-fold degenerate
                else:            
                    pos_degen.append('l2c')    # Complex 2-fold degenerate
            elif synonymous_count == 3:    
                pos_degen.append('l4')   # 4-fold degenerate
            else:
                # 3rd position of Ile codons (ATT, ATC, ATA) are actually 3-fold degenerate
                # For simplicity, they are considered as 2-fold degenerate
                pos_degen.append('l2c')

    return pos_degen

def total_degen(degen_list):

    """Calculate the total number of 0-fold, simple 2-fold, complex 2-fold, and 4-fold degenerate sites in a sequence"""

    L0 = degen_list.count('l0')
    L2s = degen_list.count('l2s')
    L2c = degen_list.count('l2c')
    L4 = degen_list.count('l4')

    return L0, L2s, L2c, L4

def compare_sequences(seq1, seq2, pos_degen_seq1, pos_degen_seq2, L0, L2s, L2c, L4):

    """Compare sequence pair codon-by-codon to find substitutions
       Count the number of substitutions separately at 0-fold, 2-fold, and 4-fold degenerate sites"""

    s0, s2, s2s, s2n, s4 = 0, 0, 0, 0, 0
    v0, v2, v2s, v2n, v4 = 0, 0, 0, 0, 0

    for i in range(0, len(seq1), 3):
        codon1 = seq1[i:i+3]
        codon2 = seq2[i:i+3]

        if codon1 != codon2:

            for j in range(3):
                base1 = codon1[j]
                base2 = codon2[j]

                if base1 != base2:
                    subs_type = substitution_type(base1, base2)
                    if subs_type:
                        deg1 = pos_degen_seq1[i+j]
                        deg2 = pos_degen_seq2[i+j]
                        weight = 1 if deg1 == deg2 else 0.5

                        if subs_type == 'transition':

                            if 'l0' in (deg1, deg2):
                                s0 += weight
                            elif 'l2s' in (deg1, deg2):
                                s2 += weight
                            elif 'l2c' in (deg1, deg2):
                                if translate(codon1) == translate(codon2):
                                    s2s += weight
                                else:
                                    s2n += weight
                            elif 'l4' in (deg1, deg2):
                                s4 += weight

                        elif subs_type == 'transversion':

                            if 'l0' in (deg1, deg2):
                                v0 += weight
                            elif 'l2s' in (deg1, deg2):
                                v2 += weight
                            elif 'l2c' in (deg1, deg2):
                                if translate(codon1) == translate(codon2):
                                    v2s += weight
                                else:
                                    v2n += weight
                            elif 'l4' in (deg1, deg2):
                                v4 += weight
                    else:
                        continue
                else:
                    continue
        else:
            continue

    # Proportions of transitional differences at 'i'th-fold degenerate sites (i = 0, 2, or 4)

    p0 = (s0 + s2n) / (L0 + L2c) if (L0 + L2c) != 0 else 0    # 0-fold degenerate sites
    p2 = (s2 + s2s) / (L2s + L2c) if (L2s + L2c) != 0 else 0  # 2-fold degenerate sites
    p4 = s4 / L4 if L4 != 0 else 0                            # 4-fold degenerate sites

    # Proportion of transversional differences at 'i'th-fold degenerate sites (i = 0, 2, or 4)

    q0 = v0 / L0 if L0 != 0 else 0                               # 0-fold degenerate sites
    q2 = (v2 + v2n) / (L2s + L2c) if (L2s + L2c) != 0 else 0     # 2-fold degenerate sites
    q4 = (v4 + v2s) / (L4 + L2c) if (L4 + L2c) != 0 else 0       # 4-fold degenerate sites

    return p0, p2, p4, q0, q2, q4

def alpha_beta_calc(p, q):

    if p < 0.25 and q < 0.5:
        a = 1 / (1 - (2*p) - q)
        b = 1 / (1 - (2*q))
    else:
        a = None
        b = None

    return a, b

def A_B_calc(a, b):

    """
    Calculate number of transitional and transversional substitutions per site for each of the 3 classes of nucleotide sites
    """

    if a and b:
        A = (0.5 * np.log(a)) - (0.25 * np.log(b))
        B = (0.5 * np.log(b))
    else:
        A = None
        B = None

    return A, B

def dn_ds_calc(seq1, seq2):

    """Main function for calculating dN and dS"""

    degeneracy_seq1 = get_degeneracy(seq1)
    degeneracy_seq2 = get_degeneracy(seq2)

    # Total number of each degeneracy site in the sequence

    L0_seq1, L2s_seq1, L2c_seq1, L4_seq1 = total_degen(degeneracy_seq1)
    L0_seq2, L2s_seq2, L2c_seq2, L4_seq2 = total_degen(degeneracy_seq2)

    L0 = (L0_seq1 + L0_seq2) / 2
    L2s = (L2s_seq1 + L2s_seq2) / 2
    L2c = (L2c_seq1 + L2c_seq2) / 2
    L2 = L2s + L2c
    L4 = (L4_seq1 + L4_seq2) / 2

    # Compare both sequences
    # Find the proportions of transitions and transversions at 'i'th-fold degenerate sites
    # i = 0, 2, or 4

    P0, P2, P4, Q0, Q2, Q4 = compare_sequences(seq1, seq2, degeneracy_seq1, degeneracy_seq2, 
                                                L0, L2s, L2c, L4)

    a0, b0 = alpha_beta_calc(P0, Q0)
    a2, b2 = alpha_beta_calc(P2, Q2)
    a4, b4 = alpha_beta_calc(P4, Q4)

    A0, B0 = A_B_calc(a0, b0)
    A2, B2 = A_B_calc(a2, b2)
    A4, B4 = A_B_calc(a4, b4)

    if any(v is None for v in [A0, B0, A2, B2, A4, B4]):
        return None, None

    dS = B4 + (((L2 * A2) + (L4 * A4)) / (L2 + L4)) if (L2 + L4) != 0 else None
    dN = A0 + (((L0 * B0) + (L2 * B2)) / (L0 + L2)) if (L0 + L2) != 0 else None

    return dN, dS

def process_gene(args):

    row_tuple, fasta_dict, query_strain, ref_strains_list, path = args
    index, row = row_tuple
    gene_family = row['Gene']
    annotation  = row['Annotation']
    query_gene_id = row[query_strain]

    row_data = {'Gene': gene_family, 'Annotation': annotation}

    if pd.isna(query_gene_id) or str(query_gene_id).strip() == "":
        query_seq = None
    else:
        query_seq = fasta_dict.get(str(query_gene_id).strip())

    temp_dir = tempfile.mkdtemp(dir=path, prefix=f'{gene_family}_')

    try:
        for ref in ref_strains_list:
            ref_gene_id = row[ref]

            if query_seq is None or pd.isna(ref_gene_id) or str(ref_gene_id).strip() == "":
                row_data[ref] = np.nan
                continue

            ref_seq = fasta_dict.get(str(ref_gene_id).strip())
            if not ref_seq:
                row_data[ref] = np.nan
                continue

            safe_ref = ref.replace('.', '_')
            fasta_path   = os.path.join(temp_dir, f'{gene_family}_{safe_ref}.fasta')
            aligned_stem = os.path.join(temp_dir, f'{gene_family}_{safe_ref}_aligned')
            aligned_out  = f'{aligned_stem}.best.fas'

            write_fasta(query_seq, query_gene_id, query_strain,
                        ref_seq,   ref_gene_id,   ref,
                        fasta_path)

            subprocess.run(
                ['prank', '-codon', f'-d={fasta_path}', f'-o={aligned_stem}', '-F'],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL
            )

            query_aligned, ref_aligned = read_aligned_fasta(aligned_out)
            final_query, final_ref     = pairwise_deletion(query_aligned, ref_aligned)

            dN_val, dS_val = dn_ds_calc(final_query, final_ref)

            row_data[ref] = (dN_val - dS_val) if (dN_val is not None and dS_val is not None) else np.nan

    except Exception as e:
        print(f'[WARNING] Failed on {gene_family}: {e}')
        for ref in ref_strains_list:
            row_data.setdefault(ref, np.nan)

    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)

    return row_data

## MAIN CODE!

if __name__ == '__main__':

    matrix_df_all = pd.read_csv(input_matrix)

    ref_strains_list = ref_strains.split(';')
    columns_to_keep = ["Gene", "Annotation", query_strain] + ref_strains_list

    existing_cols = [col for col in columns_to_keep if col in matrix_df_all.columns]
    filtered_df = matrix_df_all[existing_cols].copy()

    strain_cols = [col for col in ([query_strain] + ref_strains_list) if col in filtered_df.columns]
    filtered_df[strain_cols] = filtered_df[strain_cols].replace(r'^\s*$', np.nan, regex=True)
    filtered_df = filtered_df.dropna(subset=strain_cols)

    filtered_df.set_index('Gene', inplace=True)
    filtered_df.to_csv(f'{path}/Filtered_gene_presence_absence.csv')
    filtered_df.reset_index(inplace=True)

    fasta_dict = {record.id: str(record.seq) for record in SeqIO.parse(input_fasta, "fasta")}

    rows = list(filtered_df.iterrows())

    results = []

    with ProcessPoolExecutor(max_workers=n_workers) as executor:
        futures = {
            executor.submit(process_gene, (row_tuple, fasta_dict, query_strain, ref_strains_list, path)): row_tuple[1]['Gene']
            for row_tuple in rows
        }

        for future in as_completed(futures):
            gene = futures[future]
            try:
                results.append(future.result())
            except Exception as e:
                print(f'[ERROR] {gene}: {e}')

    output_df = pd.DataFrame(results)

    output_df = output_df.merge(
        matrix_df_all[['Gene', 'Bacillus_stercoris_DMSS5', 'Bacillus_subtilis_subsp._subtilis_168']],
        on='Gene',
        how='left'
    )

    output_df = output_df.rename(
        columns={'Bacillus_subtilis_subsp._subtilis_168': 'BSU_ID', 'Bacillus_stercoris_DMSS5': 'DMSS_ID'}
    )

    output_df.set_index('Gene', inplace=True)
    output_df.to_csv(f'{path}/dnds_values_all.csv')