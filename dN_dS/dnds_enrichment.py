#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import re
from matplotlib_venn import venn2, venn3
from collections import defaultdict
from matplotlib_venn.layout.venn2 import DefaultLayoutAlgorithm as Layout2
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import scipy.stats as stats
import plotly.express as px
import kaleido
from itertools import combinations
import ast
from statsmodels.stats.multitest import fdrcorrection
import os
import argparse

parser = argparse.ArgumentParser(description='Perform functional enrichment analysis of the dN - dS results')
parser.add_argument('-i', required=True, help='File with calculated dN - dS values')
parser.add_argument('-qs', required=True, help='Query strain name')
parser.add_argument('-rs', required=True, help="Name of reference strain (if multiple, separate by ';')")
parser.add_argument('-g', required=True, help='Gene presence/absence CSV file')
parser.add_argument('-gaf', required=True, help='Gene association CSV file')
parser.add_argument('-cog', required=True, help='COG classification TSV file')
parser.add_argument('-alpha', required=True, help='Level of significance for statistical enrichment')
parser.add_argument('-o', required=True, help='Output path')
args = parser.parse_args()

input_csv = args.i
query_strain = args.qs
gene_pa = args.g
gene_assoc_file = args.gaf
cog_tsv_file = args.cog
ref_strains = args.rs
output_path = args.o
alpha_val = float(args.alpha)

plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['axes.unicode_minus'] = False

pos_out = os.path.join(output_path, 'positive_selection_new_figs')
neg_out = os.path.join(output_path, 'negative_selection_new_figs')
os.makedirs(pos_out, exist_ok=True)
os.makedirs(neg_out, exist_ok=True)

dnds_df = pd.read_csv(input_csv)
matrix_df = pd.read_csv(gene_pa)
cog_df = pd.read_csv(cog_tsv_file, sep='\t')

database_df = pd.read_csv(gene_assoc_file)
database_df['genes'] = database_df['genes'].str.split(';')
database_df.set_index('category', inplace=True)

bsu_col = matrix_df['Bacillus_subtilis_subsp._subtilis_168'].dropna().astype(str)
bsu_col = bsu_col[bsu_col.str.strip() != ""]
bsu_lists = bsu_col.str.replace('"', '').str.split()
background_genes = bsu_lists.explode().tolist()

ref_strain_list = ref_strains.strip().split(';')
query_strain_mod = query_strain.replace("_", " ")

def extract_strain_name(full_name):
    pattern = r'^[A-Z][a-z]+_[a-z]+_(?:subsp\.?_[a-z]+_)?'
    return re.sub(pattern, '', full_name)

strain_labels = {s: extract_strain_name(s) for s in ref_strain_list}

pos_sets = [set(dnds_df[dnds_df[strain] > 0]['Gene']) for strain in ref_strain_list]
neg_sets = [set(dnds_df[dnds_df[strain] < 0]['Gene']) for strain in ref_strain_list]

def filter_dnds(df, target_cols, ref_strain_list, condition, output_csv):

    mask = pd.Series(True, index=df.index)
    
    for col in ref_strain_list:
        if condition == '>':
            if col in target_cols:
                mask = mask & (df[col] > 0)
            else:
                mask = mask & ~(df[col] > 0)
                
        elif condition == '<':
            if col in target_cols:
                mask = mask & (df[col] < 0)
            else:
                mask = mask & ~(df[col] < 0)
        else:
            raise ValueError("Condition must be '>' or '<'")
            
    filtered_df = df[mask]

    if filtered_df.empty:
        return None

    filtered_df.set_index('Gene', inplace=True)
    filtered_df.to_csv(output_csv)
    filtered_df.reset_index(inplace=True)

    return filtered_df

def build_label(target_cols, strain_labels):
    if len(target_cols) < len(strain_labels):
        return '_'.join(strain_labels[s] for s in target_cols)
    else:
        return 'all'

def run_all_combinations(df, ref_strain_list, condition, output_path, strain_labels):

    results = {}
    prefix = 'Positive' if condition == '>' else 'Negative'

    for r in range(1, len(ref_strain_list) + 1):
        for target_cols in combinations(ref_strain_list, r):
            target_cols = list(target_cols)
            label = build_label(target_cols, strain_labels)
            out_csv = f'{output_path}/{prefix}_{label}.csv'
            results[f'{prefix}_{label}'] = filter_dnds(df, target_cols, ref_strain_list, condition, out_csv)

    return results

pos_results = run_all_combinations(dnds_df, ref_strain_list, '>', pos_out, strain_labels)
neg_results = run_all_combinations(dnds_df, ref_strain_list, '<', neg_out, strain_labels)

# Functional enrichment analysis

def enrich(lstB, col_name, database_df):

    temp_df = pd.DataFrame()
    for pathway, gene_ids in database_df.iterrows():
        lstA = set(gene_ids['genes'])
        matches = len(lstA.intersection(set(lstB)))
        path_dict = {'Pathway':[pathway], col_name:[matches]}
        df = pd.DataFrame(path_dict)
        if temp_df.empty:
            temp_df = df
        else:
            temp_df = pd.concat([temp_df, df])

    return temp_df

def fisher_test(df, N_study, N_ref):

    fisher_df = pd.DataFrame()
    
    for i in range(len(df)):
        n_study = df.iloc[i, 0]
        n_ref = df.iloc[i, 1]
        pathway = df.index[i]
        cell = (N_ref - N_study) - (n_ref - n_study)

        if cell < 0:
            continue

        cont_table = [[n_study, (n_ref - n_study)], [(N_study - n_study), ((N_ref - N_study) - (n_ref - n_study))]]
        odd_ratio, p_value = stats.fisher_exact(cont_table, alternative='greater')
        fisher_dict = {'Pathway':[pathway], 'p-value':[p_value]}
        temp_fisher_df = pd.DataFrame(fisher_dict)
        if fisher_df.empty:
            fisher_df = temp_fisher_df
        else:
            fisher_df = pd.concat([fisher_df, temp_fisher_df])
            
    return fisher_df

def fdr(df, alpha):

    df_bh = df.copy()
    df_bh.reset_index(inplace=True)
    pvals = df_bh['p-value'].to_numpy()
    reject, pvals_corrected = fdrcorrection(pvals, alpha=alpha, method='indep', is_sorted=False)
    df_bh['adj_p-value'] = pvals_corrected
    df_bh = df_bh[df_bh['adj_p-value'] <= alpha]
    df_bh = df_bh.sort_values('Fold_enrichment', ascending=False)
    df_bh = df_bh.assign(neg_log10_FDR = lambda x: (-(np.log10(x['adj_p-value']))))
    df_bh = df_bh.loc[df_bh['Fold_enrichment'] >= 1]

    return df_bh

def extract_genes(df, database_df, lstA):

    df_temp = pd.DataFrame()

    for i in df.index:
        pathway_gene = database_df.loc[i, 'genes']
        study_set = set(lstA)
        pathway_set = set(pathway_gene)
        enrich_genes = list(pathway_set.intersection(study_set))
        gene_dict = {'Pathway':[i], 'Enriched_genes':[enrich_genes]}
        df2_temp = pd.DataFrame(gene_dict)
        if df_temp.empty:
            df_temp = df2_temp
        else:
            df_temp = pd.concat([df_temp, df2_temp])

    if df_temp.empty:
        return pd.DataFrame(columns=['Pathway', 'Enriched_genes'])

    return df_temp

def pea(database_df, background_genes, study_genes, alpha):

    N_study = len(study_genes)
    N_ref = len(background_genes)

    background_df = enrich(background_genes, 'n_ref', database_df)
    background_df.set_index('Pathway', inplace=True)
    
    study_df_temp = enrich(study_genes, 'n_study', database_df)
    study_df_temp.set_index('Pathway', inplace=True)
    study_df = pd.merge(study_df_temp, background_df, left_index=True, right_index=True, how='inner')

    study_df = study_df.assign(Fold_enrichment = lambda x: ((x['n_study']/N_study)/(x['n_ref']/N_ref)))

    study_df_pval = fisher_test(study_df, N_study, N_ref)
    study_df_pval.set_index('Pathway', inplace=True)
    study_df = pd.merge(study_df, study_df_pval, left_index=True, right_index=True, how='inner')

    study_df_bh = fdr(study_df, alpha)

    if study_df_bh.empty:
        print(" -> No pathways survived FDR correction — falling back to COG classification.")
        return None, None

    study_df_bh.set_index('Pathway', inplace=True)

    study_enrich = extract_genes(study_df_bh, database_df, study_genes)
    study_enrich.set_index('Pathway', inplace=True)

    return study_df_bh, study_enrich

def plot_pea(df, title, out_path, vmin, vmax):

    df_plot = df.reset_index()
    df_plot = df_plot.sort_values('Fold_enrichment', ascending=False)

    df_top = df_plot.head(10)
    n_total = len(df_plot)
    n_plotted = len(df_top)

    plt.figure(figsize=(10, min(8, max(4, n_plotted * 0.5))))

    cmap = plt.get_cmap('viridis_r')
    norm = Normalize(vmin=vmin, vmax=vmax)
    colors = [cmap(norm(val)) for val in df_top['neg_log10_FDR']]

    ax = sns.barplot(
        data=df_top,
        x='Fold_enrichment',
        y='Pathway',
        palette=colors,
        hue='Pathway',
        dodge=False,
        legend=False
    )

    plt.xlabel('Fold Enrichment')
    plt.ylabel('Pathway')

    sm = ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax)
    cbar.set_label('-log10(FDR)')

    plt.tight_layout()
    plt.savefig(f"{out_path}/{title}.pdf", dpi=600, bbox_inches='tight')
    plt.savefig(f"{out_path}/{title}.svg", dpi=600, bbox_inches='tight')
    plt.close()

def rectify_gene_list(gene_list):
    rectified_genes = []

    for item in gene_list:
        copies = str(item).split()
        if len(copies) > 1:
            for gene in copies:
                clean_gene = gene.replace('"', '')
                rectified_genes.append(clean_gene)
        else:
            rectified_genes.append(item)
    
    return rectified_genes

# Functional classification analysis

def cog_assoc(genes_df, cog_file):
    
    columns_to_extract = ['QUERY_ID', 'COG_DESCRIPTION', 'COG_LETTER', 'COG_NAME']

    genes_df = genes_df.merge(
        cog_file[columns_to_extract], 
        left_on='DMSS_ID', 
        right_on='QUERY_ID', 
        how='left'
    )

    genes_df = genes_df.drop(columns=['QUERY_ID'])

    return genes_df

def plot_cog_counts(df, out_filename):

    cog_counts = df.groupby('COG_DESCRIPTION')['DMSS_ID'].count().reset_index()
    cog_counts.columns = ['COG_DESCRIPTION', 'Gene_count']
    cog_counts = cog_counts.sort_values('Gene_count', ascending=False)

    plt.figure(figsize=(10, min(8, max(4, len(cog_counts) * 0.5))))

    ax = sns.barplot(
        data=cog_counts,
        x='Gene_count',
        y='COG_DESCRIPTION',
        color='#0f87fc',
        dodge=False,
        legend=False
    )

    for bar, value in zip(ax.patches, cog_counts['Gene_count']):
        ax.text(
            bar.get_width() + 0.1,
            bar.get_y() + bar.get_height() / 2,
            str(value),
            va='center', ha='left',
            color='black', fontweight='bold'
        )

    plt.xlabel('Number of Genes')
    plt.ylabel('COG Description')

    plt.tight_layout()
    plt.savefig(f"{out_filename}.pdf", dpi=600, bbox_inches='tight')
    plt.savefig(f"{out_filename}.svg", dpi=600, bbox_inches='tight')
    plt.close()

# Main code for functional enrichment/association

pea_results = {}

for label, df in {**pos_results, **neg_results}.items():

    if df is None:
        continue

    out_dir = pos_out if label.startswith('Positive') else neg_out
    study_genes = df['BSU_ID'].dropna().tolist()

    print(f"\n[{label}] {len(study_genes)} study genes")

    use_cog = False

    if len(study_genes) >= 100:
        rectified_study = rectify_gene_list(study_genes)
        rectified_background = rectify_gene_list(background_genes)
        study_df_bh, study_enrich = pea(database_df, rectified_background, rectified_study, alpha_val)

        if study_df_bh is not None:
            pea_results[label] = (study_df_bh, study_enrich, out_dir)
            study_df_bh.to_csv(f"{out_dir}/{label}_enrichment.csv")
            study_enrich.to_csv(f"{out_dir}/{label}_enriched_genes.csv")
            print(" -> Enrichment analysis")
        else:
            print(" -> COG classification")
            use_cog = True

    else:
        use_cog = True

    if use_cog:
        print(" -> COG classification")
        cog_df_results = cog_assoc(df, cog_df)
        cog_df_results = cog_df_results.dropna(subset=['COG_DESCRIPTION'])
        if not cog_df_results.empty:
            plot_cog_counts(cog_df_results, f"{out_dir}/{label}_COG")

if pea_results:
    all_neg_log10 = pd.concat(
        [df_bh['neg_log10_FDR'] for df_bh, _, _ in pea_results.values()]
    )
    vmin = all_neg_log10.min()
    vmax = all_neg_log10.max()

    for label, (study_df_bh, study_enrich, out_dir) in pea_results.items():
        plot_pea(study_df_bh, label, out_dir, vmin, vmax)
