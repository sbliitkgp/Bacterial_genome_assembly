#!/usr/bin/env python3

import pandas as pd
import os
import argparse
from collections import defaultdict

parser = argparse.ArgumentParser(description='Compute KEGG module completeness')
parser.add_argument('-i', required=True, help='Path to KofamScan output file')
parser.add_argument('-o', required=True, help='Path to output directory')
args = parser.parse_args()

input_kos = args.i
output_path = args.o

ko_dict = defaultdict(set)

with open(input_kos, 'r') as fp:
    for line in fp:
        parts = line.strip().split()

        if not parts:
            continue

        locus_tag = parts[0]
        kos = parts[1:]
        prefix = locus_tag.split('_')[0]

        if kos:
            ko_dict[prefix].update(kos)

output_file = f'{output_path}/Strain_KO_all.txt'

with open(output_file, 'w') as f:
    for prefix, kos in ko_dict.items():
        if kos:
            ko_string = '\t'.join(sorted(kos))
            f.write(f"{prefix}\t{ko_string}\n")