#!/usr/bin/env python3

import bionumpy as bnp
import numpy as np
import argparse
from concurrent.futures import ThreadPoolExecutor
import os

parser = argparse.ArgumentParser(description='Replace IUPAC characters in corrected nanopore sequences')
parser.add_argument('-i', required=True, help='Input file (Ratatosk-corrected nanopore reads FASTQ file)')
parser.add_argument('-o', required=True, help='Output file')
parser.add_argument('--cores', required=True, help='Number of CPU cores')
args = parser.parse_args()

input_fastq = args.i
output_fastq = args.o
core_num = int(args.cores)

IUPAC_MAP = {
    ord('R'): b'AG', ord('Y'): b'CT', ord('S'): b'GC', ord('W'): b'AT',
    ord('K'): b'GT', ord('M'): b'AC', ord('B'): b'CGT', ord('D'): b'AGT',
    ord('H'): b'ACT', ord('V'): b'ACG', ord('N'): b'ACGT'
}

_thread_local_rng = None

def get_rng():
    global _thread_local_rng
    if _thread_local_rng is None:
        _thread_local_rng = np.random.default_rng()
    return _thread_local_rng

def replace_iupac(sequence):
    rng = get_rng()
    seq_bytes = bytearray(sequence, 'utf-8')
    for i, base_byte in enumerate(seq_bytes):
        if base_byte in IUPAC_MAP:
            choices = IUPAC_MAP[base_byte]
            seq_bytes[i] = choices[rng.integers(len(choices))]

    return seq_bytes.decode('utf-8')

def process_chunk(chunk):
    new_sequences = [replace_iupac(str(seq)) for seq in chunk.sequence]
    chunk.sequence = bnp.as_encoded_array(new_sequences, chunk.sequence.encoding)
    return chunk

reader = bnp.open(input_fastq)
writer = bnp.open(output_fastq, 'w')

with ThreadPoolExecutor(max_workers=core_num) as pool:
    for processed_chunk in pool.map(process_chunk, reader.read_chunks()):
        writer.write(processed_chunk)