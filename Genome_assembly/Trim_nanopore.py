#!/usr/bin/env python3

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

parser = argparse.ArgumentParser(description="Trim and filter corrected Nanopore reads.")
parser.add_argument("-i", "--input", required=True, help="Input FASTQ file")
parser.add_argument("-o", "--output", required=True, help="Output FASTQ file")
parser.add_argument("-c", "--cutoff", required=True, help="Quality score cutoff")
parser.add_argument("-t", "--threads", required=True, help="Number of threads")
args = parser.parse_args()

input_fastq = args.input
output_fastq = args.output
qual_cutoff = int(args.cutoff)
cores = int(args.threads)

def process_read(record):
    quals = record.letter_annotations.get("phred_quality", [])
    if not quals:
        return None

    start_idx = next((i for i, q in enumerate(quals) if q >= qual_cutoff), None)
    if start_idx is None:
        return None

    end_idx = next((len(quals) - i for i, q in enumerate(reversed(quals)) if q >= qual_cutoff), None)
    if end_idx is None or start_idx >= end_idx:
        return None

    trimmed = record[start_idx:end_idx]

    trimmed_quals = trimmed.letter_annotations["phred_quality"]
    if sum(trimmed_quals) / len(trimmed_quals) < qual_cutoff:
        return None

    return trimmed

BATCH_SIZE = 500

def process_batch(batch):
    return [process_read(record) for record in batch]

def batched(iterable, size):
    batch = []
    for item in iterable:
        batch.append(item)
        if len(batch) == size:
            yield batch
            batch = []
    if batch:
        yield batch

with open(output_fastq, "w") as out_handle:
    records = SeqIO.parse(input_fastq, "fastq")

    with ThreadPoolExecutor(max_workers=cores) as pool:
        futures = {pool.submit(process_batch, batch): i
                   for i, batch in enumerate(batched(records, BATCH_SIZE))}

        for future in sorted(futures, key=lambda f: futures[f]):
            for processed_rec in future.result():
                if processed_rec is not None:
                    SeqIO.write(processed_rec, out_handle, "fastq")