#!/bin/bash

# Download all software packages mentioned in "README.md"

set -e

error_exit() {
  echo "Error: $1"
  exit 1
}

export PYTHONWARNINGS="ignore"

## Input files--------------------------------------------------------------------------------------------------------------------------------------------------------

base_dir="/home/genome_analysis"                       # Base directory
scripts_dir="$base_dir/scripts"                              # Directory containing all the scripts

strain_name="DMSS5"                                          # Name of strain whose genome has been sequenced (without spaces)
gram="+"                          # Is the strain gram positive ("+") or gram negative ("-")?

# Which species does the strain likely belong to? Can enter multiple (separated by ;)
strain_taxa="Bacillus subtilis;Bacillus stercoris;Bacillus inaquosorum;Bacillus spizizenii;Bacillus halotolerans;Bacillus rugosus;Bacillus tequilensis;Bacillus mojavensis"

short_for_reads="$base_dir/illumina_reads/DMSS5_illu_for.fq"     # Forward reads from Illumina
short_rev_reads="$base_dir/illumina_reads/DMSS5_illu_rev.fq"     # Reverse reads from Illumina
ont="$base_dir/nanopore_reads/DMSS5_nanopore_raw.fastq"          # Reads from Nanopore
cores="16"                                                       # Number of CPU cores for parallel processing

progMedusa="/home/medusa"         # Path to the MeDuSa directory
baktadb="/home/db"                # Path to the Bakta database

# Annotation details
# Assuming that you have registered the following details in NCBI/ENA
bioproject="PRJNA1525825"
locus_tag="DMSS"             # Locus tag prefix

# For prediction of metabolic capabilities
# Refer to https://github.com/takaram/kofam_scan
exec_annot_dir="/home/sayak/kofamscan/bin/kofam_scan-1.3.0"    # Path to directory containing the exec_annotation of KofamScan
profile_dir="/home/sayak/kofamscan/db/profiles"                # Path to KOfam profiles downloaded
ko_list_path="/home/sayak/kofamscan/db/ko_list"                # Path to KO list of KOfam
hmmsearch_path="/opt/anaconda3/envs/sayak/bin/hmmsearch"       # Path to hmmsearch executable
parallel_path="/opt/anaconda3/envs/sayak/bin/parallel"         # Path to parallel package from GNU (can be /usr/bin/parallel if set globally)

# For phylogenetic inference:
outgroups="GCF_000015785.2;GCF_006094295.1"     # What to keep as outgroup for generating rooted tree? Can enter multiple RefSeq IDs (separated by ;)
# (Bacillus velezensis FZB42, Bacillus cereus ATCC 14579)
type_strains="GCF_006088795.1;GCF_000009045.1"  # Any type strain to include in the phylogenetic tree? Can enter multiple RefSeq IDs (separated by ;)
# (Bacillus subtilis subsp. subtilis NCIB 3610, Bacillus subtilis subsp. subtilis 168)

## -----------------------------------------------------------------------------------------------------------------------------------------------------------------

echo ""
echo "#################################################################"
echo "One script to rule them all, one script to align them,"
echo "One script to assemble them all, and in the FASTA bind them!"
echo "Let the pipeline commence!"
echo "#################################################################"
echo ""

## -----------------------------------------------------------------------------------------------------------------------------------------------------------------

for file_var in "short_for_reads" "short_rev_reads" "ont"; do
    filepath="${!file_var}"
    if [[ "$filepath" == *.gz ]]; then
        echo "Decompressing FASTQ files..."
        if [[ -f "$filepath" ]]; then
            echo "Decompressing $filepath..."
            gunzip -f "$filepath"
            new_path="${filepath%.gz}"
            eval "$file_var=\"$new_path\""
        else
            echo "Warning: $filepath not found, skipping gunzip."
        fi
    fi
done

counting_stats() {
    local file=$1
    
    if [[ ! -f "$file" ]]; then
        echo "0"
        return
    fi

    local first_char=$(cat "$file" | head -c 1)

    if [[ "$first_char" == ">" ]]; then
        echo $(cat "$file" | grep -c "^>")
    elif [[ "$first_char" == "@" ]]; then
        echo $(cat "$file" | wc -l | awk '{print int($1 / 4)}')
    else
        echo "0"
    fi
}

stats_file="$base_dir/statistics.txt"

qc_dir="$base_dir/reads_qc_plots"
mkdir -p "$qc_dir"

echo "Performing quality check of raw reads..."
echo "Before read correction and filtering:" >> "$stats_file"
echo "Number of Illumina forward reads = $(counting_stats "$short_for_reads")" >> "$stats_file"
echo "Number of Illumina reverse reads = $(counting_stats "$short_rev_reads")" >> "$stats_file"
echo "Number of nanopore reads = $(counting_stats "$ont")" >> "$stats_file"
echo "" >> "$stats_file"
python3 "$scripts_dir/Reads_QC.py" --out "$qc_dir" --ont "$ont" --ifor "$short_for_reads" --irev "$short_rev_reads" --mod 'raw' --cores "$cores" || error_exit "QC of raw reads failed!"

mod_reads="$base_dir/modified_reads"
mkdir -p "$mod_reads"

echo "Filtering and trimming Illumina reads..."
fastp -i "$short_for_reads" -I "$short_rev_reads" -o "$mod_reads/Filtered_for_illu.fq" -O "$mod_reads/Filtered_rev_illu.fq" --unpaired1 "$mod_reads/Unpaired_illu.fq" --unpaired2 "$mod_reads/Unpaired_illu.fq" --html "$qc_dir/Illumina_fastp_report.html" --json "$qc_dir/Illumina_fastp_report.json" --detect_adapter_for_pe > /dev/null 2>&1 || error_exit "Filtering of Illumina reads failed!"
rm -f "$qc_dir/Illumina_fastp_report.json"

echo "Correcting raw Nanopore reads using filtered Illumina reads..."
Ratatosk correct -c "$cores" -s "$mod_reads/Filtered_for_illu.fq" -s "$mod_reads/Filtered_rev_illu.fq" -s "$mod_reads/Unpaired_illu.fq" -l "$ont" -o "$mod_reads/Corrected_nano_temp" > /dev/null 2>&1 || error_exit "Long-read polishing failed!"
python3 "$scripts_dir/Fix_IUPAC.py" -i "$mod_reads/Corrected_nano_temp.fastq" -o "$mod_reads/Corrected_nano.fastq" --cores "$cores" || error_exit "Failed to replace non-standard characters in nanopore reads!"
rm -f "$mod_reads/Corrected_nano_temp.fastq"

echo "Trimming out low-quality ends of corrected Nanopore reads..."
python3 "$scripts_dir/Trim_nanopore.py" -i "$mod_reads/Corrected_nano.fastq" -o "$mod_reads/Corrected_nano_trimmed.fastq" -c "5" -t "$cores" || error_exit "Failed to trim corrected Nanopore reads!"

echo "Performing quality check of filtered and corrected reads..."
echo "After read correction and filtering:" >> "$stats_file"
echo "Number of Illumina forward reads = $(counting_stats "$mod_reads/Filtered_for_illu.fq")" >> "$stats_file"
echo "Number of Illumina reverse reads = $(counting_stats "$mod_reads/Filtered_rev_illu.fq")" >> "$stats_file"
echo "Number of Illumina unpaired reads = $(counting_stats "$mod_reads/Unpaired_illu.fq")" >> "$stats_file"
echo "Number of corrected and trimmed nanopore reads = $(counting_stats "$mod_reads/Corrected_nano_trimmed.fastq")" >> "$stats_file"
echo "" >> "$stats_file"
python3 "$scripts_dir/Reads_QC.py" --out "$qc_dir" --ont "$mod_reads/Corrected_nano_trimmed.fastq" --ifor "$mod_reads/Filtered_for_illu.fq" --irev "$mod_reads/Filtered_rev_illu.fq" --mod 'modified' --cores "$cores" || error_exit "QC of modified reads failed!"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

kmer_dir="$base_dir/kmers"
mkdir -p "$kmer_dir"

echo ""
echo "Estimating genome size and read coverage..."
jellyfish count -m 21 -s 100M -t "$cores" -C "$mod_reads/Filtered_for_illu.fq" "$mod_reads/Filtered_rev_illu.fq" "$mod_reads/Unpaired_illu.fq" -o "$kmer_dir/Illumina_kmers.jf" > /dev/null 2>&1 || error_exit "Failed to estimate 21-mer frequencies in Illumina reads!"
jellyfish histo "$kmer_dir/Illumina_kmers.jf" > "$kmer_dir/Illumina_kmers.histo" 2>/dev/null || error_exit "Failed to estimate 21-mer frequencies in Illumina reads!"
python3 "$scripts_dir/kmer_dist_illumina.py" --kmer "$kmer_dir/Illumina_kmers.histo" --out "$qc_dir" --ifor "$mod_reads/Filtered_for_illu.fq" --irev "$mod_reads/Filtered_rev_illu.fq" --iunp "$mod_reads/Unpaired_illu.fq" --ont "$mod_reads/Corrected_nano_trimmed.fastq" --stats "$stats_file" || error_exit "Failed to estimate genome size and read coverages!"

rm -rf "$kmer_dir"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

denovo_dir="$base_dir/denovo_assembly"
mkdir -p "$denovo_dir"

echo ""
echo "Assembling corrected Nanopore reads into contigs..."
genome_size_est=$(awk '/Estimated genome size/ {print $5}' "$stats_file")
flye --nano-corr "$mod_reads/Corrected_nano_trimmed.fastq" --genome-size "${genome_size_est}m" --asm-coverage 40 --out-dir "$denovo_dir" --threads "$cores" > /dev/null 2>&1 || error_exit "de Novo genome assembly failed!"

echo "Polishing de novo assembled genome using Illumina reads..."

denovo_index_dir="$denovo_dir/assembly_index"
mkdir -p "$denovo_index_dir"

bowtie2-build --quiet "$denovo_dir/assembly.fasta" "$denovo_index_dir/denovo_assembly"

sub_threads=$(( cores / 2 ))
if [ "$sub_threads" -lt 1 ]; then sub_threads=1; fi

bowtie2 -p "$sub_threads" -a --local -x "$denovo_index_dir/denovo_assembly" -U "$mod_reads/Filtered_for_illu.fq" -S "$denovo_dir/denovo_for.sam" > /dev/null 2>&1 &
pid1=$!

bowtie2 -p "$sub_threads" -a --local -x "$denovo_index_dir/denovo_assembly" -U "$mod_reads/Filtered_rev_illu.fq" -S "$denovo_dir/denovo_rev.sam" > /dev/null 2>&1 &
pid2=$!

wait $pid1 || error_exit "Alignment of forward reads to assembled genome failed!"
wait $pid2 || error_exit "Alignment of reverse reads to assembled genome failed!"

polypolish filter --in1 "$denovo_dir/denovo_for.sam" --in2 "$denovo_dir/denovo_rev.sam" --out1 "$denovo_dir/denovo_for_filtered.sam" --out2 "$denovo_dir/denovo_rev_filtered.sam" > /dev/null 2>&1 || error_exit "Filtering of SAM files failed!"
polypolish polish "$denovo_dir/assembly.fasta" "$denovo_dir/denovo_for_filtered.sam" "$denovo_dir/denovo_rev_filtered.sam" > "$denovo_dir/denovo_polished.fasta" 2>/dev/null || error_exit "Polishing of assembled genome failed!"

echo "De novo assembled genome:" >> "$stats_file"
if [ -f "$denovo_dir/assembly_info.txt" ]; then
    cat "$denovo_dir/assembly_info.txt" >> "$stats_file"
else
    echo "Warning: assembly_info.txt not found." >> "$stats_file"
fi
echo "" >> "$stats_file"
echo "After polishing:" >> "$stats_file"
echo "Number of polished contigs = $(counting_stats "$denovo_dir/denovo_polished.fasta")" >> "$stats_file"
samtools faidx "$denovo_dir/denovo_polished.fasta"
cut -f1,2 "$denovo_dir/denovo_polished.fasta.fai" >> "$stats_file"
echo "" >> "$stats_file"

mv "$denovo_dir/denovo_polished.fasta" "$base_dir/${strain_name}_denovo_polished.fasta"
mv "$denovo_dir/assembly_graph.gfa" "$base_dir/${strain_name}_denovo.gfa"
rm -rf "$denovo_dir"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

genome_dir="$base_dir/refseq_genomes"
mkdir -p "$genome_dir"

export EMAIL="genome@example.com"

parallel_cmd=()
if [ "$cores" -gt 4 ]; then
    parallel_cmd=(--parallel 4)
fi

IFS=';' read -ra species_list <<< "$strain_taxa"

for species in "${species_list[@]}"; do
    
    species=$(echo "$species" | xargs)
    
    echo "  -> Searching for NCBI TaxID of: $species..."
    taxid=$(esearch -db taxonomy -query "${species}[Scientific Name]" -email "genome@example.com" </dev/null 2>/dev/null | efetch -format uid | head -n 1)

    if [ -z "$taxid" ]; then
        echo "Warning: Could not find a valid NCBI TaxID for '$species'. Skipping..."
        continue
    fi

    echo "  -> Successfully found TaxID for $species: $taxid"

    echo "  -> Downloading completed genomes for $species..."
    ncbi-genome-download "${parallel_cmd[@]}" --section refseq --formats fasta --assembly-levels complete --species-taxids "$taxid" bacteria --flat-output --output-folder "$genome_dir" > /dev/null 2>&1  || echo "Warning: Could not download genomes for $species"
done

echo "  -> Removing duplicate genomes..."
mkdir -p "$genome_dir/temp_unique"
ids=$(ls "$genome_dir"/*.fna.gz | grep -oP '\d+\.\d+' | sort -u)

for id in $ids; do
    if ls "$genome_dir/GCF_$id"* >/dev/null 2>&1; then
        mv "$genome_dir/GCF_$id"* "$genome_dir/temp_unique/"
    fi
done

rm -f "$genome_dir"/*.fna.gz
mv "$genome_dir/temp_unique"/* "$genome_dir/"
rm -rf "$genome_dir/temp_unique"

find "$genome_dir" -name "*.fna.gz" > "$genome_dir/reference_genomes_list.txt"

if [ ! -s "$genome_dir/reference_genomes_list.txt" ]; then
  error_exit "Valid TaxIDs were found, but no completed genomes were successfully downloaded."
fi

echo ""
echo "Calculating average nucleotide identities of assembled contigs to reference genomes..."
fastANI -q "$base_dir/${strain_name}_denovo_polished.fasta" --rl "$genome_dir/reference_genomes_list.txt" -o "$genome_dir/${strain_name}_denovo_ani.txt" -t "$cores" > /dev/null 2>&1 || error_exit "Could not calculate ANI!"
mv "$genome_dir/${strain_name}_denovo_ani.txt" "$base_dir/${strain_name}_denovo_ani.txt"
rm -f "$genome_dir/reference_genomes_list.txt"

ani_file="$base_dir/${strain_name}_denovo_ani.txt"
lookup_file="$base_dir/accession_lookup.txt"
> "$lookup_file"

all_ani_ids=$(awk '{print $2}' "$ani_file" | grep -oP '(GCF|GCA)_\d+\.\d+' | sort -u)
IFS=';' read -ra og_list <<< "$outgroups"
IFS=';' read -ra ts_list <<< "$type_strains"
all_ani_ids+=$'\n'$(printf '%s\n' "${og_list[@]}" "${ts_list[@]}")

if [[ -z "$all_ani_ids" ]]; then
    echo "ERROR: No accessions found. Check if $ani_file exists and has content."
    exit 1
fi

echo "Fetching strain names of genomes compared..."

fetch_accession() {
    local accession="$1"
    local lookup_file="$2"
    [[ -z "$accession" ]] && return

    biosample_summary=$(esearch -db assembly -query "$accession" </dev/null | elink -target biosample | esummary 2>/dev/null)

    if [[ -z "$biosample_summary" ]]; then
        echo "  -> WARNING: Could not fetch BioSample for $accession"
        echo -e "${accession}\tUnknown" >> "${lookup_file}.tmp.${accession}"
        return
    fi

    organism=$(echo "$biosample_summary" | xtract -pattern DocumentSummary -element Organism | xargs)
    strain=$(echo "$biosample_summary" | xtract -pattern DocumentSummary -block Attribute -if Attribute@attribute_name -equals strain -element Attribute | xargs)

    if [[ -z "$strain" ]]; then
        strain=$(echo "$biosample_summary" | xtract -pattern DocumentSummary -block Attribute -if Attribute@attribute_name -equals isolate -element Attribute | xargs)
    fi

    if [[ -z "$strain" ]]; then
        strain=$(echo "$biosample_summary" | xtract -pattern DocumentSummary -block Attribute -if Attribute@attribute_name -equals "sample name" -element Attribute | xargs)
    fi

    if [[ -n "$strain" ]]; then
        strain_entry=$(echo "${organism} ${strain}" | sed 's/ /_/g')
    else
        strain_entry=$(echo "${organism}" | sed 's/ /_/g')
    fi

    echo -e "${accession}\t${strain_entry}" >> "${lookup_file}.tmp.${accession}"
}
export -f fetch_accession

echo "$all_ani_ids" | grep -v '^$' | xargs -P 3 -I {} bash -c 'sleep $((RANDOM % 3)); fetch_accession "$@"' _ {} "$lookup_file"

cat "${lookup_file}".tmp.* >> "$lookup_file" 2>/dev/null
rm -f "${lookup_file}".tmp.*

best_match_line=$(sort -k3,3nr "$ani_file" | head -n 1)
best_ref_path=$(echo "$best_match_line" | awk '{print $2}')
best_ani=$(echo "$best_match_line" | awk '{print $3}')
best_gcf=$(basename "$best_ref_path" | grep -oP '(GCF|GCA)_\d+\.\d+')
best_strain_info=$(grep "^${best_gcf}" "$lookup_file" | cut -f2 | tr '_' ' ')

{
echo "Average nucleotide identity match:"
echo "Strain = ${best_strain_info}"
echo "Accession ID = ${best_gcf}"
echo "ANI value = ${best_ani}%"
echo "" 
} >> "$stats_file"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

echo ""
echo "Scaffolding polished contigs using related reference genomes..."

scaff_dir="$base_dir/scaffolds"
mkdir -p "$scaff_dir"
scaff_dir_genomes="$scaff_dir/related_genomes"
mkdir -p "$scaff_dir_genomes"

awk -F'\t' '$3 > 98 { print $2 }' "$ani_file" | while read -r filepath; do
    if [ -f "$filepath" ]; then
        cp "$filepath" "$scaff_dir_genomes/"
    else
        echo "  -> Warning: Could not find $filepath"
    fi
done

cp "$progMedusa/medusa.jar" "$scaff_dir/medusa.jar"
cp -r "$progMedusa/medusa_scripts" "$scaff_dir/medusa_scripts"
ln -s "$scaff_dir/medusa_scripts" ./medusa_scripts

java -jar "$scaff_dir/medusa.jar" -f "$scaff_dir_genomes" -i "$base_dir/${strain_name}_denovo_polished.fasta" -o "$scaff_dir/${strain_name}_scaffolds.fasta" > /dev/null 2>&1 || error_exit "Failed to scaffold polished contigs!"
mv "$scaff_dir/${strain_name}_scaffolds.fasta" "$base_dir/${strain_name}_scaffolds.fasta"
rm -rf "$scaff_dir"

echo "Scaffolds:" >> "$stats_file"
grep -A 2 "Number of scaffolds:" "$base_dir/${strain_name}_denovo_polished.fasta_SUMMARY" >> "$stats_file"
echo "" >> "$stats_file"

rm -f "$base_dir/${strain_name}_scaffolds.fasta_SUMMARY"
rm -rf "$base_dir/medusa_scripts"

echo "Reorienting assembled genome..."
reorient_dir="$base_dir/reoriented_genome"
dnaapler chromosome -i "$base_dir/${strain_name}_scaffolds.fasta" -o "$reorient_dir" -p "$strain_name" -t "$cores" > /dev/null 2>&1 || error_exit "Failed to reorient assembled genome!"
mv "$reorient_dir/${strain_name}_reoriented.fasta" "$base_dir/${strain_name}_scaffolds_reoriented.fasta"
rm -rf "$reorient_dir"

echo "Generating visual comparison of assembled and closest reference genomes (Part 2)..."
fastANI -q "$base_dir/${strain_name}_scaffolds_final.fasta" -r "$best_ref_path" --visualize -o "$base_dir/${strain_name}_deNovo_compare.out" > /dev/null 2>&1 || error_exit "Could not compare assembled and closely-related genomes!"
Rscript "$scripts_dir/visualize.R" "$base_dir/${strain_name}_scaffolds_final.fasta" "$best_ref_path" "$base_dir/${strain_name}_deNovo_compare.out.visual" > /dev/null 2>&1 || error_exit "Could not generate visual comparison of genomes!"
rm -f "$base_dir/${strain_name}_deNovo_compare.out" "$base_dir/${strain_name}_deNovo_compare.out.visual"

species_name=$(echo "$best_strain_info" | awk '{print $1, $2}')
new_header=">${species_name} ${strain_name} chromosome"
awk -v name="$new_header" '/^>/ {print ">" name " scaffold " ++i; next} {print}' "$base_dir/${strain_name}_scaffolds_final.fasta" > "$base_dir/temp.fasta" && mv "$base_dir/temp.fasta" "$base_dir/${strain_name}_scaffolds_final.fasta"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

quast_dir="$base_dir/quast_results"
mkdir -p "$quast_dir"
quast_dir_contigs="$quast_dir/contigs"
quast_dir_scaff="$quast_dir/scaffolds"
mkdir -p "$quast_dir_contigs"
mkdir -p "$quast_dir_scaff"

echo ""
echo "Assessing quality of assembly using QUAST..."
quast.py -r "$best_ref_path" --nanopore "$mod_reads/Corrected_nano_trimmed.fastq" -o "$quast_dir_contigs" --circos --no-read-stats --silent "$base_dir/${strain_name}_denovo_polished.fasta" > /dev/null 2>&1 || error_exit "Could not assess quality of contigs!"
quast.py -r "$best_ref_path" --nanopore "$mod_reads/Corrected_nano_trimmed.fastq" -o "$quast_dir_scaff" --circos --no-read-stats --silent --split-scaffolds "$base_dir/${strain_name}_scaffolds_final.fasta" > /dev/null 2>&1 || error_exit "Could not assess quality of scaffolds!"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

echo ""
echo "Annotating the genome..."

annot_dir="$base_dir/annotation"
mkdir -p "$annot_dir"
annot_dir_gbk="$annot_dir/gbk_files"
mkdir -p "$annot_dir_gbk"

all_ids=$(awk '$3 >= 98 {print $2}' "$ani_file" | grep -oP '(GCF|GCA)_\d+\.\d+')

echo "$all_ids" | grep "^GCF_" > "$annot_dir/gcf_list.txt"

echo "  -> Downloading GBK files of close genomes"

if [[ -s "$annot_dir/gcf_list.txt" ]]; then
    ncbi-genome-download "${parallel_cmd[@]}" --formats genbank --assembly-accessions "$annot_dir/gcf_list.txt" --output-folder "$annot_dir_gbk" --flat-output --section refseq bacteria > /dev/null 2>&1 || error_exit "Failed to download GenBank files!"
fi

echo "  -> Merging all GenBank files"
find "$annot_dir_gbk" -name "*.gbff.gz" -exec gunzip -c {} + > "$annot_dir/final_ref_proteins.gbff"
rm -rf "$annot_dir_gbk"
rm -f "$annot_dir/gcf_list.txt"

echo "  -> Annotating (finally!)"
strain_info_array=($best_strain_info)
bakta --db "$baktadb" --prefix "$strain_name" --output "$annot_dir/annotation_files" --genus "${strain_info_array[0]}" --species "${strain_info_array[1]}" --strain "$strain_name" --gram "$gram" --locus-tag "$locus_tag" --locus-tag-increment 10 --keep-contig-headers --proteins "$annot_dir/final_ref_proteins.gbff" --threads "$cores" "$base_dir/${strain_name}_scaffolds_final.fasta" > /dev/null 2>&1 || error_exit "Failed to annotate the assembled genome!"
# If Bioproject ID and locus tag have been registered, add the "--compliant" tag to the above command!

rm -f "$annot_dir/final_ref_proteins.gbff"

sed -n '/^Annotation:/,/^oriTs:/p' "$annot_dir/annotation_files/${strain_name}.txt" >> "$stats_file"
echo "" >> "$stats_file"
mv "$annot_dir/annotation_files" "$base_dir/annotation_files"
rm -rf "$annot_dir"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

echo ""
echo "Performing pangenome analysis..."

pang_dir="$base_dir/pangenome"
mkdir -p "$pang_dir"
gff_dir="$pang_dir/gff_collections"
mkdir -p "$gff_dir"

cp "$base_dir/annotation_files/${strain_name}.gff3" "$gff_dir/query_${strain_name}.gff3"
query_species=$(echo "$best_strain_info" | awk '{print $1"_"$2}')

ids_by_ani=$(awk '$3 >= 96 {print $2}' "$ani_file" | grep -oP '(GCF|GCA)_\d+\.\d+')
ids_by_species=$(awk -v query="$query_species" -F'\t' '$2 ~ "^"query {print $1}' "$lookup_file")
all_selected_ids=$(echo -e "${ids_by_ani}\n${ids_by_species}" | sort -u | grep -v '^$')
echo "$all_selected_ids" | grep "^GCF_" > "$pang_dir/gcf_list.txt"

if [[ -n "$type_strains" ]]; then
    printf '%s\n' "${ts_list[@]}" >> "$pang_dir/gcf_list.txt"
fi

echo "  -> Downloading GenBank files"

if [[ -s "$pang_dir/gcf_list.txt" ]]; then
    ncbi-genome-download "${parallel_cmd[@]}" --formats genbank --assembly-accessions "$pang_dir/gcf_list.txt" --output-folder "$gff_dir" --flat-output --section refseq bacteria > /dev/null 2>&1 || echo "WARNING: Some RefSeq GenBank files could not be downloaded."
fi

downloaded_count=$(find "$gff_dir" -maxdepth 1 -name "*.gbff.gz" | wc -l)
if [[ "$downloaded_count" -eq 0 ]]; then
    error_exit "No GenBank files were downloaded! Cannot proceed with pangenome analysis!"
fi

genomes_list="$pang_dir/genomes.list"
> "$genomes_list"

for gbff_path in "$gff_dir"/*.gbff.gz; do
    filename=$(basename "$gbff_path")
    acc=$(echo "$filename" | grep -oP '(GCF|GCA)_\d+\.\d+')
    org_name=$(awk -v id="$acc" -F'\t' '$1 == id {print $2}' "$lookup_file")

    if [[ -z "$org_name" ]]; then
        org_name="$acc"
    fi
    
    org_name_clean=$(echo "$org_name" | sed 's/ /_/g')
    echo -e "${org_name_clean}\t${gbff_path}" >> "$genomes_list"
done

echo -e "${query_species}_${strain_name}\t${gff_dir}/query_${strain_name}.gff3" >> "$genomes_list"

echo ""
echo "  -> List of genomes to include in pangenome has been written to:"
echo "  $genomes_list"
echo ""
echo "  Please review and edit the file, if necessary, in another terminal. We can wait for a bit!"
echo "  Common edits include removing redundant strains or fixing their names."
echo "  Press ENTER to continue, or Ctrl+C to abort."
echo ""
read -r -p "  Waiting for confirmation... " _dummy

echo ""

echo "  -> Running PPanGGOLin pipeline for closely-related genomes"
ppanggolin workflow --anno "$genomes_list" --output "$pang_dir/pangenome_unique" > /dev/null 2>&1 || error_exit "PPanGGOLin pipeline failed!"
ppanggolin fasta -p "$pang_dir/pangenome_unique/pangenome.h5" --output "$pang_dir/pangenome_unique/gene_seqs" --genes all > /dev/null 2>&1 || error_exit "Could not write gene sequences of pangenome!"
ppanggolin fasta -p "$pang_dir/pangenome_unique/pangenome.h5" --output "$pang_dir/pangenome_unique/protein_seqs" --proteins all > /dev/null 2>&1 || error_exit "Could not write protein sequences of pangenome!"

echo "  -> Analysing pangenome data"
python3 "$scripts_dir/Gene_presence_absence.py" -i "$pang_dir/pangenome_unique/matrix.csv" -o "$pang_dir" -g "${query_species}_${strain_name}" > /dev/null 2>&1 || error_exit "Failed to generate heatmap and upset plot of pangenome!"

echo "  -> Calculating number of unique and multi-copy genes"

unique_tsv="${pang_dir}/${query_species}_${strain_name}_unique.tsv"
if [[ -f "$unique_tsv" ]]; then
    unique_count=$(wc -l < "$unique_tsv")
else
    unique_count=0
fi

multi_tsv="${pang_dir}/${query_species}_${strain_name}_multicopy.tsv"
if [[ -f "$multi_tsv" ]]; then
    multi_count=$(wc -l < "$multi_tsv")
else
    multi_count=0
fi

{
    echo "Pangenome Analysis Results for ${strain_name}:"
    echo "Number of Unique Genes (Singletons): $unique_count"
    echo "Number of Multicopy Genes (Paralogs): $multi_count"
    echo ""
} >> "$stats_file"

rm -f "$pang_dir/gcf_list.txt"
rm -rf "$gff_dir"
rm -f "$pang_dir/pangenome_unique/gene_presence_absence.Rtab" "$pang_dir/pangenome_unique/genomes_statistics.tsv" "$pang_dir/pangenome_unique/mean_persistent_duplication.tsv" "$pang_dir/pangenome_unique/*.gexf" "$pang_dir/pangenome_unique/pangenomeGraph.json"
rm -rf "$pang_dir/pangenome_unique/partitions" "$pang_dir/pangenome_unique/proksee" "$pang_dir/pangenome_unique/table"

echo "  -> Generating pangenome synteny plots and dotplots"

syri_dir="$pang_dir/syri_plots"
mkdir -p "$syri_dir"
syri_plots_dir="$syri_dir/plots"
mkdir -p "$syri_plots_dir"

genomes=()
names=()

query_display_name="${query_species//_/ } ${strain_name}"
genomes+=("$base_dir/${strain_name}_scaffolds_final.fasta")
names+=("$query_display_name")

while IFS=$'\t ' read -r strain_info file_path; do
    [[ -z "$strain_info" ]] && continue
    
    if [[ "$file_path" == *query_${strain_name}.gff3 ]]; then
        continue
    fi

    gcf_id=$(echo "$file_path" | grep -oE '(GCF|GCA)_[0-9]+\.[0-9]+' || true)

    if [[ -z "$gcf_id" ]]; then
        continue
    fi

    shopt -s nullglob
    fna_files=( "${genome_dir}/"*"${gcf_id}"*.fna* )
    shopt -u nullglob

    if [[ ${#fna_files[@]} -eq 0 ]]; then
        echo "Warning: No FASTA file found for $gcf_id"
        continue
    fi

    found_file="${fna_files[0]}"

    if [[ "$found_file" == *.gz ]]; then
        decompressed_fna="${found_file%.gz}"
        if [[ ! -f "$decompressed_fna" ]]; then
            gunzip -c "$found_file" > "$decompressed_fna"
        fi
        fna_path="$decompressed_fna"
    else
        fna_path="$found_file"
    fi

    clean_name="${strain_info//_/ }"
    
    genomes+=("$fna_path")
    names+=("$clean_name")

done < "$genomes_list"

cd "$syri_dir" || error_exit "Could not access $syri_dir directory"

filtered_genomes=()

for (( i=0; i<${#genomes[@]}; i++ )); do
    orig_fasta="${genomes[$i]}"
    safe_name="${names[$i]// /_}"
    filtered_fasta="${syri_dir}/${safe_name}_filtered.fasta"
    awk '/^>/{if(n++)exit} {print}' "$orig_fasta" > "$filtered_fasta"
    filtered_genomes+=("$filtered_fasta")
done

cfg_file="base.cfg"
cat <<EOF > "$cfg_file"
legend:T
genlegcol:0
EOF

base_qry="${filtered_genomes[0]}"
base_qry_name="${names[0]}"
base_qry_prefix="${base_qry_name// /_}"

for (( i=1; i<${#filtered_genomes[@]}; i++ )); do
    
    ref="${filtered_genomes[$i]}"
    ref_name="${names[$i]}"
    ref_file_prefix="${ref_name// /_}"
    
    prefix="${ref_file_prefix}_vs_${base_qry_prefix}_pairwise"

    echo "  -> Pairwise comparison: $ref_name (Ref) vs $base_qry_name (Query)"
    echo "      - Checking sequence orientation..."

    nucmer --maxmatch -c 100 -p "${prefix}_check" "$ref" "$base_qry" > /dev/null 2>&1
    delta-filter -m "${prefix}_check.delta" > "${prefix}_check_filtered.delta" 2> /dev/null
    
    STRAND=$(show-coords -TH "${prefix}_check_filtered.delta" | awk '{ if ($3 < $4) {fwd += $5} else {rev += $5} } END { if (rev > fwd) print "REVERSE"; else print "FORWARD" }')
    
    curr_ref="$ref"
    
    if [ "$STRAND" == "REVERSE" ]; then
        echo "      - Reference is inverted relative to $strain_name! Reverse complementing Reference..."
        rc_ref="${curr_ref%.fasta}_rc.fasta"
        seqtk seq -r "$curr_ref" > "$rc_ref" 2> /dev/null
        curr_ref="$rc_ref"
    fi
    
    echo "      - Generating synteny plot..."
    nucmer --maxmatch -c 100 -p "$prefix" "$curr_ref" "$base_qry" > /dev/null 2>&1
    show-coords -THrd "${prefix}.delta" > "${prefix}.coords" 2> /dev/null
    syri -c "${prefix}.coords" -d "${prefix}.delta" -r "$curr_ref" -q "$base_qry" -F T --prefix "${prefix}_" > /dev/null 2>&1

    if [ ! -f "${prefix}_syri.out" ]; then
        echo "      - [ERROR] SyRI failed on $ref_name vs $base_qry_name."
        continue
    fi
    
    pair_genomes_file="${prefix}_genomes.txt"
    echo -e "#file\tname\ttags" > "$pair_genomes_file"
    echo -e "${curr_ref}\t${ref_name}\tlw:1.5;lc:#084a78" >> "$pair_genomes_file"
    echo -e "${base_qry}\t${base_qry_name}\tlw:1.5;lc:#084a78" >> "$pair_genomes_file"
    
    plotsr --sr "${prefix}_syri.out" -H 10 -f 20 --genomes "$pair_genomes_file" --cfg "$cfg_file" -o "${syri_plots_dir}/${prefix}.pdf" > /dev/null 2>&1     
    plotsr --sr "${prefix}_syri.out" --genomes "$pair_genomes_file" --cfg "$cfg_file" -o "${syri_plots_dir}/${prefix}.svg" > /dev/null 2>&1

    echo "      - Generating dot plot..."
    python3 "$scripts_dir/Dotplots_syri.py" -i "${prefix}.coords" -o "$syri_plots_dir" -s "$ref_name" -r "$base_qry_name"

    echo ""

done

echo "  -> Investigating functional distribution of pangenome genes across COG categories"

cog_dir="$pang_dir/cog_analysis"
mkdir -p "$cog_dir"
cog_counts_dir="$cog_dir/cog_counts"
mkdir -p "$cog_counts_dir"

all_strain_ids=""

while read -r strain_id filepath; do
    
    [ -z "$strain_id" ] && continue

    gcf=$(echo "$filepath" | grep -o 'GCF_[0-9]\+\.[0-9]\+' || true)

    if [ -z "$gcf" ]; then
        continue
    fi

    ncbi-genome-download --formats protein-fasta --assembly-accessions "$gcf" --output-folder "$cog_dir" --flat-output --section refseq bacteria > /dev/null 2>&1
    downloaded_gz=$(ls "$cog_dir"/"$gcf"*.faa.gz 2>/dev/null | head -n 1)

    if [ -n "$downloaded_gz" ] && [ -f "$downloaded_gz" ]; then
        gunzip -c "$downloaded_gz" > "$cog_dir/${strain_id}.faa"
    else
        continue
    fi

    mkdir -p "$cog_dir/${strain_id}_cog"
    COGclassifier -i "$cog_dir/${strain_id}.faa" -o "$cog_dir/${strain_id}_cog" > /dev/null 2>&1 || error_exit "Failed to cluster orthologues of ${strain_id}!"

    mv "${cog_dir}/${strain_id}_cog/cog_count.tsv" "$cog_counts_dir/${strain_id}_counts.tsv"
    rm -f "$cog_dir/${strain_id}.faa"

    all_strain_ids+="${all_strain_ids:+,}$strain_id"

done < "$genomes_list"

cp "$base_dir/annotation_files/${strain_name}.faa" "$cog_dir/${strain_name}.faa"
mkdir -p "$cog_dir/${query_species}_${strain_name}_cog"
COGclassifier -i "$cog_dir/${strain_name}.faa" -o "$cog_dir/${query_species}_${strain_name}_cog" > /dev/null 2>&1 || error_exit "Failed to cluster orthologues of ${query_species}_${strain_name}!"
mv "$cog_dir/${query_species}_${strain_name}_cog/cog_count.tsv" "$cog_counts_dir/${query_species}_${strain_name}_counts.tsv"
rm -f "$cog_dir/${strain_name}.faa"
rm -f "${cog_dir}"/*.faa.gz

mkdir -p "$cog_dir/pangenome_cog"
COGclassifier -i "$pang_dir/pangenome_unique/protein_seqs/all_protein_genes.faa" -o "$cog_dir/pangenome_cog" > /dev/null 2>&1 || error_exit "Failed to cluster orthologues of ${query_species}_${strain_name}!"

echo "  -> Plotting COG analysis results"
Rscript "$scripts_dir/Plot_cog.R" -c "$cog_counts_dir" -p "$cog_dir/pangenome_cog/cog_classify.tsv" -m "$pang_dir/pangenome_unique/matrix.csv" -o "$cog_dir" || error_exit "Failed to plot COG counts!"

echo "  -> Predicting metabolic capabilities"
config_file="$exec_annot_dir/config.yml"

cat <<EOF > "$config_file"
profile: $profile_dir
ko_list: $ko_list_path
hmmsearch: $hmmsearch_path
parallel: $parallel_path
cpu: $cores
EOF

"$exec_annot_dir/exec_annotation" -o "$pang_dir/pangenome_unique/protein_seqs/all_protein_genes_kofam_out.txt" --format=mapper-one-line "$pang_dir/pangenome_unique/protein_seqs/all_protein_genes.faa" > /dev/null 2>&1  || error_exit "Failed to assign KEGG orthology numbers!"
python3 "$scripts_dir/Process_kofam_output.py" -i "$pang_dir/pangenome_unique/protein_seqs/all_protein_genes_kofam_out.txt" -o "$pang_dir/pangenome_unique/protein_seqs" || error_exit "Failed to process KofamScan output!"
give_completeness --input "$pang_dir/pangenome_unique/protein_seqs/Strain_KO_all.txt" -o "$pang_dir/pangenome_unique/protein_seqs" -r all_proteins_pangenome -m > /dev/null 2>&1 || error_exit "Failed to assess KEGG module completeness!"
Rscript "$scripts_dir/Plot_kegg_modules.R" -m "$pang_dir/pangenome_unique/matrix.csv" -k "$pang_dir/pangenome_unique/protein_seqs/all_proteins_pangenome_contigs.tsv" -c "$pang_dir/pangenome_unique/protein_seqs/all_proteins_pangenome_pathways.tsv" -o "$pang_dir" || error_exit "Failed to generate heatmap of KEGG module completeness!"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

echo ""
echo "Inferring phylogenetic relations...."

phylo_dir="$base_dir/phylogeny"
mkdir -p "$phylo_dir"
gff_dir_phylo="$phylo_dir/gff_collections"
mkdir -p "$gff_dir_phylo"

cp "$base_dir/annotation_files/${strain_name}.gff3" "$gff_dir_phylo/query_${strain_name}.gff3"

IFS=';' read -ra taxa_list <<< "$strain_taxa"
taxa_count="${#taxa_list[@]}"
total_ani_lines=$(wc -l < "$ani_file")

echo "  -> Selecting genomes for phylogenetic tree construction"

query_species_space=$(echo "$query_species" | tr '_' ' ')

selected_from_ani=$(
  awk -v q_sp="$query_species_space" -v taxa="$strain_taxa" '
    BEGIN {
      split(taxa, t, ";")
      for (i in t) {
          limits[t[i]] = 5
      }
      limits[q_sp] = -1
    }
    NR == FNR {
      gcf = $1
      str = $0
      sub(/^[^ \t]+[ \t]+/, "", str)
      gsub(/_/, " ", str)
      split(str, arr, " ")
      sp = arr[1] " " arr[2]
      gcf_sp[gcf] = sp
      next
    }
    {
      gcf = $1
      if (gcf in gcf_sp) {
        sp = gcf_sp[gcf]
        if (sp in limits) {
          if (limits[sp] == -1) {
            if (!seen[gcf]++) print gcf
          }
          else if (limits[sp] > 0) {
            if (!seen[gcf]++) {
              limits[sp]--
              print gcf
            }
          }
        }
      }
    }
  ' "$lookup_file" <(sort -k3,3nr "$ani_file" | grep -oP '(GCF|GCA)_\d+\.\d+')
)

all_selected_ids="$selected_from_ani"
all_selected_ids+=$'\n'$(printf '%s\n' "${og_list[@]}" "${ts_list[@]}")
all_selected_ids=$(echo "$all_selected_ids" | grep -v '^$' | sort -u)

if [[ -z "$all_selected_ids" ]]; then
    echo "ERROR: No accessions found for phylogeny."
    exit 1
fi

echo "  -> Downloading GenBank files"

accession_list_file="$phylo_dir/gcf_phylo_list.txt"
echo "$all_selected_ids" > "$accession_list_file"

if [[ -s "$accession_list_file" ]]; then
    ncbi-genome-download "${parallel_cmd[@]}" --formats genbank --assembly-accessions "$accession_list_file" --output-folder "$gff_dir_phylo" --flat-output --section refseq bacteria > /dev/null 2>&1 || echo "WARNING: Some RefSeq files failed."
fi

downloaded_count=$(find "$gff_dir_phylo" -maxdepth 1 -name "*.gbff.gz" | wc -l)
if [[ "$downloaded_count" -eq 0 ]]; then
    echo "No GenBank files were downloaded!"
    exit 1
fi

genomes_list_phylo="$phylo_dir/genomes_phylogeny.list"
> "$genomes_list_phylo"

for gbff_path in "$gff_dir_phylo"/*.gbff.gz; do
    [[ -e "$gbff_path" ]] || continue
    access=$(basename "$gbff_path" | grep -oP '(GCF|GCA)_\d+\.\d+')
    org_name=$(awk -v id="$access" -F'\t' '$1 == id {print $2}' "$lookup_file")
    
    [[ -z "$org_name" ]] && org_name="$access"
    org_name_clean=$(echo "$org_name" | sed 's/ /_/g; s/;//g')
    
    echo -e "${org_name_clean}\t$(readlink -f "$gbff_path")" >> "$genomes_list_phylo"
done

echo -e "${query_species}_${strain_name}\t${gff_dir_phylo}/query_${strain_name}.gff3" >> "$genomes_list_phylo"

echo ""
echo "  -> List of genomes for phylogenic analysis created at:"
echo "     $genomes_list_phylo"
echo ""
echo "  Please review and edit the file if necessary in another terminal. We can wait for a bit!"
echo "  Common edits include removing redundant strains or fixing their names."
echo "  Press ENTER to continue, or Ctrl+C to abort."
echo ""
read -r -p "  Waiting for confirmation... " _dummy
echo ""

echo "  -> Running PPanGGOLin pipeline for finding core genes"

parallel_ppang_cmd=()
if [ "$cores" -gt 8 ]; then
    parallel_ppang_cmd=(--cpu 8)
fi

ppanggolin workflow --anno "$genomes_list_phylo" --output "$phylo_dir/pangenome_phylo" "${parallel_ppang_cmd[@]}" > /dev/null 2>&1 || error_exit "PPanGGOLin pipeline failed!"

echo "  -> Performing multiple sequence alignment"
ppanggolin msa -p "$phylo_dir/pangenome_phylo/pangenome.h5" -o "$phylo_dir/pangenome_phylo/alignments" --partition core --source protein --phylo --cpu "$cores" > /dev/null 2>&1 || error_exit "Failed to align protein sequences!"

{
    echo "Phylogenetic inference:"
    echo "Number of organisms used = $(wc -l < "${genomes_list_phylo}")"
    echo "Number of core proteins used = $(find "${phylo_dir}/pangenome_phylo/alignments/msa_core_protein" -maxdepth 1 -type f | wc -l)"
    echo ""
} >> "$stats_file"

rm -r "$accession_list_file"

echo "  -> Constructing phylogenetic tree"

matched_names=()
for id in "${og_list[@]}"; do
    name=$(grep -m 1 "$id" "$genomes_list_phylo" | awk '{print $1}')
    if [[ -n "$name" ]]; then
        matched_names+=("$name")
    fi
done
outgroups_strains=$(IFS=','; echo "${matched_names[*]}")

iqtree -s "$phylo_dir/pangenome_phylo/alignments/core_genome_alignment.aln" -o "$outgroups_strains" --seqtype AA -m MFP+MERGE -B 1000 -T "$cores" > /dev/null 2>&1 || error_exit "Failed to construct phylogenetic tree!"
mv "$phylo_dir/pangenome_phylo/alignments/core_genome_alignment.aln.treefile" "${phylo_dir}/${strain_name}_phylo.treefile"

echo ""
echo "  To include dDDH (Digital DNA-DNA Hybridization) values in the tree, "
echo "  please run GGDC (Genome-to-Genome Distance Calculator) using your query"
echo "  and the selected reference genomes."
echo ""
echo "  You can use the GGDC web service (https://ggdc.dsmz.de/)."
echo "  Download the results as a CSV file."
echo ""

ddh_results_path=""
while true; do
    read -r -p "  Enter the full path to your GGDC result CSV file: " ddh_results_path
    ddh_results_path="${ddh_results_path/#\~/$HOME}"

    if [[ -f "$ddh_results_path" ]]; then
        echo "  -> File found. Proceeding to visualization..."
        break
    else
        echo "  ERROR: File '$ddh_results_path' not found. Please check the path and try again."
    fi
done

echo "  -> Visualising phylogenetic tree"
Rscript "$scripts_dir/Plot_tree.R" -t "${phylo_dir}/${strain_name}_phylo.treefile" -g "$genomes_list_phylo" -a "$ani_file" -d "$ddh_results_path" -q "${query_species}_${strain_name}" -o "$phylo_dir" > /dev/null 2>&1 || error_exit "Failed to visualise phylogenetic tree!"

rm -f "$phylo_dir/pangenome_phylo/gene_presence_absence.Rtab" "$phylo_dir/pangenome_phylo/genomes_statistics.tsv" "$phylo_dir/pangenome_phylo/mean_persistent_duplication.tsv" "$phylo_dir/pangenome_phylo/"*.gexf "$phylo_dir/pangenome_phylo/pangenomeGraph.json"
rm -rf "$phylo_dir/pangenome_phylo/partitions" "$phylo_dir/pangenome_phylo/proksee" "$phylo_dir/pangenome_phylo/table" "$gff_dir_phylo"

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

echo ""
echo "##########################################################################"
echo "To 'G' or not to 'C', that is the question.....no more!" 
echo "Pipeline finished!"
echo "##########################################################################"
echo ""

##----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
