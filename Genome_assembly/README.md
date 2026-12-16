## Software packages to download and install

1. FastP v1.2.0 (https://github.com/OpenGene/fastp)
2. Ratatosk v0.9.0 (https://github.com/DecodeGenetics/Ratatosk)
3. Jellyfish v2.3.1 (https://github.com/gmarcais/jellyfish)
4. Flye v2.9.6-b1802 (https://github.com/mikolmogorov/Flye)
5. Bowtie2 v2.4.4 (https://sourceforge.net/projects/bowtie-bio/files/bowtie2/)
6. Polypolish v0.6.1 (https://github.com/rrwick/Polypolish/wiki)
7. Samtools v1.21 (https://github.com/samtools/samtools)
8. Entrez Direct (https://www.ncbi.nlm.nih.gov/books/NBK179288/)
9. ncbi-genome-download v0.3.3 (https://github.com/kblin/ncbi-genome-download)
10. FastANI v1.34 (https://github.com/ParBLiSS/FastANI)
11. MeDuSa v1.3 (https://github.com/combogenomics/medusa)
12. Dnaapler v1.3.0 (https://github.com/gbouras13/dnaapler)
13. Quast v5.3.0 (https://github.com/ablab/quast)
14. Bakta v1.12.0 (https://github.com/oschwengers/bakta)
15. PPanGGOLiN v2.2.6 (https://ppanggolin.readthedocs.io/en/latest/)
16. MUMmer v4.0.1 (https://github.com/mummer4/mummer)
17. COGclassifier v1.2.0 (https://github.com/moshi4/COGclassifier)
18. KofamScan v1.3.0 (https://github.com/takaram/kofam_scan)
19. kegg-pathways-completeness tool v1.4.3 (https://github.com/EBI-Metagenomics/kegg-pathways-completeness-tool)
20. IQ-Tree v3.0.1 (https://iqtree.github.io/)
21. Syri v1.7.1 (https://github.com/schneebergerlab/syri)
22. Plotsr v1.1.5 (https://github.com/schneebergerlab/plotsr)
23. Seqtk v1.5-r133 (https://github.com/lh3/seqtk)

### Python modules required
argparse, concurrent.futures, biopython, numpy, bionumpy, re, pandas, matplotlib, seaborn, tempfile, gzip, os, plotly, scipy, kaleido, collections, upsetplot, warnings, sys, types

### R packages required
genoPlotR, ggtree, optparse, dplyr, stringr, ggnewscale, ape, ggplot2, tidyr, readr, patchwork

### Note during software installation
The dependencies of some of the packages mentioned above may clash when installing in the same Conda environment. In such cases, create a new environment, and install the package in it. Then write a wrapper script that connects your current working environment to the new environment.
For example, your current working Conda environment is `/opt/anaconda3/envs/genome`, and you wish to install PPanGGOLiN in a new environment. Run the following commands from the `base` environment:

```bash
conda create -n ppanggo -c conda-forge -c bioconda ppanggolin
conda activate ppanggo
ppanggolin --version
conda deactivate
conda activate genome

echo '#!/bin/bash
/opt/anaconda3/bin/conda run --prefix /opt/anaconda3/envs/ppanggo --no-capture-output ppanggolin "$@"' > $CONDA_PREFIX/bin/ppanggolin

chmod +x $CONDA_PREFIX/bin/ppanggolin
ppanggolin --version
```

## Instructions

- Keep all the scripts in a single directory.
- __*Genome_assembly.sh*__ is the main bash script that calls all the other Python and R codes provided here.
- Open __*Genome_assembly.sh*__ and change the "Input files" section. Give the paths to your input files.
- Run the following commands from the terminal (in your current working Conda environment):
```bash
dos2unix ../Genome_assembly.sh
bash ../Genome_assembly.sh
```
(Replace ".." with the path to the directory containing all the scripts.)
