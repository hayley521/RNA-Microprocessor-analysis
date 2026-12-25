# Acute depletion resolves shared and separable RNA regulatory functions of DGCR8 and DROSHA beyond canonical miRNA biogenesis

Code used to process and analyze the sequencing datasets associated with this
study. The repository is organized by assay and target so that each deposited
GEO dataset can be traced to its processing and analysis code.

## Repository layout

- `original_scripts/bulk_RNAseq/`: paired-end RNA-seq preprocessing, alignment,
  gene quantification, and rMATS alternative-splicing workflows.
- `original_scripts/small_RNAseq/`: small-RNA preprocessing commands and R notebooks.
- `original_scripts/GROseq/`: GRO-seq preprocessing, rRNA depletion, alignment,
  browser-track generation, and pausing analysis.
- `analysis/`: time-course small-RNA group quantification, spike-in normalization,
  GRO gene-body counting, differential-expression analysis, and annotated exports.
- `config/`: sample mappings, adapters, and named spike-in controls.
- `references/`: small-RNA reference FASTAs and checksums.
- `scripts/`: processed-data export entry points.

## Datasets and analysis

The repository covers newly generated bulk RNA-seq, small RNA-seq, and GRO-seq
experiments for DROSHA, DGCR8, DICER1, and matched controls.

Mature miRNAs with identical full sequences are quantified as one group, retaining
all names. Small ncRNA references are grouped by gene ID, identical sequence, or
same-strand/same-biotype near-coextensive coordinates with sequence containment.
Each mapped read contributes a total weight of one across its distinct groups.
Fractional counts and the rounded integer counts used by DESeq2 are both exported.

Spike-in controls are specified by name in `config/spikein_controls.tsv`: cel-miR-54-3p
for DGCR8; cel-miR-54-3p and cel-miR-55-3p for DROSHA; and cel-miR-39-3p and
cel-miR-54-3p for DICER1. For DGCR8, the size factor is the cel-miR-54-3p count
divided by its geometric mean across samples. DROSHA and DICER1 use DESeq2 size
factors estimated from their named controls.

GRO gene expression is quantified from single-end 5-prime tags over GENCODE M25
primary-chromosome gene bodies using `featureCounts -F SAF -s 0 --primary --read2pos 5`.
Multi-mapping and ambiguously overlapping alignments are excluded by default.

Time-course differential expression is modeled separately for each target using
`~ time`, with each time point compared with its own 0 h control. Genes or groups
with mean raw count greater than 1 enter the model; spike-in controls are retained
for normalization and excluded from biological hypothesis testing. DESeq2 Wald
tests, BH adjustment, and independent filtering are used. Full statistics and NA
values are retained. SnoRNA/scaRNA tables are extracted from the small-RNA results
and retain the adjustment across the eligible non-spike small-RNA groups; BH is
not recalculated within the extracted table.

## Reuse

Edit the FASTQ or BAM paths in the sample manifests for another installation.
Paths beginning with `/home/` or `/wanglab1/` are site-specific. Sample-to-condition
mappings are also documented by the GEO metadata.

```bash
bash analysis/run_small_rna.sh SMALL_RNA_RESULTS config/smallRNA_samples.tsv

python analysis/count_gro.py --gtf /path/to/gencode.vM25.annotation.gtf \
  --samples config/GRO_samples.tsv --output-root GRO_RESULTS
Rscript analysis/differential_expression.R gro GRO_RESULTS GRO_RESULTS

python scripts/export_small_gro_processed.py --small-root SMALL_RNA_RESULTS \
  --gro-root GRO_RESULTS --output PROCESSED_TABLES
```

Executables can be set with `PYTHON_BIN`, `RSCRIPT_BIN`, `BOWTIE_BIN`,
`BOWTIE_BUILD_BIN`, and `CUTADAPT_BIN`. The grouped-reference membership,
count matrices, size factors, full differential results, and unique-group-only
sensitivity results are saved with the analysis outputs.

Jupyter notebooks are distributed without executed outputs. Raw reads and
sample count matrices are not committed to the repository.

## References and main software

- Organism: *Mus musculus*
- Genome assembly: GRCm38/mm10
- Gene annotation: GENCODE vM25
- Main command-line tools: Trim Galore, Cutadapt, STAR, Bowtie/Bowtie2, SAMtools,
  featureCounts, rMATS, and HOMER
- Python: standard library and pandas
- Main R packages: DESeq2, tidyverse, EnhancedVolcano, clusterProfiler, DOSE,
  org.Mm.eg.db, enrichplot, stringr, and repr

## Data and code availability

Sequencing data: NCBI Gene Expression Omnibus, accession numbers pending.

Code archive DOI: pending.
