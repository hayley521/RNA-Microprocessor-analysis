# Acute depletion resolves shared and separable RNA regulatory functions of DGCR8 and DROSHA beyond canonical miRNA biogenesis

Analysis code for the associated mouse bulk RNA-seq, small RNA-seq and GRO-seq datasets.

## Current analysis

`analysis/` contains the grouped small-RNA quantification and M25 GRO-seq analysis used for the final time-course results. `config/` records sample mappings and named spike-in controls; `references/` contains the exact small-RNA reference FASTAs and their checksums.

| Dataset | Current processing |
|---|---|
| DGCR8 small RNA-seq | Sequence/annotation-group counts; cel-miR-54-3p only for normalization |
| DROSHA small RNA-seq | Same grouped counting; cel-miR-54-3p and cel-miR-55-3p |
| DICER1 small RNA-seq | Same grouped counting; cel-miR-39-3p and cel-miR-54-3p |
| DGCR8/DROSHA GRO-seq | GENCODE M25 primary-chromosome gene-body counts from single-end 5-prime tags; six full DESeq2 comparisons |

The original bulk RNA-seq preprocessing and rMATS workflows remain in `original_scripts/bulk_RNAseq/`. The other `original_scripts/` files preserve the historical workflows. In particular, the small-RNA notebooks and HOMER gene counts in that directory describe the earlier analysis and are not the entry points for the current grouped small-RNA and GRO gene-expression results. Historical GRO browser-track and pausing commands remain available there.

`scripts/export_bulk_processed.py` retains the bulk RNA-seq GEO export. `scripts/export_small_gro_processed.py` now forwards to `analysis/export_processed_tables.py` for the current grouped small-RNA and M25 GRO outputs. The original small-RNA/GRO exporter is preserved in `original_scripts/exports/export_small_gro_processed_v1_0.py`. The current exporter does not recompute P values, adjust selected rows, or alter missing values.

## Small RNA-seq

Requirements: Python 3, Bowtie 1, Cutadapt, R with DESeq2, and Python pandas for the final annotated export. The original reference sequences are included; `references/reference_manifest.json` records their SHA256 checksums. Edit the FASTQ paths in `config/smallRNA_samples.tsv` for another installation, retaining the sample-to-group/time/replicate mapping and the recorded adapter sequence for each sample.

```bash
bash analysis/run_small_rna.sh /path/to/new_smallRNA_results config/smallRNA_samples.tsv
```

Executables default to `python`, `Rscript`, `bowtie`, `bowtie-build` and `cutadapt` on PATH. They can be set with `PYTHON_BIN`, `RSCRIPT_BIN`, `BOWTIE_BIN`, `BOWTIE_BUILD_BIN` and `CUTADAPT_BIN`. Counts run with eight sample workers, two trimming threads per sample, and one Bowtie thread per sample to preserve read-block output ordering.

The steps can also be run separately:

```bash
python analysis/build_reference_groups.py --output-root RESULTS \
  --mature-reference references/mature_mmu_spike_UT.fa \
  --small-reference references/Mus_musculus.GRCm38.small.ncRNA.fa
# Copy the reviewed sample manifest to RESULTS/00_metadata/smallRNA_samples.tsv.
python analysis/quantify_small_rna.py --root RESULTS
Rscript analysis/differential_expression.R small RESULTS RESULTS
python analysis/export_processed_tables.py --small-root RESULTS --output EXPORT
```

Mature references with identical full sequences form one quantitative group, with all names retained. Small ncRNA references are grouped by a shared gene ID, identical full reference sequence, or the same chromosome/strand/biotype with at least 90% overlap of the shorter genomic interval plus exact sequence containment. These rules do not merge records solely because their gene symbols match. Group membership, sequences and the grouping reasons are exported with the reference.

Cutadapt uses the per-sample adapter, Q20 trimming, minimum adapter overlap 3, error rate 0.1 and minimum retained length 15 nt. Bowtie uses `-a --best --strata -n 1 --seed 0`; the original Bowtie seed-alignment settings are retained. A read's best reference hits are reduced to distinct quantitative groups and contribute a total weight of one, split equally between those groups. Multiple reference annotations belonging to one group do not multiply that group's read support. Unique-group-only counts and differential results are also exported as a sensitivity analysis.

Fractional counts are retained. For DESeq2, these are rounded using R's `round()` to form the integer count matrix; integer counts and their normalized values are exported separately. Within each target, raw mean count greater than 1 is the prefilter, with normalization controls retained. The model is `~ time`; the original replicate labels are retained as sample metadata. Each time is contrasted with that target's own 0 h. DICER1 includes its original 1 h and 2 h samples in the model, in addition to the later time points.

For G, the size factor is the cel-miR-54-3p integer count divided by its geometric mean across the 12 G samples. For R and I, DESeq2 estimates size factors from the named controls in `config/spikein_controls.tsv`. Biological features are normalized using those factors, and each contrast is fitted under the corresponding normalization scheme. Spike-ins are excluded from the biological hypothesis-testing set. Small ncRNA testing uses all retained non-spike ncRNA groups; the snoRNA/scaRNA tables are subsets of those results, with no second BH adjustment within the subset.

## GRO-seq

The reference assembly is GRCm38/mm10 and the annotation is GENCODE M25. Supply the M25 GTF and update the BAM paths in `config/GRO_samples.tsv`. The workflow uses gene bodies, including introns, on chr1-19, chrX, chrY and chrM; gene IDs, names, biotypes and coordinates come from the same GTF.

```bash
python analysis/count_gro.py --gtf /path/to/gencode.vM25.annotation.gtf \
  --samples config/GRO_samples.tsv --output-root GRO_RESULTS --threads 8
Rscript analysis/differential_expression.R gro GRO_RESULTS GRO_RESULTS
python analysis/export_processed_tables.py --gro-root GRO_RESULTS --output GRO_EXPORT
```

The executed counting options are `featureCounts -F SAF -s 0 --primary --read2pos 5`, without `-M` or `-O`: single-end 5-prime tags, unstranded gene-body assignment, default exclusion of multi-mapping and ambiguously overlapping alignments, and no additional deduplication. The generated SAF, complete command and annotation checksum are saved. The count stage expects a fresh output directory and refuses to overwrite an existing count matrix.

DESeq2 models G and R separately with `~ time`; size factors come from the retained gene counts. The six contrasts are 4, 8 and 12 h versus the matching 0 h. All annotated genes remain in the full exported table, including genes excluded before model fitting. Those rows retain missing statistics and are marked `not_tested_low_counts`.

## Statistics and result tables

DESeq2 Wald-test results are retained without recalculating BH on a selected list of significant genes. Default DESeq2 independent filtering is enabled with `alpha=0.05`. A P value with missing padj is distinguished from prefilter exclusion; NA is never replaced by zero or one. Each contrast has full, nominal-P-selected and FDR-selected files. The exported selectors are P < 0.05 or padj < 0.05, respectively, together with |log2 fold change| > 0.5; use the selector stated for the corresponding manuscript analysis. Fold changes are the DESeq2 model estimates.

Where RNA classes or selected gene sets are reported, use the stated annotation and gene ID, and retain the statistics from the complete source contrast. Subset tables retain the original contrast's adjustment scope.

The current export includes annotated count matrices, size factors, grouped-reference membership, snoRNA/scaRNA subsets, and all time-point differential results in combined tables. No biological raw reads or sample count matrices are committed here.

## Versions and availability

`v1.0.0` preserves the original release. `v1.1.0` supplies the current grouped quantification, cel-54-only G normalization and M25 GRO gene-expression workflow. The manuscript should cite the fixed release corresponding to the final results.

GEO accession numbers and an archived code DOI can be added when available. A GitHub release URL is a versioned code link and is not itself an archived DOI.
