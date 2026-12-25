# Validation of v1.1.0

The current analysis entry points were checked against the completed final analysis before release.

- Rebuilt both grouped references from the bundled FASTAs. All ten FASTA/membership/sequence-map/grouping-reason files matched the executed analysis byte for byte: 1,966 mature groups and 5,684 small-ncRNA groups.
- Ran trimming and both Bowtie/group-allocation steps on 10,000 real input reads. The total fractional count equalled the mapped-read count in each assay.
- Refitted the models from the existing complete count matrices with the final named controls. Size factors, normalized matrices, all 34 small-RNA contrasts (129,948 feature/contrast rows), and all six GRO contrasts (332,406 gene/contrast rows) matched the final results, including missing-value patterns. Numeric comparisons used relative tolerance 1e-8; significance and prefilter flags were also checked for the small-RNA contrasts.
- Generated the GRO metadata and SAF from the original M25 GTF on the BAM/reference server and checked that both files matched the executed analysis byte for byte.
- Exercised the current export entry point against the refitted outputs. Exported full result tables retain annotation-group membership, all time contrasts and NA values.

Python syntax, command-line help, shell syntax and Git whitespace checks were also run. The historical scripts and v1.0.0 remain available. This release validation did not re-align the complete raw sequencing dataset or modify existing analysis results.
