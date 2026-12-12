# nf-core/abotyper: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.1.0dev - [unreleased]

### `Added`

- Read-level typing (`abotyper-readtyper`, module `ABOTYPERCORE_READTYPER`) on every sample: the ISBT allele pair that best explains all reads, with likelihood margin, allele balance, foreign and chimeric reads, and a consensus per haplotype. It is the primary call; the per-position caller (Clair3 + BAM pileup) is the second line of evidence, and a disagreement sends the sample to REVIEW.
- `--clair3_mode always|review|off`: which samples also get the per-position caller (`review`: only samples the read-level typer does not PASS).
- `--filter_reads` (`--min_read_length`, `--min_read_quality`): optional read filter before alignment, with the nf-core `chopper` module.
- Samplesheet column `expected`: the genotype a positive control must type as.
- Per-sample read-level files in `per_sample_processing/<sample>/read_typing/`; run-level `ABO_novel_variants.tsv` and `ABO_readtyping_mqc.tsv` (MultiQC); evidence columns `PrimaryMethod`, `MethodAgreement`, `Margin`, `AlleleBalance` and `PositionQC`; possible contamination sources named from the other samples of the run.
- `PREPARE_REFERENCE` (local module): removes Windows line endings (CR) from the reference FASTA and the Clair3 region BED, and indexes the cleaned FASTA with `samtools faidx`. A reference with CRLF line endings, for example from a Git for Windows checkout with `core.autocrlf=true`, made the bundled `.fai` point at the wrong offsets, and Clair3 crashed in a random subset of samples. The run log warns when CR characters were removed. A gzipped FASTA is also accepted.
- A warning when Clair3 produces no VCF for 10% or more of the samples sent to it: those samples are typed from the BAM pileup alone and sent to REVIEW, and failures in that many samples usually share one cause. (The run still stops when Clair3 fails for every sample.)
- `.gitattributes`: text files are checked out with LF line endings on every platform.

### `Changed`

- nf-core modules updated to their current versions (metadata and test files only; no module code changed), and
  the `utils_nfcore_pipeline` and `utils_nfschema_plugin` subworkflows updated. These need nf-schema 3.0.0, so the
  pipeline now requires Nextflow `>=26.04.0` (was `>=25.10.4`); CI tests `26.04.0` and `latest-everything`.
- abotyper-core 0.5.1 in the `abotypercore/*` modules: ISBT allele table release 22, and per-position calls for O
  alleles that carry the B-defining changes. Until its Bioconda build is out, the modules install it from PyPI on top
  of the same conda-forge packages the Bioconda build uses, in Seqera Containers images built with
  `nf-core modules containers create`.
- Container configuration files regenerated with `nf-core pipelines lint`: `PREPARE_REFERENCE` takes its container
  and conda environment from its module.

### `Dependencies`

| Tool      | Old version | New version |
| --------- | ----------- | ----------- |
| Nextflow  | `>=25.10.4` | `>=26.04.0` |
| nf-schema | 2.7.3       | 3.0.0       |
| abotyper-core | 0.4.1 | 0.5.1 |

### `Removed`

- `--abo_reference_fai`: the index is now built from the reference FASTA in each run, so it always matches it.

### `Fixed`

- Clair3's calls are used for samples close to the reference: Clair3 writes no gVCF when it stops early (no candidate for its full-alignment step, for example A1/A1 or homozygous O.01.01), and these samples were typed from the BAM pileup alone. `ABOTYPERCORE_CLAIR2METRICS` now reads Clair3's VCF when there is no gVCF, and the run-time warnings and the "Clair3 failed for every sample" check look for the VCF.
- The AWS full-test launch config loads `nf-schema` next to `nf-slack`, so the plugin version is no longer dropped (nf-core/tools#4487) ([#86](https://github.com/nf-core/abotyper/pull/86)).

## v1.0.0 - [2026-11-30]

Initial release of nf-core/abotyper, created with the [nf-core](https://nf-co.re/) template.

The pipeline types the ABO blood group from Oxford Nanopore long-read amplicons of the ABO gene (exons 2–7, aligned to the RefSeqGene record NG_006669.2 / LRG_792), as described in Mobegi et al. 2025, IJMS 26(12):5443. Reads are checked with NanoPlot, aligned with minimap2 and called with Clair3, with an independent BAM pileup as a second line of evidence. The typing steps come from the [abotyper-core](https://github.com/fmobegi/abotyper-core) package. Positions, thresholds and allele associations come from a variant panel aligned to the [ISBT ABO allele table](https://blooddatabase.isbtweb.org/system/ABO), so new variants are added by editing the panel and not the code.

**Research use only.** The pipeline has not been validated for clinical diagnosis; see [docs/intended_use.md](docs/intended_use.md).

### `Added`

- The Python typing steps are the [abotyper-core](https://github.com/fmobegi/abotyper-core) package (0.4.1), released on its own to PyPI and Bioconda with its own tests (including golden-output tests on the pipeline's test samples), CLI and CI. The `abotypercore/*` local modules install it from Bioconda, use Seqera Containers (Wave) images built from that conda environment with `nf-core modules containers create`, call its `abotyper-*` commands and report the `abotyper-core` version. The package has one version for all its steps, which `ABO_run_qc.txt` and the About sheet report as `abotyper-core: <version>`; the pipeline test leaves that line out of its snapshot, so a new package release does not change the snapshot. Standalone tools (`abotyper-rename-samples`, `abotyper-calibrate-panel`) come with the package.
- Variant panel v2.3.0, bundled with abotyper-core and versioned with it (`--abo_panel` overrides it), checked against ISBT ABO allele table v9: every DNA change inside the exon 2–7 amplicon is a panel marker (135 markers; the 82 rare ones are marked `report: detected` and only get columns when a sample carries them), except the silent c.930G>A. abotyper-core's `abo_isbt_v9_coverage.tsv` lists every ISBT change and where it is handled.
- Two lines of evidence for every panel position: Clair3, restricted to the ABO exon 2–7 region (`--abo_clair3_region_bed`), and a BAM pileup (nf-core `samtools/mpileup`, `-a -B -d 0 -Q 7 -q 1`), combined and compared by `ABOTYPERCORE_PILEUP2METRICS`. Clair3 is the primary line, the pileup fills positions Clair3 had no evidence for, and a per-position concordance table and an evidence status file are written for every sample. The pipeline warns at run time when Clair3 produces no gVCF for a sample.
- Clair3 model choice: `--clair3_model_url` downloads a model, else `--clair3_model_path` uses a local model folder, else the model bundled with Clair3 is used (`--clair3_model`, default `r1041_e82_400bps_sup_v500`, one of the ONT models bundled with Clair3).
- ISBT-style allele names (for example `ABO*A1.01/ABO*O.01.01`), decided per haplotype when the Clair3 phasing is clean, with A1/A2, Ael and O subtype rules that follow the ISBT definitions.
- Result tables: `ABO_result.xlsx` (`Typing`, `Variants` and `About` sheets), `ABO_result.txt`, `final_export.csv` for laboratory information systems, a run-level `ABO_run_qc.txt` and an `ABO_evidence_summary_mqc.tsv` table in the MultiQC report.
- QC and review flags: depth check per sample, low-read A1 calls, A2 evidence gaps, disagreement between Clair3 and the BAM pileup at primary markers, positions that rest on the pileup alone, likely amplicon dropout, and disagreeing replicates of the same sample.
- Samplesheet columns `control` (`negative` or `positive`) and `barcode`. A negative control with no reads passes QC and one with reads above `--min-depth` is flagged as possible contamination; a positive control needs normal depth. Without a `barcode` value, a sample name ending in `_barcode<digits>` is split into name and barcode.
- `-profile conda,conda_lock` installs the exact package builds of the modules from conda `@EXPLICIT` lock files (`assets/conda-lock/`, `conf/conda_lock_explicit_{amd64,arm64}.config`). The pixi locks referenced by the configs nf-core tools generates cannot be read by `conda create --file`; see [Conda](docs/usage.md#conda).
- Intended-use statement ([docs/intended_use.md](docs/intended_use.md)), linked from the README and written into every output.
- nf-test suite for the pipeline and its local modules, subworkflows and functions, with small fixtures in nf-core/test-datasets (branch `abotyper`, `abotyper/fixtures/`) and `tests/run_nf_tests.sh` for running them on Linux.

### `Dependencies`

| Tool              | Version / source                                                                   |
| ----------------- | ---------------------------------------------------------------------------------- |
| Nextflow          | `>=25.10.4`                                                                        |
| Clair3            | 2.0.5 (Bioconda, with its bundled PyTorch models), via the nf-core `clair3` module |
| samtools / htslib | 1.25 (alignment statistics, coverage and `samtools/mpileup`)                       |
| bcftools          | 1.25 (normalisation and panel-filtered calls)                                      |
| NanoPlot          | 1.48.0 (read QC)                                                                   |
| MultiQC           | 1.35                                                                               |
| minimap2          | 2.30, via the nf-core `minimap2/align` module                                      |
| abotyper-core     | 0.4.1 (Bioconda, Seqera Containers); the `abotypercore/*` typing modules           |

### `Known gaps / not yet done`

- Only Oxford Nanopore reads are supported (`--minimap2_preset` `map-ont` or `lr:hq`): Clair3 runs with platform `ont` and an ONT model. Ion Torrent and Illumina reads from the pilot study typed correctly with the earlier pipeline; their Clair3 settings are still to be validated.
- The exon 1 start-codon variants (c.1A>G, c.2T>C) lie outside the exon 2–7 amplicon, so ABO\*AW.13 and ABO\*AW.16 are reported as ABO\*A1.01 and ABO\*A2.01 (the right genotype class, the wrong A subgroup). The large deletion c.204-98\_\*3252del (ABO\*O.16) is not callable from the pileup, and the other allele may appear homozygous. See [docs/intended_use.md](docs/intended_use.md#alleles-this-assay-cannot-resolve).
- The A2 subtype markers c.907G>A and c.1032G>A are pipeline-defined background markers; ISBT table v9 does not list them as allele-defining.
