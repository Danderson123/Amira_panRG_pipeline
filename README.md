# Amira_panRG_pipeline

A [Snakemake](https://snakemake.readthedocs.io) pipeline that builds a pan-genome reference graph (panRG) for a bacterial species from a directory of reference assemblies. The panRG is supplemented with acquired AMR genes, plasmid-specific genes and (optionally) species-specific genes of interest, and is indexed with [Pandora](https://github.com/rmcolq/pandora) so that it can be used by [Amira](https://github.com/Danderson123/Amira) for AMR gene detection and genotyping.

Contents

* [How it works](#how-it-works)
* [Requirements](#requirements)
* [Installation](#installation)
* [Inputs](#inputs)
* [Configuration reference](#configuration-reference)
* [Running the pipeline](#running-the-pipeline)
* [Outputs](#outputs)
* [Computational resources](#computational-resources)
* [Adding a new species](#adding-a-new-species)
* [Genotyping core genes and rRNA genes](#genotyping-core-genes-and-rrna-genes-eg-legionella-pneumophila)
* [Troubleshooting](#troubleshooting)

## How it works

Snakemake works out which files need to exist and runs the rules in the `Snakefile` that create them. The target of the workflow is `rule all`. The main steps are:

1. **PopPUNK (optional).** `create_poppunk_input`, `run_poppunk` and `subsample_by_poppunk_cluster` assign each reference assembly to a PopPUNK lineage and keep one assembly per lineage. This is useful when building a panRG from hundreds or thousands of assemblies. It is skipped by default (`skip_poppunk: True`), in which case all reference assemblies are used.
2. **Reference gene sets.** `make_AMR_gff` downloads the AMR reference alleles (NCBI database via [ARIBA](https://github.com/sanger-pathogens/ariba)) and `make_plasmid_gene_gff` converts the plasmid-specific genes to GFF. These are given to Panaroo as extra samples so that their sequences are included in the panRG.
3. **Annotation.** `run_bakta` annotates every assembly with [Bakta](https://github.com/oschwengers/bakta). `remove_test_annotations` and `remove_short_annotations` then remove the test samples (see [Inputs](#inputs)) and very short annotations from the GFFs.
4. **Pan-genome.** `run_panaroo` clusters the genes with [Panaroo](https://github.com/gtonkin-lab/panaroo) and `get_panaroo_alignments` produces a multiple sequence alignment per gene cluster.
5. **Alignment QC.** `qc_panaroo_alignments` filters each cluster: transposases, alleles whose length is not a multiple of 3 or that contain internal stop codons, and (for ordinary genes) alleles of 399 bp or shorter are removed. `align_qced_sequences` re-aligns the surviving alleles with [MAFFT](https://mafft.cbrc.jp/alignment/software/).
6. **Graph construction.** `make_prg` builds a PRG from the alignments with [make_prg](https://github.com/iqbal-lab-org/make_prg) and `build_pandora_index` indexes it with Pandora (`k=15`, `w=5`).
7. **Annotation tables.** `make_processed_amr_headers`, `make_processed_amr_fasta`, `list_core_genes` and `list_plasmid_only_genes` write the files Amira needs to report AMR genes, core genes and plasmid-only genes.

## Requirements

* macOS or Linux. The pipeline is designed for a cluster, but runs on a local machine for small datasets (tens of genomes). Several rules operate on every gene cluster so it is slow for thousands of genomes unless you have many CPUs.
* Python 3.9 (the project pins `>=3.9,<3.10`).
* [Conda](https://github.com/conda-forge/miniforge) (a recent Miniforge or Miniconda install; see the [troubleshooting](#troubleshooting) note about old conda versions).
* [MAFFT](https://mafft.cbrc.jp/alignment/software/) in your `PATH` (it can be installed with conda, see below).
* [Poetry](https://python-poetry.org) for the Python dependencies (Snakemake 7.32.4, make_prg, pysam, pandas, pyfastaq, Biopython, ...).
* The ARIBA Singularity image at `software/ariba.simg` (`ariba_path` in the config) to download the AMR reference alleles.
* The Pandora v0.12.0 binary. The precompiled binary only runs on **Linux**, so on macOS the `build_pandora_index` step has to be run on Linux (see [Running on macOS](#running-on-macos)).
* Bakta, Panaroo and PopPUNK are installed automatically by Snakemake from `envs/` when `--use-conda` is given, you do not need to install them yourself.

## Installation

Clone the repository:

```
git clone https://github.com/Danderson123/Amira_panRG_pipeline && cd Amira_panRG_pipeline
```

Create a conda environment with Python 3.9 and MAFFT, and install the Python dependencies with Poetry into it:

```
conda create -y -n amira_panRG_pipeline -c conda-forge -c bioconda python=3.9 mafft
conda activate amira_panRG_pipeline
pip install poetry
export POETRY_VIRTUALENVS_CREATE=false   # install into the active conda env, not a new virtualenv
poetry install
snakemake --version                      # should print 7.32.4
```

On macOS, if `poetry install` fails building `datrie` with an `llvm-ar` error, install with `AR=/usr/bin/ar poetry install`.

## Inputs

Everything the pipeline needs is described by a YAML config file, for example `E_coli_config.yaml` or `L_pneumophila_config.yaml`. The files below go in subdirectories of `data/`.

| Path | Required | Description |
| --- | --- | --- |
| `data/reference_assemblies/<species>/` | yes | The reference assemblies the panRG is built from. At least 2 are needed. They should be `.fa` files (`.fna` and `.gz` files are renamed and decompressed when copied). |
| `data/test_assemblies/` | no | Optional. Gene annotation tools often give the same gene several names and Panaroo unifies them. Samples in this directory are annotated and named consistently with the reference samples, but their sequences are **not** included in the panRG. It lets you get the Panaroo gene names of held-out samples, for example to evaluate Pandora's gene calling on samples that are not in the panRG. |
| `data/bakta_db/` | yes | The Bakta database. The light database (about 1.4 GB, `bakta_db download --type light`) is enough for testing, the full database is recommended for real panRGs (also available from [Zenodo](https://zenodo.org/records/10522951)). |
| `data/reference_genes/` | yes | `ariba_downloads/` holds the AMR reference alleles and `mob_suite_genes.fasta` the plasmid-specific genes. Both are added to the panRG. Species-specific gene sets live in a subdirectory (see [below](#genotyping-core-genes-and-rrna-genes-eg-legionella-pneumophila)). |
| `data/poppunk_databases/` | no | The PopPUNK database for your species, only used when `skip_poppunk: False`. Databases for many species are listed at [poppunk.net](https://www.bacpop.org/poppunk/). The *E. coli* one is at https://ftp.ebi.ac.uk/pub/databases/pp_dbs/escherichia_coli_v2_refs.tar.bz2. |

## Configuration reference

| Key | Description |
| --- | --- |
| `training_assembly_directory` | Directory of reference assemblies the panRG is built from. |
| `testing_assembly_directory` | Directory of held-out test assemblies (can be empty). |
| `output_directory` | Where all outputs are written. |
| `threads` | Number of threads for the multi-threaded rules (PopPUNK, Panaroo, alignments). |
| `skip_poppunk` | `True` to use every reference assembly, `False` to keep one per PopPUNK lineage. |
| `poppunk_db_path` | Path to the PopPUNK database (only used when `skip_poppunk: False`). |
| `plasmid_genes_path` | FASTA of plasmid-specific genes to add to the panRG. |
| `bakta_db_path` | Path to the Bakta database. |
| `ariba_path` | Path to the ARIBA Singularity image. |
| `pandora_path` | Path to the Pandora v0.12.0 binary (optional, defaults to `software/pandora-linux-precompiled-v0.12.0-alpha.0`). |
| `panaroo.identity` | Panaroo sequence identity threshold for clustering (default in the example configs: 0.8). |
| `panaroo.len_dif_percent` | Panaroo length difference threshold. |
| `panaroo.length_outlier_support_proportion` | Panaroo length outlier support proportion. |
| `target_genes_fasta` | Optional. Reference alleles of protein-coding genes to genotype (see [below](#genotyping-core-genes-and-rrna-genes-eg-legionella-pneumophila)). |
| `noncoding_targets` | Optional. Mapping of non-coding gene name to a FASTA of reference alleles. |

## Running the pipeline

Check what Snakemake is going to do with a dry run first:

```
snakemake --cores 12 --configfile L_pneumophila_config.yaml --use-conda --conda-frontend conda --nolock -n
```

Then run it:

```
snakemake --cores 12 --configfile L_pneumophila_config.yaml --use-conda --conda-frontend conda --nolock --rerun-incomplete
```

* `--cores` is the total number of CPUs Snakemake may use. Bakta runs one genome per core, so more cores means more genomes annotated in parallel.
* `--use-conda` installs the Bakta, Panaroo and PopPUNK environments in `.snakemake/conda` the first time they are needed (this takes several minutes). Keep `--conda-frontend conda` unless you know your `mamba` works, see [troubleshooting](#troubleshooting).
* `--rerun-incomplete` lets you resume a run that was interrupted or that failed.
* `--until make_prg` stops before the Pandora index is built (useful on macOS, see below).

### Running on a cluster

Use a Snakemake [executor/profile](https://snakemake.readthedocs.io/en/v7.32.4/executing/cluster.html) for your scheduler and pass the same arguments. Every rule declares its memory (`mem_mb`, increased on each retry) and threads, so a profile with `--default-resources` and `--restart-times 3` works well.

### Running on macOS

The Pandora binary only runs on Linux. Build everything up to the PRG on your Mac:

```
snakemake --cores 12 --configfile L_pneumophila_config.yaml --use-conda --conda-frontend conda --nolock --rerun-incomplete --until make_prg
```

Then run the final `build_pandora_index` step (and the rest of the workflow) on Linux, or set `pandora_path` to a Pandora binary that runs on your machine.

## Outputs

All outputs are in `output_directory`. The files requested by `rule all` are:

| File | Description |
| --- | --- |
| `AMR_supplemented_panRG.k15.w5.panidx.zip` | The Pandora index of the panRG (`k=15`, `w=5`). |
| `AMR_supplemented_panRG.prg.fa` | The panRG itself, written by `make_prg`. |
| `AMR_gene_headers_unified.txt` | AMR gene names, unified with the Panaroo gene names. |
| `AMR_alleles_unified.fa` | The AMR reference alleles used for reporting. |
| `core_genes.txt` | Genes in the core genome of the reference samples. |
| `plasmid_genes.txt` | Genes found only on plasmids. |

Useful intermediate directories: `subsampled_assemblies/` (assemblies used), `bakta_annotated_assemblies/` (one subdirectory per genome), `panaroo_output/`, `qced_unaligned_gene_sequences/` and `qced_aligned_gene_sequences/` (one FASTA per gene cluster).

## Computational resources

The rules request memory per job and retry with more memory if a job is killed. The main ones are:

| Rule | Threads | Memory requested |
| --- | --- | --- |
| `run_bakta` | 1 per genome | 20 GB (x attempt) |
| `run_poppunk` | `threads` | 30 GB (x attempt) |
| `run_panaroo` / `get_panaroo_alignments` | `threads` | 40 GB (x attempt) |
| `make_prg` | 16 | 40 GB (x attempt) |
| `build_pandora_index` | 16 | 60 GB (x attempt) |

As a guide, Bakta takes about 5 minutes per *Legionella pneumophila* genome on one thread of a laptop, so annotation of 27 genomes with 6 cores takes roughly 20 to 30 minutes. A laptop is fine for small species-level test runs, use a cluster for large panRGs.

## Adding a new species

1. Put the reference assemblies in `data/reference_assemblies/<species>/` (and optionally test assemblies in `data/test_assemblies/`).
2. Copy an existing config (`L_pneumophila_config.yaml` is a good template) and edit `training_assembly_directory`, `output_directory`, `threads` and the paths for your system.
3. Decide on PopPUNK. If a database exists for your species, download it to `data/poppunk_databases/` and set `skip_poppunk: False` and `poppunk_db_path`. Otherwise keep `skip_poppunk: True`.
4. Download a Bakta database and set `bakta_db_path`.
5. If resistance in your species is caused by point mutations in core genes or rRNA genes, add those genes through `target_genes_fasta` and `noncoding_targets` (next section).
6. Do a dry run with `-n`, then run the pipeline.

The conda environments in `envs/` are shared between species, so you do not need to change them.

## Genotyping core genes and rRNA genes (e.g. *Legionella pneumophila*)

By default the pipeline only adds acquired AMR genes to the panRG. For species where resistance is caused by point mutations in core genes, you can add extra genes of interest through the config file (see `L_pneumophila_config.yaml`):

* `target_genes_fasta`: a FASTA of reference alleles of protein-coding genes to genotype (e.g. *gyrA*, *parC*), with a TSV of the same basename in the same format as `data/reference_genes/ariba_downloads/ncbi.tsv` (the first column is the FASTA header and the last column is the description Amira reports). The alleles from all reference assemblies are kept in the panRG for these genes.
* `noncoding_targets`: a mapping of gene name to a FASTA of reference alleles for non-coding genes (e.g. 23S rRNA). Panaroo only clusters CDSs, so these are added to the panRG directly. An optional TSV with the same basename gives their descriptions.
* `pandora_path`: the path to the Pandora v0.12.0 binary. The precompiled binary only runs on Linux.

For *L. pneumophila* the wild-type alleles come from Philadelphia-1 (NC_002942.5) and live in `data/reference_genes/L_pneumophila/` (`target_genes.fa` and `23S_rRNA.fa` with their TSVs).

### Example: a full local run for *L. pneumophila*

```
# 1. set up the environment (see Installation)
conda create -y -n amira_panRG_pipeline -c conda-forge -c bioconda python=3.9 mafft
conda activate amira_panRG_pipeline && pip install poetry && POETRY_VIRTUALENVS_CREATE=false poetry install

# 2. download the light Bakta database (~1.4 GB) to data/bakta_db/db-light
conda env create -n bakta -f envs/bakta.yaml
conda run -n bakta bakta_db download --output data/bakta_db --type light

# 3. build everything up to the PRG
snakemake --cores 12 --configfile L_pneumophila_config.yaml --use-conda --conda-frontend conda --nolock --rerun-incomplete --until make_prg
```

then run the final `build_pandora_index` step on Linux.

## Troubleshooting

### The conda environments

* `envs/bakta.yaml` pins `pyhmmer<0.11`. `bakta` 1.10.1 accepts any `pyhmmer>=0.10.15`, but from 0.11 `pyhmmer` returns hit names as `str` and Bakta crashes after CDS prediction with `AttributeError: 'str' object has no attribute 'decode'`. Remove the pin only after upgrading Bakta.
* `envs/poppunk.yaml` pins `libcxx<19`. On macOS, the newest `libcxx` is missing a symbol that `lerc` (used by Pillow, which PopPUNK imports through matplotlib) needs, so `poppunk_assign` fails with `Symbol not found: __ZNKSt3__120__vector_base_commonILb1EE20__throw_length_errorEv`.
* Snakemake 7 creates the environment folder before calling the conda frontend. `mamba` 2.x refuses a folder that already exists and exits with code 1 and no message (`Could not create conda environment ... Output:` is empty). Use `--conda-frontend conda` with a current conda such as [Miniforge](https://github.com/conda-forge/miniforge). Old conda (4.10) and mamba (0.15) cannot solve or download these environments: they run out of memory or fail with `Multi-download failed`.
* Make sure the conda you are calling is the one you think it is: check `which -a conda mamba`. An old Miniconda earlier in your `PATH` (or a `conda` shell function from an old `conda init` in `~/.zshrc`) will be used instead of Miniforge.
* If an environment is broken, delete it (`rm -rf .snakemake/conda/<hash>_`, or the whole `.snakemake/conda`) and re-run: Snakemake rebuilds it. Do not run two Snakemake processes in the same directory at once, they share `.snakemake/conda`.

### Reading errors

* Snakemake prints the failing rule, its input and the exact shell command. To see the tool's real error, run that command by hand with the environment's `bin` on your `PATH` (`export PATH=$PWD/.snakemake/conda/<hash>_/bin:$PATH`).
* The log of each run is in `.snakemake/log/`.
* Output of a failed job is deleted by Snakemake, re-running with `--rerun-incomplete` redoes only the failed and missing jobs.

### Other

* `poetry install` fails building `datrie` with an `llvm-ar` error (macOS, conda Python): run `AR=/usr/bin/ar poetry install`.
* `snakemake: command not found` after `poetry install`: Poetry installed into its own virtualenv, not the active conda environment. Set `POETRY_VIRTUALENVS_CREATE=false` before `poetry install`, or run `poetry run snakemake ...`.
* `MissingRuleException: No rule to produce omplete`: a command-line flag was split by a line break (`--rerun-inc omplete`). Keep `--rerun-incomplete` on one line.
