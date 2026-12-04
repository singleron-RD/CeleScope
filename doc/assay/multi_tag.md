## Introduction to CLindex®

[CLindex® Sample Multiplexing Kit](https://singleron.bio/products/clindex/) is a sample multiplexing kit developed by Singleron Biotechnologies for single-cell RNA-seq experiments. Prior to single-cell capture, a known DNA tag sequence is covalently attached to all cells in each sample via a chemical reaction. The tagged cells are then pooled into a single GEXSCOPE® library construction reaction, where the tag sequences are co-sequenced together with the cellular transcriptome.

During data analysis, the CeleScope `multi_tag` pipeline extracts tag sequences from R2 reads and aligns them against a reference FASTA to determine the sample (or treatment group) of origin for each cell. In this way, up to **16 samples** can be processed in a single run with the 16-plex Kit, and higher-order encoding can be achieved by combining multiple orthogonal tags. This dramatically increases cell throughput while reducing batch effects and sequencing cost per sample.

The `multi_tag` pipeline provides two tag-assignment algorithms (**SNR** and **Otsu**), integrates tag assignments with scRNA-Seq clustering results, and can split downstream files — expression matrices, FASTQ, BAM, and VDJ tables — by tag.

## Beyond CLindex® — general-purpose cell identity assignment

Although originally designed for CLindex® sample multiplexing, `multi_tag` is a **general-purpose pipeline for assigning cell identities based on any kind of DNA tag sequence that is co-sequenced alongside the cellular transcriptome**. The pipeline operates purely on the relationship between R2 read sequences and a user-supplied tag barcode FASTA reference, and does not make any assumptions about the biological origin of those tags. As a result, it can be directly applied — with only a custom `--barcode_fasta` and `--fq_pattern` — to a wide range of experiments that require per-cell identity calling, including but not limited to Perturb-seq / CRISPR.

For these use cases, simply replace the CLindex®-specific `--barcode_fasta` with your own tag reference FASTA, and adjust `--fq_pattern` to match the structure of your R2 reads. The rest of the pipeline — tag alignment, UMI collapsing, SNR/Otsu cell calling, visualization, and data splitting — works identically.

---

## Usage

### Prerequisites

Before running `multi_tag`, you must first complete the scRNA-Seq analysis using `multi_rna`. The tag pipeline depends on the cell barcode calling and clustering results from the RNA pipeline.

---

### Generate scripts for each sample

In your working directory, create a shell script named `run.sh`:

```bash
multi_tag \
  --mapfile ./tag.mapfile \
  --barcode_fasta ./CLindex_TAG.fasta \
  --fq_pattern L25C15 \
  --mod shell
```

To also generate per-tag split expression matrices, add `--split_matrix`:

```bash
multi_tag \
  --mapfile ./tag.mapfile \
  --barcode_fasta ./CLindex_TAG.fasta \
  --fq_pattern L25C15 \
  --split_matrix \
  --mod shell
```

#### Arguments

`--mapfile`
Required. The mapfile is a tab-delimited text file containing at least 4 columns. Each line represents one pair of FASTQ files.

* 1st column: FASTQ file prefix
* 2nd column: FASTQ file directory
* 3rd column: Sample name, which will be used as the prefix for all output files
* 4th column: Required, matched directory (`match_dir`). The output directory path from the previously completed CeleScope scRNA-Seq run (`multi_rna`). A directory produced by a CeleScope **DynaSeq** run (`dynaseq`) can also be used, because it follows the same output layout as the scRNA-Seq run (same `outs/{sample}.h5ad` and `outs/` structure). This makes it convenient to run `multi_tag` on DynaSeq data and then use `--split_dynaseq` to split the DynaSeq matrices by tag.

Example:

Sample 1 has two paired-end FASTQ files located in two different directories, `fastq_dir1` and `fastq_dir2`. Sample 2 has one paired-end FASTQ file located in `fastq_dir1`.

```bash
$ cat ./tag.mapfile
fastq_prefix1	fastq_dir1	sample1	/path/to/rna/sample1
fastq_prefix2	fastq_dir2	sample1	/path/to/rna/sample1
fastq_prefix3	fastq_dir1	sample2	/path/to/rna/sample2

$ ls fastq_dir1
fastq_prefix1_1.fq.gz	fastq_prefix1_2.fq.gz
fastq_prefix3_1.fq.gz	fastq_prefix3_2.fq.gz

$ ls fastq_dir2
fastq_prefix2_1.fq.gz	fastq_prefix2_2.fq.gz
```

`--barcode_fasta`
Required. Path to a FASTA file containing the expected tag barcode sequences. The pipeline checks mismatches between tag barcode sequences in R2 reads and all sequences in this file. A read is assigned to the tag with mismatch < threshold. If no such tag exists, the read is classified as invalid.

You can find example barcode FASTA files under `celescope/data/Clindex` or `celescope/data/sweetseq`.

Example content:

```
>CLindex_TAG_1
CGTGTTAGGGCCGAT
>CLindex_TAG_2
GAGTGGTTGCGCCAT
>CLindex_TAG_3
AAGTTGCCAAGGGCC
```

`--fq_pattern`
The structural pattern of the Read 2 sequence. The number after each letter represents the number of bases.

* `L` — Linker (common sequence)
* `C` — Tag barcode

For CLindex™ kits, the default is `L25C15` (Linker 25 bp, Barcode 15 bp).

`--mod`
Specifies the script type to generate. Available options include `sjm`, which uses [Simple Job Manager](https://github.com/StanfordBioinformatics/SJM), and `shell`, which generates standard shell scripts.

After running:

```bash
sh run.sh
```

a `shell` directory containing `{sample}.sh` files will be generated.

Start the analysis by running:

```bash
bash ./shell/{sample}.sh
```

Please note that `./shell/{sample}.sh` must be executed from the working directory. It should not be run from inside the `shell` directory.

---

### Splitting CLindex + DynaSeq + CITE-Seq data

When the same library is used for CLindex® multiplexing together with DynaSeq and CITE-Seq, the three assays must be run in a fixed order, because `multi_tag` reads the DynaSeq output as its reference and the CITE-Seq output as an optional split source.

#### Step 1 — Run DynaSeq first

```bash
multi_dynaseq \
  --mapfile ./dynaseq.mapfile \
  --barcode_fasta ./CLindex_TAG.fasta \
  --fq_pattern L25C15 \
  --mod shell
```

This produces `/path/to/analysis/dynaseq/{sample}/`, whose `outs/` contains `{sample}.h5ad`, `labeled/` and `unlabeled/`. This directory becomes the 4th column of the `multi_tag` mapfile.

#### Step 2 — Run CITE-Seq, using the DynaSeq directory as the 4th mapfile column

```bash
multi_citeseq \
  --mapfile ./citeseq.mapfile \
  --barcode_fasta ./CITE-seq_barcode.fasta \
  --mod shell
```

The CITE-Seq mapfile uses the **DynaSeq** output directory as its 4th column, so that CITE-Seq counts are called on the same cell barcodes:

```bash
$ cat ./citeseq.mapfile
citeseq	/path/to/fastq	{sample}	/path/to/analysis/dynaseq/{sample}
```

This produces `/path/to/analysis/citeseq/{sample}/`, whose `03.count_cite/` directory contains `{sample}_citeseq.mtx.gz`. This directory becomes the value of `--cite_dir` in Step 3.

#### Step 3 — Run multi_tag with both split options

```bash
$ cat ./tag.mapfile
tag	/path/to/fastq	{sample}	/path/to/analysis/dynaseq/{sample}

$ cat ./run.sh
multi_tag \
  --mapfile ./tag.mapfile \
  --barcode_fasta ./CLindex_TAG.fasta \
  --fq_pattern L25C15 \
  --outdir ./out \
  --thread 16 \
  --split_matrix \
  --split_cite \
  --cite_dir /path/to/analysis/citeseq/{sample}/03.count_cite \
  --split_dynaseq \
  --mod shell

$ sh run.sh
$ bash ./shell/{sample}.sh
```

Note the following when writing the command line:

* The 4th column of `tag.mapfile` is the **DynaSeq** directory (the same value used as `match_dir` in Step 2). `multi_tag` forwards it as `--match_dir` to `count_tag`, `analysis_tag` and `split_tag`.
* `--dynaseq_dir` no longer exists. `--split_dynaseq` takes its input from the 4th column, and `multi_tag` checks at script-generation time that the column really contains `outs/{sample}.h5ad`, `outs/labeled/` and `outs/unlabeled/`.
* `--cite_dir` must be given explicitly when `--split_cite` is used, and the directory must exist at script-generation time. `multi_tag` validates it, and `split_tag` searches `{cite_dir}/{sample}_citeseq.mtx.gz` and `{cite_dir}/*/{sample}_citeseq.mtx.gz`.
* The cell barcodes of the CITE-Seq matrix must match those of the DynaSeq h5ad. If Step 2 used a different `match_dir` (for example a plain `multi_rna` output), the barcode sets are disjoint, the intersection in `split_tag` is empty, and **no `cite/{tag}_citeseq.mtx.gz` file is produced at all** (tags with no overlapping barcodes are skipped silently).
* Files are written to `{outdir}/{sample}/05.split_tag/`:
  * `cite/{tag}_citeseq.mtx.gz` — per-tag CITE-Seq UMI matrix
  * `dynaseq/{sample}.h5ad` — whole-sample h5ad with an added `obs` column `tag`
  * `dynaseq/{tag}_labeled_filtered/` and `{tag}_unlabeled_filtered/` — per-tag DynaSeq matrices in 10x format

---

## Pipeline Steps

`sample` is a shared CeleScope step that runs ahead of `barcode`. It detects the chemistry, writes the report header and produces a debug bundle; it is documented in [common_sample.md](./common_sample.md).

### Step 1. barcode

`barcode` is a shared CeleScope step. It demultiplexes R1 reads, extracts cell barcodes and UMIs, corrects barcodes against a whitelist, and writes demultiplexed R2 reads whose header is `{corrected_barcode}:{umi}:{read_index}`. This file is consumed by `mapping_tag`.

For the full description of the process, arguments (`--chemistry`, `--pattern`, `--whitelist`), output and HTML metrics, see [common_barcode.md](./common_barcode.md).

---

### Step 2. mapping_tag

Map R2 reads to the tag barcode FASTA reference.

#### Process

Parse `fq_pattern` to extract linker (`L`) and tag barcode (`C`) segments from the R2 read sequence. Determine a per-segment mismatch threshold, either specified on the command line or auto-calculated from the size of each FASTA reference (≤ 2 mismatches, capped at the segment length). Build a precomputed lookup table per segment that maps every possible sequence within the threshold to its originating tag, enabling O(1) lookup for every R2 read. When `--linker_fasta` is provided, reads whose linker fails a Hamming-distance check (`floor(len(linker) / 10) + 1`) are discarded. For the remaining reads, extract the tag barcode segments and look each up in its corresponding table; a read is assigned to the tag formed by joining per-segment matches with underscores, and its UMI count is incremented accordingly. Reads with one or more non-matching segments are classified as invalid.

#### Arguments

`--fq_pattern`
Default: `L25C15`. R2 read pattern. The number after each letter represents the number of bases.
* `L` — linker (common sequence)
* `C` — tag barcode

`--barcode_fasta`
Required. Tag barcode FASTA file. Comma-separated if there are multiple `C` segments in `fq_pattern`. The number of FASTA files must equal the number of `C` segments.

`--linker_fasta`
Optional. If provided, it checks mismatches between the linker sequence in R2 reads and all linker sequences in `linker_fasta`. If no match is found within the Hamming distance threshold, the read is classified as invalid.

`--mismatch`
Optional. Maximum number of mismatches allowed between tag barcode in R2 reads and `barcode_fasta`. Comma-separated if there are multiple `C` segments (one value per segment). If a single value is given, it applies to all `C` segments. If not specified, auto-determined per segment based on barcode count:
```
> 100,000 barcodes: 0
10,001 - 100,000 barcodes: 1
≤ 10,000 barcodes: 2
```

#### Output

`{outdir}/{sample}_read_count.tsv`
Tab-delimited text file with 4 columns.

| Column | Description |
|---|---|
| `barcode` | Cell barcode extracted from the demultiplexed R2 read name |
| `tag_name` | Assigned tag name. When multiple `C` segments exist, per-segment names are joined with `_` |
| `UMI` | UMI sequence extracted from the demultiplexed R2 read name |
| `read_count` | Number of reads for this (barcode, tag_name, UMI) combination |

`{outdir}/{sample}_invalid_barcode.tsv`
Tab-delimited text file with invalid barcode information. The header is dynamically generated based on the number of `C` segments. For each segment `i` there are two columns:

| Column | Description |
|---|---|
| `tag_barcode_1` ... `tag_barcode_N` | Observed tag barcode sequence for each `C` segment |
| `valid_1` ... `valid_N` | `"True"` if the sequence matched the reference (within mismatch threshold), `"False"` otherwise |
| `read_count` | Number of reads with this invalid barcode tuple |

Rows are sorted by `read_count` descending.

#### Metrics (added to HTML report)

| Metric Name | Description |
|---|---|
| Reads Mapped | R2 reads that successfully mapped to both linker (if applicable) and tag barcode |
| Reads Unmapped Invalid Linker | Reads discarded due to linker mismatch |
| Reads Unmapped Invalid Barcode | Reads discarded because tag barcode failed to match any reference |

---

### Step 3. count_tag

Assign tag identity to each cell barcode and summarize cell counts per tag.

#### Process

Filter mapped reads to scRNA-Seq filtered cell barcodes, then collapse reads by cell and tag to obtain per-cell per-tag UMI counts. Every scRNA-Seq cell is included even if it has no tag UMIs. Two tag-assignment methods are available.

The **SNR method** is the default and works well for most experiments. It relies on the relative gap between the top and the second tag within each cell, so it is robust when all tag intensities are comparable. When tags show highly uneven labeling strength — for example, one tag consistently produces many more UMIs than the others — the SNR of cells carrying the weaker tag may become indistinguishable from background. In that case, consider switching to the **Otsu method**, which fits an independent threshold per tag and therefore tolerates large absolute differences in tag intensity.

**SNR method (`--tag_threshold_method snr`, default)**

**1. Per-cell signal-to-noise ratio (SNR)**

For each cell, let its per-tag UMI counts be sorted in descending order: x₁ ≥ x₂ ≥ ... ≥ xₖ. With `dim = d` (default 1),

```
             ⎧ x_d / x_(d+1)     if x_d > 0 and x_(d+1) > 0
  SNR =      ⎨ ∞                 if x_(d+1) = 0  (no noise)
             ⎩ 0                 if x_d = 0
```

The signal is the d-th highest tag and the noise is the (d+1)-th highest. With `dim=1`, SNR is simply the ratio of the top tag to the second tag.

**2. Automatic `UMI_min`**

```
UMI_min = max( min( percentile₅(UMIs), median(UMIs) / 10 ), 1 )
```

where UMIs are the per-cell total tag UMI counts across all scRNA-Seq cells. A cell whose total tag UMI is below this threshold is too sparse for reliable calling.

**3. Automatic `snr_min`**

Restrict to cells satisfying UMI ≥ UMI_min. If the median SNR among these cells is infinite (no noise observed), set snr_min = 10; otherwise,

```
snr_min = max( median(SNRs) × coefficient, 2 )
```

The default `coefficient` is 0.1; a smaller value produces fewer Multiplet calls.

**4. Cell classification**

| Condition | Assignment |
|---|---|
| UMI < UMI_min | **Undetermined** — too few tag UMIs |
| UMI ≥ UMI_min and SNR < snr_min | **Multiplet** — multiple tags at comparable levels |
| UMI ≥ UMI_min and SNR ≥ snr_min | Assigned to the top `dim` tag names (joined with `_` when `dim > 1`) |

**Otsu method (`--tag_threshold_method otsu`)**

Compute a positive/negative threshold for each tag independently, then classify each cell by counting how many of its tags are above their respective thresholds.

**1. Per-tag threshold via Otsu's method**

For each tag's UMI-count column:
* Remove cells with zero UMI for that tag; if fewer than 50 cells remain, set the threshold to 1.
* Log10-transform the remaining counts.
* Build a histogram of the log-space values with bin width 0.2, spanning from 0 to max(log-counts) + 0.2.
* Find the bin threshold τ that maximizes the between-class variance:

```
w₁(τ) × w₂(τ) × (μ₁(τ) − μ₂(τ))²
```

where w₁, μ₁ are the weight and mean of counts falling below τ, and w₂, μ₂ are those above τ.
* The final threshold in UMI space is ⌈10^τ⌉, i.e. the ceiling of 10 raised to the log-space threshold.

**2. Cell classification**

For each cell, compare each tag's UMI count to its per-tag Otsu threshold:

| Tags above their threshold | Assignment |
|---|---|
| 0 | **Undetermined** — no tag is significantly expressed |
| ≥ 2 | **Multiplet** — multiple tags are significantly expressed |
| exactly 1 | Assigned to that tag |

Both methods conclude by summarizing the number and percentage of cells falling into `Undetermined`, `Multiplet`, and each specific tag.

#### Arguments


`--UMI_min`
Default: `auto`. Minimum UMI threshold. Cell barcodes with valid UMI below this are classified as *Undetermined*. When `auto`, it is derived from the distribution of per-cell total tag UMI.

`--snr_min`
Default: `auto`. Minimum signal-to-noise ratio. Cell barcodes with UMI ≥ `UMI_min` but SNR below this are classified as *Multiplet*. When `auto`, it is derived from the distribution of SNR values.

`--coefficient`
Default: `0.1`. Only used when `snr_min` is `auto`. A smaller coefficient results in fewer *Multiplet* assignments.

`--dim`
Default: `1`. Number of expected orthogonal tag dimensions per cell.

`dim` controls two behaviors in the **SNR method** (it has **no effect** on the Otsu method):

1. **SNR calculation**. With per-cell tag UMI counts sorted descending as x₁ ≥ x₂ ≥ ... ≥ xₖ, SNR is computed as x_d / x_(d+1) where d = `dim`. The signal is the d-th highest tag and the noise is the (d+1)-th. With `dim=1` (default), SNR is the ratio of highest tag to the second-highest tag — optimal when each cell should carry exactly **one** tag. With `dim=2`, SNR becomes the ratio of the **second** tag to the third — appropriate when each cell legitimately carries **two** orthogonal tags and you want the pipeline to distinguish true double-positive cells from background (e.g., combinatorial 2D CLindex, dual-pool hashing, or Perturb-seq with two orthogonal gRNA sets).

2. **Final tag assignment**. When a cell passes the SNR threshold, its identity is the top d tag names joined with `_`. For example with `dim=2`, a cell whose two highest tags are `A` and `B` is labeled `A_B` rather than just `A`.

Set `dim` to the number of independent tag encoding dimensions in your experiment. For CLindex® single-plex or simple Perturb-seq / hashing experiments, keep the default `dim=1`.

> **Note — Otsu method limitation**: `dim` is **only honored by the SNR method**. The Otsu method currently treats any cell with ≥2 tags above their respective per-tag thresholds as a *Multiplet* and cannot join multiple positive tag names into a combined identity (e.g. `A_B`). Therefore Otsu is only appropriate for experiments where `dim=1` (one tag per cell). If your experiment has `dim≥2`, you must use the SNR method.

`--tag_threshold_method`
Default: `snr`. Method to determine tag positivity for each cell. Choices:
* `snr` — use SNR and `UMI_min` (original method).
* `otsu` — use Otsu's method to calculate a threshold for each tag independently. Cells with multiple tags above their respective thresholds are classified as *Multiplet*. Cells with no tags above threshold are classified as *Undetermined*.


#### Output

`{outdir}/{sample}_umi_tag.tsv`
Tab-delimited file with one row per scRNA-Seq cell barcode (index). Columns:
* First column (index): `barcode`
* Middle columns: UMI count per tag (column names match tag names in `barcode_fasta`)
* Last column (`tag`): Assigned tag — one of `Undetermined`, `Multiplet`, or a specific tag name

`{outdir}/otsu_plot/` (only when `--tag_threshold_method otsu`)

| File | Description |
|---|---|
| `{tag_name}_otsu.png` | Histogram of log10-transformed UMI counts for the tag, with the Otsu threshold marked as a red vertical line |
| `threshold.tsv` | Two columns: `tag` (tag name) and `threshold` (the Otsu-calculated threshold as an integer) |

#### Metrics (added to HTML report)

| Metric Name | Description |
|---|---|
| Mapped Reads in Cells | Mapped reads whose cell barcode is in the scRNA-Seq filtered cell set |
| Median UMI per Cell | Median total tag UMI across all scRNA-Seq cell barcodes |
| Mean UMI per Cell | Mean total tag UMI across all scRNA-Seq cell barcodes |
| Tag Cells (table) | For `Undetermined`, `Multiplet`, and each tag: cell count and percentage of total scRNA-Seq cells |

---

### Step 4. analysis_tag

Combine scRNA-Seq clustering information with tag assignment and generate t-SNE visualizations.

#### Process

Read t-SNE coordinates and cluster labels from the matched scRNA-Seq run, merge with per-cell tag assignment on cell barcode, and generate t-SNE scatter plots colored by cluster and by tag. Write the merged table to `{sample}_tsne_tag.tsv`.


#### Output

`{outdir}/{sample}_tsne_tag.tsv`
Tab-delimited file with one row per cell barcode. It contains all columns from the scRNA-Seq t-SNE file (typically `tSNE_1`, `tSNE_2`, `cluster`, `Gene_Counts`) plus one UMI-count column per tag and the final `tag` assignment column.

#### HTML Report Plots

| Plot | Description |
|---|---|
| t-SNE plot colored by cluster | Plotly scatter plot of t-SNE coordinates colored by scRNA-Seq Leiden cluster |
| t-SNE plot colored by tag | Plotly scatter plot of t-SNE coordinates colored by tag assignment (`Undetermined`, `Multiplet`, or specific tag name) |

---

### Step 5. split_tag

Split scRNA-Seq data according to tag assignment.

#### Process

Group cell barcodes by their assigned tag. For every tag, optionally split each requested data type: scRNA-Seq expression matrices (`--split_matrix`), FASTQ files (`--split_fastq`), aligned BAM files (`--split_bam`), VDJ count tables (`--split_vdj`), full-length VDJ annotations (`--split_fl_vdj`), ATAC files (`--split_atac`), CITE-Seq UMI matrices (`--split_cite`), and DynaSeq matrices (`--split_dynaseq`). All split files follow the format of their input counterparts (e.g. 10x Genomics matrix format, coordinate-sorted BAM, VDJ confident-cell and clonotype tables). `Undetermined` and `Multiplet` are treated as regular tags and will also be split if present in the data. Only cell barcodes present in the corresponding input are retained; tags with no valid barcodes or no records in the input are skipped.

#### Arguments

`--split_matrix`
If set, split scRNA-Seq matrix file according to tag assignment.

`--split_fastq`
If set, split scRNA-Seq FASTQ files according to tag assignment.

`--split_bam`
If set, split scRNA-Seq featureCounts BAM file according to tag assignment. Use together with `--bam_file`.

`--bam_file`
Path to the scRNA-Seq BAM file to split. Required only when `--split_bam` is used.

`--split_vdj`
If set, split scRNA-Seq VDJ count file according to tag assignment.

`--split_fl_vdj`
If set, split scRNA-Seq full-length VDJ annotation, FASTA, and clonotypes file according to tag assignment.

`--vdj_dir`
Match CeleScope VDJ directory. Required when `--split_vdj` or `--split_fl_vdj` is specified.

`--split_atac`
If set, split scRNA-Seq ATAC `cell_qc` metrics, peak-count H5, and fragment file according to tag assignment. Required input is `--atac_dir`.

`--atac_dir`
Match CeleScope ATAC directory. Required when `--split_atac` is specified.

`--split_cite`
If set, split scRNA-Seq CITE-Seq UMI matrix according to tag assignment. Required input is `--cite_dir`.

`--cite_dir`
Match CeleScope CITE-Seq directory. Required when `--split_cite` is specified; the directory must exist and must contain `{sample}_citeseq.mtx.gz`, either directly or one level down (`{cite_dir}/*/{sample}_citeseq.mtx.gz`). `multi_tag` validates the directory at script-generation time.

`--split_dynaseq`
If set, split scRNA-Seq DynaSeq labeled and unlabeled matrices according to tag assignment, and add a `tag` column to the `obs` of the DynaSeq h5ad file. The h5ad file itself is **not** split — a single copy covering all cells is written. The DynaSeq directory is taken directly from the 4th column of the mapfile (`--match_dir`), which must contain `outs/{sample}.h5ad`, `outs/labeled/` and `outs/unlabeled/`; there is no separate `--dynaseq_dir`. `multi_tag` validates the 4th column at script-generation time.

`--match_dir`
Match CeleScope scRNA-Seq directory. Required for `--split_fastq`. Also used as the fallback for matrix location when `--matrix_dir` is not provided. When `--split_dynaseq` is specified, `--match_dir` must be a CeleScope DynaSeq directory.

`--matrix_dir`
Match CeleScope scRNA-Seq matrix directory. Alternative to obtaining the matrix via `--match_dir`.

`--R1_read`
Comma-separated R1 read paths. Required when `--split_fastq` is specified.

#### Output

`{outdir}/matrix/{tag}_filtered_feature_bc_matrix/` (when `--split_matrix`)
Per-tag expression matrices in 10x Genomics format. Subfiles:
* `matrix.mtx.gz` — Sparse expression matrix (barcodes × genes)
* `barcodes.tsv.gz` — Cell barcodes for this tag
* `features.tsv.gz` — Gene IDs and gene symbols

`{outdir}/fastqs/` (when `--split_fastq`)
Per-tag FASTQ files:
* `{tag}_1.fq` — R1 reads
* `{tag}_2.fq` — R2 reads

`{outdir}/bam/{tag}.bam` (when `--split_bam`)
Coordinate-sorted BAM file containing reads assigned to each tag. The header is copied from the input BAM; unmapped reads are skipped.

`{outdir}/vdj/` (when `--split_vdj`)
Per-tag VDJ count files. The `{seqtype}` is determined from the chain column (`TCR` for `TRA/TRB`, `BCR` for `IGH/IGL/IGK`).
* `{tag}_{seqtype}_cell_confident.tsv` — Filtered VDJ confident-cell table for this tag
* `{tag}_{seqtype}_clonotypes.tsv` — Clonotype table with columns `clonetype_ID`, chain-specific `aaSeqCDR3` and `nSeqCDR3`, `barcode_count`, and `percent`

`{outdir}/fl_vdj/` (when `--split_fl_vdj`)
Per-tag full-length VDJ files.
* `{tag}_{seqtype}_contig_annotations.csv` — Filtered annotation CSV for this tag
* `{tag}_{seqtype}_contig.fasta` — FASTA of filtered contig sequences
* `{tag}_{seqtype}_clonotypes.csv` — Clonotype table with columns `clonotype_id`, `cdr3s_aa`, `frequency`, and `proportion`
* `{tag}_metrics.json` — VDJ annotation metrics (e.g. `Cells With Productive V-J Spanning Pair`, `Cells With TRA Contig`, etc.)

`{outdir}/atac/` (when `--split_atac`)
Per-tag ATAC files. Files are only written for tags with non-empty records in the input.
* `{tag}_cell_qc_metrics.tsv` — Cell QC metrics table for cells of this tag
* `{tag}_fragments.tsv.gz` + `{tag}_fragments.tsv.gz.tbi` — bgzip-compressed and tabix-indexed fragment file (bed format)
* `{tag}_peak_count.h5` — 10x-style HDF5 peak-count matrix restricted to cells of this tag

`{outdir}/cite/` (when `--split_cite`)
Per-tag CITE-Seq UMI matrices:
* `{tag}_citeseq.mtx.gz` — Tab-delimited CITE-Seq UMI matrix restricted to cells of this tag (tags without any overlapping cell barcode are skipped)

`{outdir}/dynaseq/` (when `--split_dynaseq`)
* `{sample}.h5ad` — A single DynaSeq h5ad file for the whole sample with an added `obs` column `tag` (cells not present in the tag assignment are labelled `Undetermined`); the h5ad is not split per tag
* `{tag}_labeled_filtered/` — Per-tag labeled expression matrix in 10x Genomics format (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`)
* `{tag}_unlabeled_filtered/` — Per-tag unlabeled expression matrix in 10x Genomics format (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`)