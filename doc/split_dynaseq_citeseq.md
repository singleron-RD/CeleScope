# Splitting CLindex + DynaSeq + CITE-Seq data

This document describes how to write the command lines that split a single CLindex® multiplexed library by tag when that same library was also run through **DynaSeq** and **CITE-Seq**.

The three assays must be run in a fixed order, because `multi_tag` reads the DynaSeq output as its reference and the CITE-Seq output as its split source:

```
Step 1  multi_dynaseq   ->  dynaseq/{sample}/outs/     (becomes the 4th mapfile column)
Step 2  multi_citeseq   ->  citeseq/{sample}/03.count_cite/  (becomes --cite_dir)
Step 3  multi_tag       ->  {outdir}/{sample}/05.split_tag/  (cite/ and dynaseq/)
```

For the complete description of the tag assay itself — its pipeline steps, the SNR/Otsu tag-assignment algorithms, and the full argument list of every split option — see [multi_tag.md](./assay/multi_tag.md).

---

## Step 1 — Run DynaSeq first

DynaSeq must run before CITE-Seq. Its output directory is the cell-barcode reference that both later steps consume.

```bash
$ cat ./dynaseq.mapfile
fastq_prefix1	/path/to/fastq	{sample}

$ cat ./run_dynaseq.sh
multi_dynaseq \
  --mapfile ./dynaseq.mapfile \
  --genomeDir /path/to/genome \
  --thread 16 \
  --mod shell

$ sh run_dynaseq.sh
$ bash ./shell/{sample}.sh
```

Output:

```
/path/to/analysis/dynaseq/{sample}/outs/{sample}.h5ad
/path/to/analysis/dynaseq/{sample}/outs/labeled/
/path/to/analysis/dynaseq/{sample}/outs/unlabeled/
```

These three entries are exactly what `multi_tag --split_dynaseq` validates later.

See [multi_dynaseq.md](./assay/multi_dynaseq.md) for the full argument list (genome preparation with `celescope rna mkref`, `--control`, and the optional forced cell number in the 4th column of the DynaSeq mapfile).

---

## Step 2 — Run CITE-Seq, using the DynaSeq directory as the 4th mapfile column

The 4th column of the CITE-Seq mapfile is the scRNA-Seq reference directory. Fill it with the **DynaSeq** directory from Step 1, so that CITE-Seq counts are called on exactly the same cell barcodes.

```bash
$ cat ./citeseq.mapfile
citeseq	/path/to/fastq	{sample}	/path/to/analysis/dynaseq/{sample}

$ cat ./run_citeseq.sh
multi_citeseq \
  --mapfile ./citeseq.mapfile \
  --barcode_fasta ./TotalSeq_barcode.fasta \
  --fq_pattern L21C15 \
  --thread 16 \
  --mod shell

$ sh run_citeseq.sh
$ bash ./shell/{sample}.sh
```

Output:

```
/path/to/analysis/citeseq/{sample}/03.count_cite/{sample}_citeseq.mtx.gz
```

This file is a protein × cell TSV matrix. The `03.count_cite` directory is the value for `--cite_dir` in Step 3.

See [multi_citeseq.md](./assay/multi_citeseq.md) for the full argument list and the protein barcode FASTA format.

---

## Step 3 — Run multi_tag with both split options

The 4th column of the tag mapfile is the **DynaSeq** directory again — the same value used as the CITE-Seq `match_dir` in Step 2. `multi_tag` forwards it as `--match_dir` to `count_tag`, `analysis_tag` and `split_tag`.

```bash
$ cat ./tag.mapfile
tag	/path/to/fastq	{sample}	/path/to/analysis/dynaseq/{sample}

$ cat ./run_tag.sh
multi_tag \
  --mapfile ./tag.mapfile \
  --barcode_fasta ./CLindex_TAG.fasta \
  --fq_pattern L25C15 \
  --outdir ./out \
  --thread 16 \
  --split_cite \
  --cite_dir /path/to/analysis/citeseq/{sample}/03.count_cite \
  --split_dynaseq \
  --mod shell

$ sh run_tag.sh
$ bash ./shell/{sample}.sh
```


### Arguments that matter here

`--split_cite`
Split the CITE-Seq UMI matrix by tag. Requires `--cite_dir`.

`--cite_dir`
The CITE-Seq directory from Step 2. Must exist, and must contain `{sample}_citeseq.mtx.gz` either directly in it or one level down (`{cite_dir}/*/{sample}_citeseq.mtx.gz`). `multi_tag` validates the directory at script-generation time and raises
`--cite_dir does not exist: ...` if it is missing.

`--split_dynaseq`
Split the DynaSeq labeled/unlabeled matrices by tag and add a `tag` column to the `obs` of the DynaSeq h5ad. There is **no** `--dynaseq_dir`: the DynaSeq directory is taken directly from the 4th mapfile column. `multi_tag` validates that the column contains `outs/{sample}.h5ad`, `outs/labeled/` and `outs/unlabeled/` and raises
`--match_dir is not a dynaseq directory: ...` otherwise.

### Output

```
./out/{sample}/05.split_tag/cite/{tag}_citeseq.mtx.gz
./out/{sample}/05.split_tag/dynaseq/{sample}.h5ad
./out/{sample}/05.split_tag/dynaseq/{tag}_labeled_filtered/
./out/{sample}/05.split_tag/dynaseq/{tag}_unlabeled_filtered/
```

See the `split_tag` sections of [multi_tag.md](./assay/multi_tag.md) for the format and content of each output file.