"""
split scRNA-Seq fastq file(01.barcode/{sample}_2.fq)
"""

import glob
import os
import itertools
from collections import OrderedDict, defaultdict, namedtuple
import sys
import subprocess
import h5py
import scipy.sparse as sp_sparse

import pysam
import pandas as pd
import numpy as np
import scanpy as sc

from celescope.tools import utils
from celescope.tools.step import Step, s_common
from celescope.tools.__init__ import FILTERED_MATRIX_DIR_SUFFIX, OUTS_DIR
from celescope.__init__ import HELP_DICT
from celescope.dynaseq.__init__ import DYNA_MATRIX_DIR_SUFFIX
from celescope.tools.matrix import CountMatrix
from celescope.tools.plotly_plot import Umap_plot


CHAIN = {"TCR": ["TRA", "TRB"], "BCR": ["IGH", "IGL", "IGK"]}
PAIRED_CHAIN = {"TCR": ["TRA_TRB"], "BCR": ["IGK_IGH", "IGL_IGH"]}
FeatureBCMatrix = namedtuple("FeatureBCMatrix", ["ids", "names", "barcodes", "matrix"])


def gen_vj_annotation_metrics(df, seqtype):
    """
    Generate vdj Annotation Metrics from contig annotations file.
    """

    def get_vj_spanning_pair():
        """
        Get Productive V-J Spanning_Pair metric from annotation file
        Return productive chain pair number. eg: TRA/TRB or IGH/IGL, IGH/IGK.
        """
        df_productive = df[df["productive"]]

        if seqtype == "BCR":
            df_chain_heavy = df_productive[(df_productive["chain"] == "IGH")]
            df_chain_light = df_productive[
                (df_productive["chain"] == "IGL") | (df_productive["chain"] == "IGK")
            ]
        else:
            df_chain_heavy = df_productive[df_productive["chain"] == "TRA"]
            df_chain_light = df_productive[df_productive["chain"] == "TRB"]

        for _df in [df_chain_heavy, df_chain_light]:
            _df.drop_duplicates(["barcode"], inplace=True)

        VJ_Spanning_Pair_Cells = pd.merge(
            df_chain_heavy, df_chain_light, on="barcode", how="inner"
        )

        return VJ_Spanning_Pair_Cells.shape[0]

    metric_dict = OrderedDict()
    chains, chain_pairs = CHAIN[seqtype], PAIRED_CHAIN[seqtype]

    metric_dict["Cells match with scRNA-seq analysis"] = len(set(df.barcode))
    metric_dict["Cells With Productive V-J Spanning Pair"] = get_vj_spanning_pair()

    for pair in chain_pairs:
        chain1, chain2 = pair.split("_")[0], pair.split("_")[1]
        cbs1 = set(df[(df["productive"]) & (df["chain"] == chain1)].barcode)
        cbs2 = set(df[(df["productive"]) & (df["chain"] == chain2)].barcode)
        metric_dict[f"Cells With Productive V-J Spanning ({chain1}, {chain2}) Pair"] = (
            len(cbs1.intersection(cbs2))
        )

    for chain in chains:
        metric_dict[f"Cells With {chain} Contig"] = len(
            set(df[df["chain"] == chain].barcode)
        )
        metric_dict[f"Cells With CDR3-annotated {chain} Contig"] = len(
            set(df[(df["chain"] == chain) & (df["cdr3"] != "None")].barcode)
        )
        metric_dict[f"Cells With V-J Spanning {chain} Contig"] = len(
            set(df[(df["full_length"]) & (df["chain"] == chain)].barcode)
        )
        metric_dict[f"Cells With Productive {chain} Contig"] = len(
            set(df[(df["productive"]) & (df["chain"] == chain)].barcode)
        )

    return metric_dict


def gen_clonotypes_table(df, out_clonotypes, seqtype):
    """
    Generate clonotypes.csv file
    """
    df = df[df["productive"]]
    df["chain_cdr3aa"] = df[["chain", "cdr3"]].apply(":".join, axis=1)
    df = df.rename(
        columns={"chain_cdr3aa": "cdr3s_aa", "raw_clonotype_id": "clonotype_id"}
    )
    df = df.dropna(subset=["clonotype_id"])
    df = df.sort_values(
        "clonotype_id", key=lambda x: x.str.lstrip("clonotype").astype(int)
    )

    sort_method = {"TCR": True, "BCR": False}
    cdr3_aa_dict = df.groupby("clonotype_id")["cdr3s_aa"].apply(set).to_dict()
    cdr3_aa_dict = {
        key: ";".join(sorted(list(value), reverse=sort_method[seqtype]))
        for key, value in cdr3_aa_dict.items()
    }
    count_dict = df.groupby("clonotype_id")["barcode"].nunique().to_dict()

    df["frequency"] = df["clonotype_id"].apply(lambda x: count_dict[x])
    df["cdr3s_aa"] = df["clonotype_id"].apply(lambda x: cdr3_aa_dict[x])
    df = df.drop_duplicates("clonotype_id")
    df = df[["clonotype_id", "cdr3s_aa", "frequency"]]

    sum_frequency = df["frequency"].sum()
    df["proportion"] = df["frequency"].apply(lambda x: x / sum_frequency)

    df.to_csv(out_clonotypes, sep=",", index=False)


def get_clonotypes_table(df):
    chains = sorted(set(df["chain"].tolist()))
    res = pd.DataFrame(columns=["barcode"])
    for c in chains:
        df_c = df[df["chain"] == c][["barcode", "aaSeqCDR3", "nSeqCDR3"]]
        df_c = df_c.rename(
            columns={"aaSeqCDR3": f"{c}_aaSeqCDR3", "nSeqCDR3": f"{c}_nSeqCDR3"}
        )
        res = pd.merge(res, df_c, on="barcode", how="outer").fillna("NaN")
    group_l = res.columns.tolist()
    group_l.remove("barcode")
    clonotypes = res.groupby(group_l, as_index=False).agg({"barcode": "count"})
    clonotypes = clonotypes.rename(columns={"barcode": "barcode_count"})
    sum_cb = clonotypes["barcode_count"].sum()
    clonotypes["percent"] = clonotypes["barcode_count"].apply(
        lambda x: round(x / sum_cb, 2)
    )
    clonotypes["clonetype_ID"] = [i for i in range(1, clonotypes.shape[0] + 1)]
    group_l.insert(0, "clonetype_ID")
    group_l.append("barcode_count")
    group_l.append("percent")
    clonotypes = clonotypes.reindex(columns=group_l)
    if chains[0].startswith("TR"):
        return clonotypes, "TCR"
    elif chains[0].startswith("IG"):
        return clonotypes, "BCR"


def read_10X_h5(filename):
    """Read 10X HDF5 files, support both gene expression and peaks."""
    with h5py.File(filename, "r") as f:
        if "matrix" not in f:
            print("Matrix group does not exist in this file.")
            return None

        group = f["matrix"]

        # features
        feature_group = group["features"]
        ids = feature_group["id"][()].astype(str)
        names = feature_group["name"][()].astype(str)

        # barcodes
        barcodes = group["barcodes"][()].astype(str)

        # 稀疏矩阵数据 (CSC)
        data = group["data"][()]
        indices = group["indices"][()]
        indptr = group["indptr"][()]
        shape = group["shape"][()]

        matrix = sp_sparse.csc_matrix((data, indices, indptr), shape=shape)

        return FeatureBCMatrix(ids, names, barcodes, matrix)


def write_10X_h5(
    filename, matrix, features, barcodes, genome="GRCh38", datatype="Peak"
):
    """Write 10X HDF5 files, support both gene expression and peaks."""
    f = h5py.File(filename, "w")
    if datatype == "Peak":
        M = sp_sparse.csc_matrix(matrix, dtype=np.int32)
    else:
        M = sp_sparse.csc_matrix(matrix, dtype=np.float32)
    B = np.array(barcodes, dtype="|S200")
    P = np.array(features, dtype="|S100")
    GM = np.array([genome] * len(features), dtype="|S10")
    FT = np.array([datatype] * len(features), dtype="|S100")
    AT = np.array(["genome"], dtype="|S10")
    mat = f.create_group("matrix")
    mat.create_dataset("barcodes", data=B)
    mat.create_dataset("data", data=M.data)
    mat.create_dataset("indices", data=M.indices)
    mat.create_dataset("indptr", data=M.indptr)
    mat.create_dataset("shape", data=M.shape)
    fet = mat.create_group("features")
    fet.create_dataset("_all_tag_keys", data=AT)
    fet.create_dataset("feature_type", data=FT)
    fet.create_dataset("genome", data=GM)
    fet.create_dataset("id", data=P)
    fet.create_dataset("name", data=P)
    f.close()


class Split_tag(Step):
    """
    ## Features
    - Split scRNA-Seq fastq according to tag assignment.

    ## Output
    - `matrix/` Matrix files of each tag.(Optional)
    - `cite/{tag}_citeseq.mtx.gz` Cite-seq UMI matrix of each tag.(Optional)
    - `fastq/` Fastq files of each tag.(Optional)
    - `dynaseq/{sample}.h5ad` Dynaseq h5ad file with a `tag` column in `obs`.(Optional)
    - `dynaseq/{tag}_labeled_feature_bc_matrix/` Labeled matrix files of each tag.(Optional)
    - `dynaseq/{tag}_unlabeled_feature_bc_matrix/` Unlabeled matrix files of each tag.(Optional)
    """

    def __init__(self, args, display_title=None):
        Step.__init__(self, args, display_title=display_title)
        if not (
            args.split_matrix
            or args.split_bam
            or args.split_fastq
            or args.split_vdj
            or args.split_fl_vdj
            or args.split_atac
            or args.split_cite
            or args.split_dynaseq
        ):
            return

        # set
        df_umi_tag = pd.read_csv(args.umi_tag_file, sep="\t", index_col=0)
        df_umi_tag = df_umi_tag.rename_axis("barcode").reset_index()
        self.tag_barcode_dict = {
            tag: set(row["barcode"].tolist()) for tag, row in df_umi_tag.groupby("tag")
        }

        if args.split_matrix:
            self.matrix_outdir = f"{args.outdir}/matrix/"
            if utils.check_arg_not_none(args, "match_dir"):
                matrix_dir = utils.get_matrix_dir_from_match_dir(args.match_dir)
            elif utils.check_arg_not_none(args, "matrix_dir"):
                matrix_dir = args.matrix_dir
            else:
                raise ValueError("--match_dir or --matrix_dir is required.")
            self.count_matrix = CountMatrix.from_matrix_dir(matrix_dir)

        if args.split_bam:
            if not utils.check_arg_not_none(args, "bam_file"):
                sys.exit("must provide --bam_file to use --split_bam")
            self.bam_outdir = f"{args.outdir}/bam/"
            utils.check_mkdir(self.bam_outdir)

        if args.split_fastq:
            self.rna_fq_file = glob.glob(f"{args.match_dir}/*barcode/*_2.fq*")[0]

            fastq_outdir = f"{args.outdir}/fastqs/"
            os.system(f"mkdir -p {fastq_outdir}")

            self.r2_fastq_files_handle = {}
            self.r1_fastq_files_handle = {}
            for tag in self.tag_barcode_dict:
                r2_fastq_file_name = f"{fastq_outdir}/{tag}_2.fq"
                self.r2_fastq_files_handle[tag] = open(r2_fastq_file_name, "w")
                r1_fastq_file_name = f"{fastq_outdir}/{tag}_1.fq"
                self.r1_fastq_files_handle[tag] = open(r1_fastq_file_name, "w")

            self.tag_read_index_dict = defaultdict(set)

        if args.split_vdj:
            self.cell_confident_vdj = glob.glob(
                f"{args.vdj_dir}/*count_vdj/*cell_confident.tsv*"
            )[0]

            self.vdj_outdir = f"{args.outdir}/vdj/"
            if not os.path.exists(self.vdj_outdir):
                os.system(f"mkdir -p {self.vdj_outdir}")

        if args.split_fl_vdj:
            self.fl_vdj_outdir = f"{args.outdir}/fl_vdj/"
            if not os.path.exists(self.fl_vdj_outdir):
                os.system(f"mkdir -p {self.fl_vdj_outdir}")

            self.anno_file = glob.glob(
                f"{args.vdj_dir}/04.summarize/*filtered_contig*.csv"
            )[0]
            self.fasta_file = glob.glob(
                f"{args.vdj_dir}/04.summarize/*filtered_contig*.fasta"
            )[0]

        if args.split_atac:
            self.atac_outdir = f"{args.outdir}/atac"
            if not os.path.exists(self.atac_outdir):
                os.system(f"mkdir -p {self.atac_outdir}")
            self.fragment = glob.glob(f"{args.atac_dir}/outs/fragments*.tsv.gz")[0]
            self.cell_qc = glob.glob(f"{args.atac_dir}/outs/cell_qc_metrics.tsv")[0]
            self.peak_count = glob.glob(
                f"{args.atac_dir}/outs/*_filtered_peak_count.h5"
            )[0]
            self.umap_coord = glob.glob(f"{args.atac_dir}/outs/umap_coord.tsv")[0]

        if args.split_cite:
            if not utils.check_arg_not_none(args, "cite_dir"):
                sys.exit("must provide --cite_dir to use --split_cite")
            if not os.path.isdir(args.cite_dir):
                sys.exit(f"--cite_dir does not exist: {args.cite_dir}")
            self.cite_outdir = f"{args.outdir}/cite/"
            utils.check_mkdir(self.cite_outdir)
            cite_mtx_list = []
            for pattern in (
                f"{args.cite_dir}/{OUTS_DIR}/{args.sample}_citeseq.mtx.gz",
                f"{args.cite_dir}/*/{args.sample}_citeseq.mtx.gz",
            ):
                cite_mtx_list = sorted(glob.glob(pattern))
                if cite_mtx_list:
                    break
            if not cite_mtx_list:
                sys.exit(
                    f"No citeseq matrix found in {args.cite_dir}: "
                    f"expected {args.sample}_citeseq.mtx.gz "
                    f"(run celescope citeseq first)"
                )
            self.cite_mtx = cite_mtx_list[0]

        if args.split_dynaseq:
            if not utils.check_arg_not_none(args, "dynaseq_dir"):
                sys.exit("must provide --dynaseq_dir to use --split_dynaseq")
            if not os.path.isdir(args.dynaseq_dir):
                sys.exit(f"--dynaseq_dir does not exist: {args.dynaseq_dir}")
            self.dynaseq_outdir = f"{args.outdir}/dynaseq/"
            utils.check_mkdir(self.dynaseq_outdir)
            self.dynaseq_outs = f"{args.dynaseq_dir}/{OUTS_DIR}"
            self.dynaseq_h5ad = f"{self.dynaseq_outs}/{args.sample}.h5ad"
            if not os.path.isfile(self.dynaseq_h5ad):
                sys.exit(
                    f"No dynaseq h5ad found: {self.dynaseq_h5ad} "
                    f"(run celescope dynaseq first)"
                )
            self.dynaseq_matrix_dirs = {
                suffix: f"{self.dynaseq_outs}/{suffix}"
                for suffix in DYNA_MATRIX_DIR_SUFFIX
            }
            for suffix, matrix_dir in self.dynaseq_matrix_dirs.items():
                if not os.path.isdir(matrix_dir):
                    sys.exit(
                        f"No dynaseq {suffix} matrix found: {matrix_dir} "
                        f"(run celescope dynaseq first)"
                    )

    @utils.add_log
    def write_r2_fastq_files(self):
        read_num = 0
        with pysam.FastxFile(self.rna_fq_file, "r") as rna_fq:
            for read in rna_fq:
                read_num += 1
                attr = read.name.strip("@").split(":")
                barcode = attr[0]
                read_index = int(attr[2])
                for tag in self.tag_barcode_dict:
                    if barcode in self.tag_barcode_dict[tag]:
                        self.tag_read_index_dict[tag].add(read_index)
                        self.r2_fastq_files_handle[tag].write(str(read) + "\n")

                if read_num % 1000000 == 0:
                    self.write_r2_fastq_files.logger.info(f"{read_num} done")

        for tag in self.r2_fastq_files_handle:
            self.r2_fastq_files_handle[tag].close()

    @utils.add_log
    def write_r1_fastq_files(self):
        file_handles = [pysam.FastxFile(r1, "r") for r1 in self.args.R1_read.split(",")]
        r1_read = itertools.chain(*file_handles)
        for read_index, read in enumerate(r1_read, start=1):
            for tag in self.tag_read_index_dict:
                if read_index in self.tag_read_index_dict[tag]:
                    self.r1_fastq_files_handle[tag].write(str(read) + "\n")

        for r1 in file_handles:
            r1.close()
        for tag in self.r1_fastq_files_handle:
            self.r1_fastq_files_handle[tag].close()

    @utils.add_log
    def split_matrix(self):
        for tag in self.tag_barcode_dict:
            tag_barcodes = list(self.tag_barcode_dict[tag])
            raw_barcodes = self.count_matrix.get_barcodes()
            tag_barcodes_indices = [
                raw_barcodes.index(barcode) for barcode in tag_barcodes
            ]
            tag_barcodes_indices.sort()
            slice_matrix = self.count_matrix.slice_matrix(tag_barcodes_indices)

            tag_matrix_dir = f"{self.matrix_outdir}/{tag}_{FILTERED_MATRIX_DIR_SUFFIX}/"
            slice_matrix.to_matrix_dir(tag_matrix_dir)

    @utils.add_log
    def split_bam(self):
        barcode_tag_dict = {}
        tags = self.tag_barcode_dict.keys()
        for tag in tags:
            for barcode in self.tag_barcode_dict[tag]:
                barcode_tag_dict[barcode] = tag

        with pysam.AlignmentFile(self.args.bam_file, "r") as bam_in:
            bam_handle_dict = {}
            for tag in tags:
                bam_file = f"{self.bam_outdir}/{tag}.bam"
                bam_handle_dict[tag] = pysam.AlignmentFile(
                    bam_file, "wb", header=bam_in.header
                )

            for seg in bam_in:
                if not seg.has_tag("XT"):
                    continue
                barcode = seg.get_tag("CB")
                if barcode in barcode_tag_dict:
                    tag = barcode_tag_dict[barcode]
                    bam_handle_dict[tag].write(seg)

        for h in bam_handle_dict.values():
            h.close()

    @utils.add_log
    def split_vdj(self):
        df_vdj = pd.read_csv(self.cell_confident_vdj, sep="\t")
        for tag in self.tag_barcode_dict:
            tag_barcodes = list(self.tag_barcode_dict[tag])
            temp = df_vdj[df_vdj.barcode.isin(tag_barcodes)]
            if not temp.empty:
                clonotypes, seqtype = get_clonotypes_table(temp)
                temp.to_csv(
                    f"{self.vdj_outdir}/{tag}_{seqtype}_cell_confident.tsv",
                    sep="\t",
                    index=False,
                )
                clonotypes.to_csv(
                    f"{self.vdj_outdir}/{tag}_{seqtype}_clonotypes.tsv",
                    sep="\t",
                    index=False,
                )
            else:
                continue

    @utils.add_log
    def split_fl_vdj(self):
        df_anno = pd.read_csv(self.anno_file, keep_default_na=False)
        if df_anno.chain[0].startswith("IG"):
            seqtype = "BCR"
        else:
            seqtype = "TCR"

        for tag in self.tag_barcode_dict:
            tag_barcodes = set(self.tag_barcode_dict[tag])
            df_temp = df_anno[df_anno.barcode.isin(tag_barcodes)]
            if not df_temp.empty:
                df_temp.to_csv(
                    f"{self.fl_vdj_outdir}/{tag}_{seqtype}_contig_annotations.csv",
                    sep=",",
                    index=False,
                )
                fasta_temp = open(
                    f"{self.fl_vdj_outdir}/{tag}_{seqtype}_contig.fasta", "w"
                )
                with pysam.FastxFile(self.fasta_file) as raw_fasta:
                    for entry in raw_fasta:
                        name = entry.name
                        attrs = name.split("_")
                        cb = "_".join(attrs[:3])
                        if cb in tag_barcodes:
                            seq = entry.sequence
                            fasta_temp.write(f">{name}\n{seq}\n")
                fasta_temp.close()

                if "clonotype_id" in df_temp.columns:
                    df_temp = df_temp[
                        df_temp.clonotype_id != ""
                    ]  # del clonotype for trust4
                split_clonotypes = (
                    f"{self.fl_vdj_outdir}/{tag}_{seqtype}_clonotypes.csv"
                )

                gen_clonotypes_table(df_temp, split_clonotypes, seqtype)
                metrics_dict = gen_vj_annotation_metrics(df_temp, seqtype)
                utils.dump_dict_to_json(
                    metrics_dict, f"{self.fl_vdj_outdir}/{tag}_metrics.json"
                )

    @utils.add_log
    def split_atac(self):
        df_fragment = pd.read_csv(
            self.fragment,
            header=None,
            sep="\t",
            names=["chrom", "chromStart", "chromEnd", "barcode", "count"],
        )
        df_cell_qc = pd.read_csv(self.cell_qc, sep="\t")
        peak_count = read_10X_h5(self.peak_count)
        peakmatrix = peak_count.matrix
        features = peak_count.names.tolist()
        barcodes = peak_count.barcodes.tolist()
        if isinstance(features[0], bytes):
            features = [i.decode() for i in features]
        if isinstance(barcodes[0], bytes):
            barcodes = [i.decode() for i in barcodes]
        for tag in self.tag_barcode_dict:
            tag_barcodes = list(self.tag_barcode_dict[tag])
            tag_barcodes = set([item.replace("_", "") for item in tag_barcodes])
            df_fragment_temp = df_fragment[df_fragment.barcode.isin(tag_barcodes)]
            df_cell_qc_temp = df_cell_qc[df_cell_qc.barcode.isin(tag_barcodes)]
            if not df_cell_qc_temp.empty:
                df_cell_qc_temp.to_csv(
                    f"{self.atac_outdir}/{tag}_cell_qc_metrics.tsv",
                    sep="\t",
                    index=False,
                )

            if not df_fragment_temp.empty:
                df_fragment_temp.to_csv(
                    f"{self.atac_outdir}/{tag}_fragments.tsv",
                    sep="\t",
                    index=False,
                    header=None,
                )
                cmd = (
                    f"bgzip -c {self.atac_outdir}/{tag}_fragments.tsv > {self.atac_outdir}/{tag}_fragments.tsv.gz;"
                    f"tabix -p bed {self.atac_outdir}/{tag}_fragments.tsv.gz;"
                    f"rm {self.atac_outdir}/{tag}_fragments.tsv"
                )
                subprocess.check_call(cmd, shell=True)

            filtered_barcodes = list(set(barcodes).intersection(tag_barcodes))
            if filtered_barcodes:
                filename = f"{self.atac_outdir}/{tag}_peak_count.h5"
                barcode_arr = np.asarray(barcodes).astype(str)
                mask = np.isin(barcode_arr, list(map(str, filtered_barcodes)))

                passed_cell_matrix = peakmatrix[:, mask]
                passed_barcodes = barcode_arr[mask].tolist()
                passed_peaks = list(features)

                write_10X_h5(
                    filename,
                    matrix=passed_cell_matrix,
                    features=passed_peaks,
                    barcodes=passed_barcodes,
                    datatype="Peak",
                )

    @utils.add_log
    def plot_atac_umap(self):
        df_umap = pd.read_csv(self.umap_coord, sep="\t")
        df_umap = df_umap.rename(columns={"Unnamed: 0": "barcode"})
        barcode_to_tag = {
            bc: tag
            for tag, barcodes in self.tag_barcode_dict.items()
            for bc in barcodes
        }
        df_umap["tag"] = df_umap["barcode"].map(barcode_to_tag)
        umap_cluster = Umap_plot(df_umap, "cluster")
        umap_tag = Umap_plot(df_umap, "tag")
        umap_cluster.get_plotly_div()
        umap_tag.get_plotly_div()
        umap_cluster._fig.write_html(f"{self.atac_outdir}/umap_cluster.html")
        umap_tag._fig.write_html(f"{self.atac_outdir}/umap_tag.html")

    def split_cite(self):
        df_cite = pd.read_csv(self.cite_mtx, sep="\t", index_col=0)
        for tag in self.tag_barcode_dict:
            tag_barcodes = sorted(
                barcode
                for barcode in self.tag_barcode_dict[tag]
                if barcode in df_cite.columns
            )
            if not tag_barcodes:
                continue
            df_cite[tag_barcodes].to_csv(
                f"{self.cite_outdir}/{tag}_citeseq.mtx.gz",
                sep="\t",
                compression="gzip",
            )

    @utils.add_log
    def split_dynaseq(self):
        barcode_tag_dict = {}
        for tag, barcodes in self.tag_barcode_dict.items():
            for barcode in barcodes:
                barcode_tag_dict[barcode] = tag

        adata = sc.read_h5ad(self.dynaseq_h5ad)
        adata.obs["tag"] = [
            barcode_tag_dict.get(barcode, "Undetermined") for barcode in adata.obs_names
        ]

        out_h5ad = f"{self.dynaseq_outdir}/{self.sample}.h5ad"
        adata.write(out_h5ad)

        for suffix, matrix_dir in self.dynaseq_matrix_dirs.items():
            dynaseq_matrix = CountMatrix.from_matrix_dir(matrix_dir)
            for tag in self.tag_barcode_dict:
                tag_barcodes = list(self.tag_barcode_dict[tag])
                tag_matrix = dynaseq_matrix.slice_matrix_bc(tag_barcodes)
                if tag_matrix is None:
                    continue
                out_matrix_dir = f"{self.dynaseq_outdir}/{tag}_{suffix}_{FILTERED_MATRIX_DIR_SUFFIX}/"
                tag_matrix.to_matrix_dir(out_matrix_dir)

    @utils.add_log
    def run(self):
        if self.args.split_matrix:
            self.split_matrix()
        if self.args.split_bam:
            self.split_bam()
        if self.args.split_fastq:
            self.write_r2_fastq_files()
            self.write_r1_fastq_files()
        if self.args.split_vdj:
            self.split_vdj()
        if self.args.split_fl_vdj:
            self.split_fl_vdj()
        if self.args.split_atac:
            self.split_atac()
            self.plot_atac_umap()
        if self.args.split_cite:
            self.split_cite()
        if self.args.split_dynaseq:
            self.split_dynaseq()


def split_tag(args):
    with Split_tag(args) as runner:
        runner.run()


def get_opts_split_tag(parser, sub_program):
    parser.add_argument(
        "--split_fastq",
        help="If used, will split scRNA-Seq fastq file according to tag assignment.",
        action="store_true",
    )
    parser.add_argument(
        "--split_matrix",
        help="If used, will split scRNA-Seq matrix file according to tag assignment.",
        action="store_true",
    )
    parser.add_argument(
        "--split_bam",
        help="If used, will split scRNA-Seq featureCounts bam file according to tag assignment. Use together with --bam_file",
        action="store_true",
    )
    parser.add_argument("--bam_file", help="scRNA-Seq bam file to split.")
    parser.add_argument(
        "--split_vdj",
        help="If used, will split scRNA-Seq vdj count file according to tag assignment.",
        action="store_true",
    )
    parser.add_argument(
        "--split_fl_vdj",
        help="If used, will split scRNA-Seq full-length vdj annotation, fasta, clonotypes file according to tag assignment.",
        action="store_true",
    )
    parser.add_argument(
        "--vdj_dir",
        help="Match celescope vdj directory. Required when --split_vdj or --split_fl_vdj is specified.",
    )
    parser.add_argument(
        "--split_atac",
        help="If used, will split scRNA-Seq atac cell_qc, peak-count h5, fragment file according to tag assignment.",
        action="store_true",
    )
    parser.add_argument(
        "--atac_dir",
        help="Match celescope atac directory. Required when --split_atac is specified.",
    )
    parser.add_argument(
        "--split_cite",
        help="If used, will split scRNA-Seq cite-seq UMI matrix according to tag assignment.",
        action="store_true",
    )
    parser.add_argument(
        "--cite_dir",
        help="Match celescope citeseq directory. Required when --split_cite is specified.",
    )
    parser.add_argument(
        "--split_dynaseq",
        help="If used, will split scRNA-Seq dynaseq labeled and unlabeled matrix according to tag assignment, and add a `tag` column to the obs of the dynaseq h5ad file. The h5ad file is not split.",
        action="store_true",
    )
    parser.add_argument(
        "--dynaseq_dir",
        help="Match celescope dynaseq directory. Required when --split_dynaseq is specified.",
    )
    if sub_program:
        parser.add_argument("--umi_tag_file", help="UMI tag file.", required=True)
        parser.add_argument("--match_dir", help=HELP_DICT["match_dir"])
        parser.add_argument(
            "--matrix_dir", help="Match celescope scRNA-Seq matrix directory."
        )
        parser.add_argument("--R1_read", help="R1 read path.")
        s_common(parser)
