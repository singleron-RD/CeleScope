import os

from celescope.tag.__init__ import __ASSAY__
from celescope.tools.multi import Multi
from celescope.tools.__init__ import OUTS_DIR
from celescope.dynaseq.__init__ import DYNA_MATRIX_DIR_SUFFIX


class Multi_tag(Multi):
    """
    `multi_tag` is used to analyze Single-cell Multiplexing data generated with CLindex<sup>TM</sup> Sample Multiplexing kits. 
    Before running `multi_tag`, you need to run scRNA-Seq data with CeleScope first.

    ## Usage

    ```
    multi_tag \\
        --mapfile ./tag.mapfile\\
        --barcode_fasta ./tag_barcode.fasta\\
        --fq_pattern L25C15\\
        --split_matrix\\
        --mod shell
    ```

    """

    def mapping_tag(self, sample):
        step = "mapping_tag"
        fq = f'{self.outdir_dic[sample]["barcode"]}/{sample}_2.fq'
        cmd_line = self.get_cmd_line(step, sample)
        cmd = f"{cmd_line} " f"--fq {fq} "
        self.process_cmd(cmd, step, sample, m=5, x=1)

    def count_tag(self, sample):
        step = "count_tag"
        read_count_file = (
            f'{self.outdir_dic[sample]["mapping_tag"]}/{sample}_read_count.tsv'
        )
        cmd_line = self.get_cmd_line(step, sample)
        cmd = (
            f"{cmd_line} "
            f"--match_dir {self.col4_dict[sample]} "
            f"--read_count_file {read_count_file} "
        )
        self.process_cmd(cmd, step, sample, m=5, x=1)

    def analysis_tag(self, sample):
        step = "analysis_tag"
        umi_tag_file = f'{self.outdir_dic[sample]["count_tag"]}/{sample}_umi_tag.tsv'
        cmd_line = self.get_cmd_line(step, sample)
        cmd = (
            f"{cmd_line} "
            f"--match_dir {self.col4_dict[sample]} "
            f"--umi_tag_file {umi_tag_file} "
        )
        self.process_cmd(cmd, step, sample, m=5, x=1)

    def split_tag(self, sample):
        step = "split_tag"
        umi_tag_file = f'{self.outdir_dic[sample]["count_tag"]}/{sample}_umi_tag.tsv'
        cmd_line = self.get_cmd_line(step, sample)
        self.check_cite_dir()
        self.check_dynaseq_dir(self.col4_dict[sample])
        cmd = (
            f"{cmd_line} "
            f"--match_dir {self.col4_dict[sample]} "
            f"--umi_tag_file {umi_tag_file} "
        )
        self.process_cmd(cmd, step, sample, m=5, x=1)

    def check_cite_dir(self):
        if not self.args.split_cite:
            return
        if not self.args.cite_dir:
            raise ValueError("must provide --cite_dir to use --split_cite")
        if not os.path.isdir(self.args.cite_dir):
            raise ValueError(f"--cite_dir does not exist: {self.args.cite_dir}")

    def check_dynaseq_dir(self, match_dir):
        if not self.args.split_dynaseq:
            return
        outs_dir = f"{match_dir}/{OUTS_DIR}"
        labeled_dir = f"{outs_dir}/{DYNA_MATRIX_DIR_SUFFIX[0]}"
        unlabeled_dir = f"{outs_dir}/{DYNA_MATRIX_DIR_SUFFIX[1]}"
        if not (os.path.exists(labeled_dir) and os.path.exists(unlabeled_dir)):
            raise ValueError(
                f"--match_dir is not a dynaseq directory: {match_dir} "
                f"(expected {labeled_dir} and {unlabeled_dir})"
            )


def main():
    multi = Multi_tag(__ASSAY__, min_col=4)
    multi.run()


if __name__ == "__main__":
    main()
