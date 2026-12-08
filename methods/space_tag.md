#### Tag Library Structure

Spatial tags were captured in a reaction parallel to the transcriptome and sequenced as an independent library, assigning each spot of the array a tag identity within the same tissue section. Each tag molecule carries a tag barcode identifying it and a unique molecular identifier (UMI).

#### Tag Assignment

Tag libraries were processed with CeleScope v2.15.6 ([https://github.com/singleron-RD/CeleScope](https://github.com/singleron-RD/CeleScope)). Reads were compared with 96 reference tag barcodes, allowing up to two mismatches, and each read was assigned to the best-matching tag; reads matching no reference barcode were classified as invalid and excluded.

#### Tag Quantification

Reads assigned to a tag were collapsed by spot barcode, tag and UMI to remove PCR duplicates. UMI counts were summed per spot and tag to give a spot × tag matrix restricted to the spots recovered for the same tissue section, with zero counts for spots without tag signal. The total tag UMIs and the number of tag-positive spots were summarized as library-level quality metrics.

#### Tag Normalization

Tag abundance was normalized by the transcriptomic depth of the corresponding spot, as tag UMIs per 10,000 spot counts, followed by log1p transformation; this removes the influence of local RNA content and capture efficiency. Raw tag UMI counts were retained alongside the normalized measure.