#!/usr/bin/env python3

import argparse
import csv
import re
import sys
import time
import requests

from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


BASE_URL = "https://rest.ensembl.org"
SPECIES = "homo_sapiens"

# Three-letter to one-letter amino acid codes
AA3_TO_1 = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Ter": "*",
}


def make_session():
    session = requests.Session()

    retry = Retry(
        total=5,
        backoff_factor=1,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
    )

    session.mount("https://", HTTPAdapter(max_retries=retry))
    session.headers.update(
        {
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "hotspot-to-bed/1.0",
        }
    )

    return session


SESSION = make_session()


def api_get(endpoint):
    url = BASE_URL + endpoint

    response = SESSION.get(url, timeout=60)
    response.raise_for_status()

    return response.json()


def parse_mutation(mutation):
    """
    Accept:
        R882H
        Arg882His
        p.Arg882His

    Return:
        reference amino acid, position, alternate amino acid
    """

    mutation = mutation.strip()
    mutation = mutation.removeprefix("p.")

    match = re.fullmatch(r"([A-Za-z]{1,3})([0-9]+)([A-Za-z]{1,3})", mutation)

    if not match:
        raise ValueError(f"Invalid mutation: {mutation}")

    ref, position, alt = match.groups()

    def normalize(aa):
        if len(aa) == 1:
            return aa.upper()

        return AA3_TO_1.get(aa.capitalize())

    ref = normalize(ref)
    alt = normalize(alt)

    if ref is None or alt is None:
        raise ValueError(f"Unknown amino acid: {mutation}")

    return ref, int(position), alt


def strip_version(transcript_id):
    """
    ENSEMBL REST /lookup/id/ does not accept versioned accessions
    (e.g. ENST00000321117.10) and returns HTTP 400 "ID not found".
    Keep the stable accession without the version suffix.
    """

    return transcript_id.split(".", 1)[0]


def get_gene_info(gene):
    """
    Retrieve gene ID and canonical transcript.
    """

    data = api_get(f"/lookup/symbol/{SPECIES}/{gene}")

    if data.get("assembly_name") != "GRCh38":
        raise ValueError(f"Unexpected assembly: {data.get('assembly_name')}")

    transcript = data.get("canonical_transcript")

    if not transcript:
        raise ValueError(f"No canonical transcript found for {gene}")

    return {
        "gene_id": data["id"],
        "transcript_id": strip_version(transcript),
        "chromosome": data["seq_region_name"],
        "gene_strand": data["strand"],
    }


def get_translation_id(transcript_id):
    """
    Retrieve protein translation ID from transcript.
    """

    data = api_get(f"/lookup/id/{transcript_id}?expand=1")

    translation = data.get("Translation")

    if not translation:
        raise ValueError(f"No protein translation for {transcript_id}")

    return translation["id"]


def get_protein_sequence(translation_id):
    """
    Retrieve the reference protein sequence.
    """

    data = api_get(f"/sequence/id/{translation_id}?type=protein")

    return data["seq"]


def map_protein_position(translation_id, position):
    """
    Map one amino acid position to genomic coordinates.

    Ensembl protein coordinates are 1-based.
    The mapping can contain multiple genomic segments
    if a codon crosses an exon boundary.
    """

    data = api_get(f"/map/translation/{translation_id}/" f"{position}..{position}")

    mappings = data.get("mappings", [])

    if not mappings:
        raise ValueError(f"No genomic mapping for protein position {position}")

    results = []

    for item in mappings:
        # ENSEMBL /map/translation/ returns the genomic coordinates
        # directly on each mapping item. Older payloads nested them
        # under a "mapped" key, so support both layouts.
        mapping = item.get("mapped", item)

        chromosome = mapping["seq_region_name"]
        start = int(mapping["start"])
        end = int(mapping["end"])
        strand = int(mapping["strand"])

        # Ensembl: 1-based, closed
        # BED: 0-based, half-open
        bed_start = start - 1
        bed_end = end

        results.append(
            {
                "chromosome": chromosome,
                "start": bed_start,
                "end": bed_end,
                "strand": "+" if strand == 1 else "-",
            }
        )

    return results


def process_hotspot(gene, mutation):
    ref, position, alt = parse_mutation(mutation)

    gene_info = get_gene_info(gene)

    translation_id = get_translation_id(gene_info["transcript_id"])

    protein = get_protein_sequence(translation_id)

    if position < 1 or position > len(protein):
        raise ValueError(
            f"{gene} position {position} exceeds " f"protein length {len(protein)}"
        )

    actual_aa = protein[position - 1]

    if actual_aa != ref:
        raise ValueError(
            f"Reference amino acid mismatch: "
            f"{gene} {mutation}; "
            f"expected {ref}, found {actual_aa} "
            f"in {translation_id}"
        )

    mappings = map_protein_position(translation_id, position)

    # A complete codon must contain exactly 3 genomic bases.
    total_bases = sum(x["end"] - x["start"] for x in mappings)

    if total_bases != 3:
        raise ValueError(f"Expected 3 mapped bases, got {total_bases}")

    # Sort genomic segments by coordinate.
    mappings.sort(key=lambda x: (x["chromosome"], x["start"]))

    return {
        "gene": gene,
        "mutation": mutation,
        "gene_id": gene_info["gene_id"],
        "transcript_id": gene_info["transcript_id"],
        "translation_id": translation_id,
        "protein_position": position,
        "reference_aa": ref,
        "alternate_aa": alt,
        "mappings": mappings,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Convert protein hotspots to GRCh38 BED"
    )

    parser.add_argument(
        "-i", "--input", required=True, help="Input file: gene mutation"
    )

    parser.add_argument("-o", "--output", default="hotspots", help="Output prefix")

    args = parser.parse_args()

    bed_file = args.output + ".bed"
    report_file = args.output + ".tsv"
    error_file = args.output + ".errors.tsv"

    bed_records = []
    report_records = []
    error_records = []

    with open(args.input) as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()

            if not line or line.startswith("#"):
                continue

            fields = line.split()

            if len(fields) != 2:
                error_records.append([line, "Expected: gene mutation"])
                continue

            gene, mutation = fields

            try:
                result = process_hotspot(gene, mutation)

                for i, mapping in enumerate(result["mappings"], 1):
                    name = f"{gene}_{mutation}"

                    bed_records.append(
                        [
                            "chr" + mapping["chromosome"]
                            if not mapping["chromosome"].startswith("chr")
                            else mapping["chromosome"],
                            mapping["start"],
                            mapping["end"],
                            name,
                            0,
                            mapping["strand"],
                        ]
                    )

                report_records.append(
                    [
                        gene,
                        mutation,
                        result["gene_id"],
                        result["transcript_id"],
                        result["translation_id"],
                        result["protein_position"],
                        result["reference_aa"],
                        result["alternate_aa"],
                        "OK",
                    ]
                )

                print(
                    f"[OK] {gene} {mutation}: "
                    f"{len(result['mappings'])} BED segment(s)"
                )

            except Exception as exc:
                print(f"[ERROR] {gene} {mutation}: {exc}", file=sys.stderr)

                error_records.append([f"{gene} {mutation}", str(exc)])

            time.sleep(0.1)

    # Write BED
    with open(bed_file, "w") as out:
        for record in sorted(bed_records, key=lambda x: (x[0], int(x[1]), int(x[2]))):
            out.write("\t".join(map(str, record)) + "\n")

    # Write audit report
    with open(report_file, "w") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(
            [
                "gene",
                "mutation",
                "gene_id",
                "transcript_id",
                "translation_id",
                "protein_position",
                "reference_aa",
                "alternate_aa",
                "status",
            ]
        )
        writer.writerows(report_records)

    # Write errors
    with open(error_file, "w") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["input", "error"])
        writer.writerows(error_records)

    print("\nFinished.")
    print(f"BED:    {bed_file}")
    print(f"Report: {report_file}")
    print(f"Errors: {error_file}")


if __name__ == "__main__":
    main()
