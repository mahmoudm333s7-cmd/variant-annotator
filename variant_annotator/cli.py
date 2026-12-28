"""Command line interface.

Example:

    python -m variant_annotator --vcf data/hbb_variants.vcf \
        --gff data/hbb.gff3 --fasta data/hbb_region.fa --out-prefix out/hbb
"""

import argparse
import os
import sys

from .annotate import annotate_variants, summarize, write_tsv
from .fasta import Reference, offset_from_name, pick_sequence, read_fasta
from .gff import read_annotation
from .vcf import read_vcf, write_vcf


def build_parser():
    parser = argparse.ArgumentParser(
        prog="variant_annotator",
        description="Classify variants against a GFF3 gene model and write an annotated VCF and TSV.",
    )
    parser.add_argument("--vcf", required=True, help="variants to annotate")
    parser.add_argument("--gff", required=True, help="GFF3 gene model")
    parser.add_argument("--fasta", required=True, help="reference sequence the coordinates refer to")
    parser.add_argument("--reference-name", help="name of the sequence in the FASTA, if it holds several")
    parser.add_argument("--seqid", default="11", help="chromosome/contig name used in the VCF and GFF (default 11)")
    parser.add_argument(
        "--offset",
        type=int,
        default=None,
        help=(
            "genomic position of the first base in the FASTA. Default: read from a "
            "name like 11:5224000-5229500, otherwise 0 (the file starts at position 1)"
        ),
    )
    parser.add_argument("--out-prefix", default="out/annotated", help="prefix for the output files")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)

    sequences = read_fasta(args.fasta)
    sequence = pick_sequence(sequences, args.reference_name)
    reference_name = args.reference_name or next(iter(sequences))
    offset = args.offset if args.offset is not None else offset_from_name(reference_name)
    reference = Reference(sequence, offset=offset)
    annotation = read_annotation(args.gff)
    header, variants = read_vcf(args.vcf)

    genes = annotation.get(args.seqid, [])
    transcripts = sum(len(gene.transcripts) for gene in genes)
    print(f"annotation: {len(genes)} gene(s), {transcripts} transcript(s) on {args.seqid}")
    first_base = reference.offset
    print(
        f"reference: {len(reference)} bases from {os.path.basename(args.fasta)}, "
        f"covering positions {first_base}-{reference.offset + len(reference) - 1}"
    )
    print(f"variants: {len(variants)}")

    try:
        records = annotate_variants(variants, annotation, reference, args.seqid)
    except (ValueError, IndexError, KeyError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    for record in records:
        change = record["amino_acid_change"] or "-"
        codon = record["codon_change"] or "-"
        print(
            f"  {record['chrom']}:{record['pos']:<8} {record['id']:<14} "
            f"{record['ref']}>{record['alt']:<3} {record['consequence']:<22} "
            f"{record['gene'] or '-':<6} {codon:<9} {change}"
        )

    print("summary:")
    counts = summarize(records)
    for consequence, count in counts.items():
        print(f"  {consequence:<24} {count}")

    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)
    tsv_path = write_tsv(records, args.out_prefix + "_annotated.tsv")
    vcf_path = write_vcf(variants, records, args.out_prefix + "_annotated.vcf", header=header)
    print(f"wrote {tsv_path}")
    print(f"wrote {vcf_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
