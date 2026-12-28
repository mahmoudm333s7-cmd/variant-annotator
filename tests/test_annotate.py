"""Consequence calls on the bundled HBB variants and on a tiny synthetic gene."""

from pathlib import Path

import pytest

from variant_annotator.annotate import (
    annotate_variants,
    coding_sequence,
    summarize,
    translate,
)
from variant_annotator.fasta import Reference, read_fasta
from variant_annotator.gff import read_annotation
from variant_annotator.vcf import Variant, read_vcf

DATA = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture(scope="module")
def hbb():
    sequence = read_fasta(str(DATA / "hbb_region.fa"))["11:5224000-5229500"]
    reference = Reference(sequence, offset=5224000)
    annotation = read_annotation(str(DATA / "hbb.gff3"))
    _, variants = read_vcf(str(DATA / "hbb_variants.vcf"))
    records = annotate_variants(variants, annotation, reference, "11")
    return {record["id"]: record for record in records}


def test_coding_sequence_translates_to_the_beta_globin_protein(hbb):
    sequence = read_fasta(str(DATA / "hbb_region.fa"))["11:5224000-5229500"]
    reference = Reference(sequence, offset=5224000)
    gene = read_annotation(str(DATA / "hbb.gff3"))["11"][0]
    transcript = next(iter(gene.transcripts.values()))
    cds = coding_sequence(transcript, reference)
    assert len(cds) == 444
    protein = "".join(translate(cds[i : i + 3]) for i in range(0, len(cds), 3))
    assert protein.startswith("MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFF")
    assert protein.endswith("*")


def test_sickle_variant_is_a_missense_change_in_codon_seven(hbb):
    record = hbb["rs334"]
    assert record["consequence"] == "missense_variant"
    assert record["gene"] == "HBB"
    assert record["codon_number"] == 7
    assert record["codon_change"] == "GAG>GTG"
    assert record["amino_acid_change"] == "Glu>Val"


def test_nonsense_variant(hbb):
    record = hbb["rs35291591"]
    assert record["consequence"] == "stop_gained"
    assert record["amino_acid_change"] == "Tyr>Stop"


def test_synonymous_variant(hbb):
    record = hbb["rs1268853687"]
    assert record["consequence"] == "synonymous_variant"
    assert record["amino_acid_change"] == "Leu>Leu"


def test_intron_and_untranslated_regions(hbb):
    assert hbb["rs777028217"]["consequence"] == "intron_variant"
    assert hbb["rs1847517758"]["consequence"] == "3_prime_UTR_variant"
    assert hbb["rs1847589920"]["consequence"] == "5_prime_UTR_variant"


def test_variants_outside_the_gene_are_intergenic(hbb):
    assert hbb["rs1847494081"]["consequence"] == "intergenic_variant"
    assert hbb["rs1847494116"]["consequence"] == "intergenic_variant"


def test_summary_counts_every_alt_allele(hbb):
    counts = summarize(list(hbb.values()))
    assert sum(counts.values()) == len(hbb) == 9


def test_tiny_plus_strand_gene(tmp_path):
    """A hand built gene: ATG GCT AAA TTT GGG CCC TAA, on the plus strand."""
    sequence = "ATGGCTAAATTTGGGCCCTAA" + "A" * 36
    reference = Reference(sequence, offset=1)
    gff = tmp_path / "tiny.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g1;Name=TINY\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\texon\t1\t21\t.\t+\t.\tID=e1;Parent=t1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))

    def call(pos, ref, alt):
        variant = Variant(chrom="chr1", pos=pos, id=f"v{pos}", ref=ref, alts=[alt])
        return annotate_variants([variant], annotation, reference, "chr1")[0]

    # codon 2 GCT -> GCA: alanine either way
    assert call(6, "T", "A")["consequence"] == "synonymous_variant"
    # codon 3 AAA -> TAA: a stop appears
    assert call(7, "A", "T")["consequence"] == "stop_gained"
    # codon 2 GCT -> ACT: alanine becomes threonine
    assert call(4, "G", "A")["consequence"] == "missense_variant"
    # codon 7 TAA -> CAA: the stop is lost
    assert call(19, "T", "C")["consequence"] == "stop_lost"
    # codon 1 ATG -> ACG: the start codon is gone
    assert call(2, "T", "C")["consequence"] == "start_lost"
    # a variant outside the gene
    assert call(40, "A", "G")["consequence"] == "intergenic_variant"


def test_reference_mismatch_is_rejected(tmp_path):
    sequence = "ATGGCTAAATTTGGGCCCTAA"
    reference = Reference(sequence, offset=1)
    gff = tmp_path / "tiny.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g1;Name=TINY\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))
    variant = Variant(chrom="chr1", pos=6, id="v", ref="C", alts=["G"])
    with pytest.raises(ValueError, match="REF C does not match"):
        annotate_variants([variant], annotation, reference, "chr1")


def test_indel_outside_annotated_genes_is_intergenic():
    reference = Reference("ACGTACGT", offset=1)
    variant = Variant(chrom="chr1", pos=3, id="v", ref="GT", alts=["G"])
    record = annotate_variants([variant], {"chr1": []}, reference, "chr1")[0]
    assert record["consequence"] == "intergenic_variant"



def test_truncated_reference_rejects_incomplete_cds(tmp_path):
    reference = Reference("ATGGCTAAA", offset=1)
    gff = tmp_path / "truncated.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g1;Name=TINY\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))
    # Even an empty variant file must not make an incomplete reference look valid.
    with pytest.raises(IndexError, match="not fully covered"):
        annotate_variants([], annotation, reference, "chr1")


def test_unknown_seqid_is_rejected():
    with pytest.raises(ValueError, match="seqid '22' is not present"):
        annotate_variants([], {"11": []}, Reference("A" * 10, offset=1), "22")


def test_inframe_coding_deletion_is_classified(tmp_path):
    sequence = "ATGGCTAAATTTGGGCCCTAA"
    reference = Reference(sequence, offset=1)
    gff = tmp_path / "indel.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g1;Name=TINY\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))
    variant = Variant(chrom="chr1", pos=3, id="del3", ref="GGCT", alts=["G"])
    record = annotate_variants([variant], annotation, reference, "chr1")[0]
    assert record["consequence"] == "inframe_deletion"
    assert record["codon_number"] == 2
    assert record["amino_acid_change"] == ""
    assert "in-frame" in record["note"]


def test_coding_insertion_is_classified(tmp_path):
    sequence = "ATGGCTAAATTTGGGCCCTAA"
    reference = Reference(sequence, offset=1)
    gff = tmp_path / "insertion.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g1;Name=TINY\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))
    variant = Variant(chrom="chr1", pos=3, id="ins3", ref="G", alts=["GGCT"])
    record = annotate_variants([variant], annotation, reference, "chr1")[0]
    assert record["consequence"] == "inframe_insertion"


def test_frameshift_coding_deletion_is_classified(tmp_path):
    sequence = "ATGGCTAAATTTGGGCCCTAA"
    reference = Reference(sequence, offset=1)
    gff = tmp_path / "frameshift.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g1;Name=TINY\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))
    variant = Variant(chrom="chr1", pos=3, id="fsdel", ref="GG", alts=["G"])
    record = annotate_variants([variant], annotation, reference, "chr1")[0]
    assert record["consequence"] == "frameshift_variant"


def test_indel_reference_mismatch_is_rejected(tmp_path):
    sequence = "ATGGCTAAATTTGGGCCCTAA"
    reference = Reference(sequence, offset=1)
    gff = tmp_path / "bad-indel.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t+\t.\tID=g1;Name=TINY\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t+\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))
    variant = Variant(chrom="chr1", pos=3, id="bad", ref="GGCA", alts=["G"])
    with pytest.raises(ValueError, match="REF GGCA does not match"):
        annotate_variants([variant], annotation, reference, "chr1")


def test_minus_strand_coding_deletion_uses_transcript_orientation(tmp_path):
    coding = "ATGGCTAAATTTGGGCCCTAA"
    genomic = coding.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    reference = Reference(genomic, offset=1)
    gff = tmp_path / "minus-indel.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t1\t21\t.\t-\t.\tID=g1;Name=MINUS\n"
        "chr1\ttest\tmRNA\t1\t21\t.\t-\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\tCDS\t1\t21\t.\t-\t0\tID=c1;Parent=t1\n"
    )
    annotation = read_annotation(str(gff))
    # Genomic plus-strand allele deletes the bases that encode GCT on the minus transcript.
    variant = Variant(chrom="chr1", pos=15, id="minus-del", ref="TAGC", alts=["T"])
    record = annotate_variants([variant], annotation, reference, "chr1")[0]
    assert record["consequence"] == "inframe_deletion"
    assert record["strand"] == "-"
