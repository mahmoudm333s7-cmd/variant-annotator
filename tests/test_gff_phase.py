"""Regression tests for GFF3 CDS phase handling."""
import pytest
from variant_annotator.gff import Feature, build_genes
from variant_annotator.annotate import validate_cds_phases

def _features(strand="+", second_phase="2"):
    gene = Feature("chr1", ".", "gene", 1, 100, strand, ".", {"ID":"g1", "Name":"G1"})
    tx = Feature("chr1", ".", "mRNA", 1, 100, strand, ".", {"ID":"tx1", "Parent":"g1"})
    if strand == "+":
        cds1 = Feature("chr1", ".", "CDS", 1, 4, strand, "0", {"Parent":"tx1"})
        cds2 = Feature("chr1", ".", "CDS", 10, 14, strand, second_phase, {"Parent":"tx1"})
    else:
        cds1 = Feature("chr1", ".", "CDS", 20, 23, strand, "0", {"Parent":"tx1"})
        cds2 = Feature("chr1", ".", "CDS", 10, 14, strand, second_phase, {"Parent":"tx1"})
    return [gene, tx, cds1, cds2]

def test_plus_strand_phase_is_kept_in_transcript_order():
    gene = build_genes(_features("+"))["g1"]
    transcript = gene.transcripts["tx1"]
    assert transcript.cds == [(1, 4), (10, 14)]
    assert transcript.cds_phases == ["0", "2"]
    validate_cds_phases(transcript)

def test_minus_strand_phase_is_kept_in_transcript_order():
    gene = build_genes(_features("-", "2"))["g1"]
    transcript = gene.transcripts["tx1"]
    assert transcript.cds == [(20, 23), (10, 14)]
    assert transcript.cds_phases == ["0", "2"]
    validate_cds_phases(transcript)

def test_inconsistent_internal_phase_is_rejected():
    transcript = build_genes(_features("+", "1"))["g1"].transcripts["tx1"]
    with pytest.raises(ValueError, match="expected 2, found 1"):
        validate_cds_phases(transcript)

def test_partial_five_prime_cds_is_rejected_instead_of_mistranslated():
    features = _features("+")
    features[2].phase = "1"
    transcript = build_genes(features)["g1"].transcripts["tx1"]
    with pytest.raises(ValueError, match="partial 5' CDS"):
        validate_cds_phases(transcript)

def test_missing_cds_phase_is_rejected():
    features = _features("+")
    features[3].phase = "."
    transcript = build_genes(features)["g1"].transcripts["tx1"]
    with pytest.raises(ValueError, match="invalid or missing"):
        validate_cds_phases(transcript)
