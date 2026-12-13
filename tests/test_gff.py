"""The GFF3 reader, on the bundled HBB annotation."""

from pathlib import Path

from variant_annotator.gff import build_genes, parse_attributes, read_annotation, read_gff3

DATA = Path(__file__).resolve().parents[1] / "data"


def test_attributes_are_split():
    assert parse_attributes("ID=ENST1;Parent=ENSG1;rank=2") == {
        "ID": "ENST1",
        "Parent": "ENSG1",
        "rank": "2",
    }


def test_bundled_annotation_has_one_gene_and_one_transcript():
    annotation = read_annotation(str(DATA / "hbb.gff3"))
    genes = annotation["11"]
    assert len(genes) == 1
    gene = genes[0]
    assert gene.name == "HBB"
    assert gene.strand == "-"
    assert len(gene.transcripts) == 1


def test_exons_and_coding_pieces_are_in_transcript_order():
    gene = read_annotation(str(DATA / "hbb.gff3"))["11"][0]
    transcript = next(iter(gene.transcripts.values()))
    assert len(transcript.exons) == 3
    assert len(transcript.cds) == 3
    # minus strand: the transcript starts at the highest coordinate
    assert transcript.exons[0][0] > transcript.exons[1][0] > transcript.exons[2][0]
    assert transcript.cds[0][0] > transcript.cds[1][0] > transcript.cds[2][0]


def test_ensembl_style_minus_one_strand_is_understood(tmp_path):
    gff = tmp_path / "tiny.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t10\t20\t.\t-1\t.\tID=g1;Name=G1\n"
        "chr1\ttest\tmRNA\t10\t20\t.\t-1\t.\tID=t1;Parent=g1\n"
        "chr1\ttest\texon\t10\t20\t.\t-1\t.\tID=e1;Parent=t1\n"
        "chr1\ttest\tCDS\t12\t18\t.\t-1\t0\tID=c1;Parent=t1\n"
    )
    gene = build_genes(read_gff3(str(gff)))["g1"]
    assert gene.strand == "-"
    assert gene.transcripts["t1"].cds == [(12, 18)]
