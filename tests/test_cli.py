"""End-to-end run on the bundled data."""

from pathlib import Path

from variant_annotator.cli import main
from variant_annotator.vcf import read_vcf, write_vcf

DATA = Path(__file__).resolve().parents[1] / "data"


def test_full_run(tmp_path, capsys):
    prefix = str(tmp_path / "hbb")
    exit_code = main(
        [
            "--vcf", str(DATA / "hbb_variants.vcf"),
            "--gff", str(DATA / "hbb.gff3"),
            "--fasta", str(DATA / "hbb_region.fa"),
            "--out-prefix", prefix,
        ]
    )
    assert exit_code == 0

    printed = capsys.readouterr().out
    assert "variants: 9" in printed
    assert "GAG>GTG" in printed
    assert "stop_gained" in printed

    tsv = Path(prefix + "_annotated.tsv").read_text().strip().split("\n")
    assert tsv[0].startswith("chrom\tpos\tid\tref\talt")
    assert len(tsv) == 10

    vcf = Path(prefix + "_annotated.vcf").read_text()
    assert "ANN=missense_variant|HBB|ENST00000335295|GAG>GTG|Glu>Val" in vcf



def test_cli_rejects_unknown_seqid_without_writing_outputs(tmp_path, capsys):
    prefix = str(tmp_path / "bad")
    exit_code = main([
        "--vcf", str(DATA / "hbb_variants.vcf"),
        "--gff", str(DATA / "hbb.gff3"),
        "--fasta", str(DATA / "hbb_region.fa"),
        "--seqid", "22",
        "--out-prefix", prefix,
    ])
    assert exit_code == 2
    assert "not present in the GFF3 annotation" in capsys.readouterr().err
    assert not Path(prefix + "_annotated.vcf").exists()


def test_vcf_writer_preserves_header_format_and_sample_columns(tmp_path):
    source = tmp_path / "input.vcf"
    source.write_text(
        "##fileformat=VCFv4.3\n"
        "##source=original-pipeline\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t10\trs1\tA\tC,G\t50\tPASS\tDP=12\tGT:DP\t0/1:8\n"
    )
    header, variants = read_vcf(str(source))
    records = [
        {"chrom":"1","pos":10,"alt":"C","consequence":"missense_variant","gene":"G","transcript":"T","codon_change":"AAA>AAC","amino_acid_change":"Lys>Asn"},
        {"chrom":"1","pos":10,"alt":"G","consequence":"synonymous_variant","gene":"G","transcript":"T","codon_change":"AAA>AAG","amino_acid_change":"Lys>Lys"},
    ]
    output = tmp_path / "output.vcf"
    write_vcf(variants, records, str(output), header=header)
    text = output.read_text()
    assert "##fileformat=VCFv4.3" in text
    assert "##source=original-pipeline" in text
    assert "##reference=GRCh38" in text
    assert "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1" in text
    assert "1\t10\trs1\tA\tC,G\t50\tPASS\tDP=12;ANN=" in text
    assert text.rstrip().endswith("GT:DP\t0/1:8")
