"""End-to-end run on the bundled data."""

from pathlib import Path

from variant_annotator.cli import main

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
