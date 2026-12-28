# variant-annotator

Read a VCF, work out what each variant does to a gene, and write the answer back
out as an annotated VCF plus a TSV and a summary count.

It is pure Python: the FASTA, GFF3 and VCF parsers are all here, so you can read
exactly how a variant becomes "missense" instead of trusting a black box.

## What it does

For every variant in the VCF, and for every alternate allele on that line:

1. Finds the genes it overlaps (from a GFF3 gene model).
2. If it falls in a coding sequence, rebuilds the codon with the alternate base
   (reverse complementing first for genes on the minus strand), translates both
   codons, and classifies the change:
   - **synonymous_variant** - same amino acid
   - **missense_variant** - a different amino acid
   - **stop_gained** - an amino acid became a stop (nonsense)
   - **stop_lost** - the stop codon was replaced by an amino acid
   - **start_lost** - the start codon was destroyed
3. If it falls in an exon but outside the coding sequence, calls it
   **5_prime_UTR_variant** or **3_prime_UTR_variant**.
4. If it falls inside the transcript but outside the exons, calls it
   **intron_variant**; outside every gene, **intergenic_variant**.
5. Keeps the rsID from the VCF's ID column, and writes the worst consequence
   when a variant hits several transcripts.

Output: an annotated VCF (`INFO=ANN=consequence|gene|transcript|codon|amino acid`),
a TSV you can open in a spreadsheet, and a printed count per consequence.

## Install and run

No third party packages are needed to run the tool; pytest is only for the tests.

```bash
python -m variant_annotator \
    --vcf data/hbb_variants.vcf \
    --gff data/hbb.gff3 \
    --fasta data/hbb_region.fa \
    --out-prefix out/hbb
```

Example output, exactly as printed for the bundled data:

```
$ python -m variant_annotator --vcf data/hbb_variants.vcf --gff data/hbb.gff3 \
      --fasta data/hbb_region.fa --out-prefix out/hbb
annotation: 1 gene(s), 1 transcript(s) on 11
reference: 5501 bases from hbb_region.fa, covering positions 5224000-5229500
variants: 9
  11:5224000  rs1847494081   A>G   intergenic_variant     -      -         -
  11:5224001  rs1847494116   T>A   intergenic_variant     -      -         -
  11:5225465  rs1847517758   T>C   3_prime_UTR_variant    HBB    -         -
  11:5225604  rs35291591     A>T   stop_gained            HBB    TAT>TAA   Tyr>Stop
  11:5225605  rs35117167     T>C   missense_variant       HBB    TAT>TGT   Tyr>Cys
  11:5225616  rs1268853687   C>A   synonymous_variant     HBB    CTG>CTT   Leu>Leu
  11:5226817  rs777028217    G>A   intron_variant         HBB    -         -
  11:5227002  rs334          T>A   missense_variant       HBB    GAG>GTG   Glu>Val
  11:5227024  rs1847589920   T>C   5_prime_UTR_variant    HBB    -         -
summary:
  stop_gained              1
  missense_variant         2
  synonymous_variant       1
  5_prime_UTR_variant      1
  3_prime_UTR_variant      1
  intron_variant          1
  intergenic_variant       2
wrote out/hbb_annotated.tsv
wrote out/hbb_annotated.vcf
```

That first missense line is the sickle cell variant, rs334: codon 7 of beta
globin changes from GAG (Glu) to GTG (Val), exactly what the literature says.
The bundled VCF was annotated independently by Ensembl before this tool saw it,
and every call here agrees with Ensembl's own consequence for those variants.

## What the output means

- **codon_number** is the codon in the coding sequence (codon 7 = the seventh
  codon after the start codon), not the genomic position.
- **codon_change** shows the reference codon and the alternate codon, read in
  the direction the gene is transcribed. For a minus-strand gene such as HBB
  the bases are complemented, which is why rs334 shows GAG>GTG and not CTC>CAC.
- **amino_acid_change** uses three letter names; `Stop` marks a stop codon.
- **note** warns you when the VCF's REF base disagrees with the reference FASTA.

## Options

| Option | Meaning |
| --- | --- |
| `--vcf FILE` | variants to annotate |
| `--gff FILE` | GFF3 gene model (gene, mRNA/transcript, exon, CDS) |
| `--fasta FILE` | reference sequence the coordinates refer to |
| `--reference-name NAME` | which sequence to use when the FASTA holds several |
| `--seqid NAME` | chromosome name used in the VCF and GFF (default `11`) |
| `--offset N` | genomic position of the first base in the FASTA |
| `--out-prefix PATH` | prefix for the `.tsv` and `.vcf` outputs |

`--offset` is worked out automatically when the FASTA's sequence name looks like
`11:5224000-5229500`, which is how the bundled region file is named.

## Tests

```bash
python -m pytest -q
```

15 tests, no network needed. They cover the GFF3 reader (including Ensembl's
`-1` strand style), the coding sequence translating to real beta globin, the
sickle variant landing in codon 7 as Glu>Val, a nonsense variant, a synonymous
variant, intron and UTR calls, intergenic calls, a hand built plus-strand gene
for the start-lost and stop-lost cases, the REF-mismatch warning, and a full
command line run.

## Data provenance

- `data/hbb_region.fa`: 5,501 bases of human chromosome 11, GRCh38,
  positions 5,224,000-5,229,500, from the Ensembl REST
  `sequence/region` endpoint on 2026-12-13.
- `data/hbb.gff3`: the HBB gene (ENSG00000244734) and its canonical transcript
  (ENST00000335295) with exons and CDS, extracted from Ensembl's
  `overlap/region` endpoint for the same window. Other genes in the window are
  left out on purpose so the file stays readable.
- `data/hbb_variants.vcf`: nine real dbSNP variants from the same window, with
  positions and alleles from Ensembl's `overlap/region?feature=variation`. The
  sickle allele is written the way dbSNP writes it on the plus strand
  (`5227002 T>A`).

## Caveats

This is a learning tool, not a clinical or production annotation pipeline.

- Only single base substitutions are classified; indels are reported as
  `not_classified` rather than guessed at.
- The gene model has to be supplied; the tool does not know about transcript
  haplotypes, and it takes the CDS pieces in transcript order without applying
  GFF phase, which is correct for complete CDS records like this one.
- The bundled annotation holds HBB only, so a variant inside a neighbouring
  gene in the same window would be called intergenic.
- Consequence calls are not clinical interpretations. For real work use VEP,
  SnpEff or ANNOVAR, with a current transcript set and population frequencies.


## Coding indel scope

Coding insertions and deletions are interpreted using VCF anchored alleles and the transcript strand. The first affected codon/amino-acid change is reported, while the consequence distinguishes frameshift from in-frame insertion/deletion. Indels spanning exon/CDS boundaries are rejected because this release does not model splice-junction effects. Equal-length multi-base substitutions and symbolic VCF alleles are not classified. This is a research/learning annotation tool, not a clinical variant interpretation system.
