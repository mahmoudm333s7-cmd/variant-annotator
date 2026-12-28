"""Annotate SNVs and coding indels against transcript-oriented CDS sequences.

Single-base substitutions are classified by translating the affected codon.
Length-changing coding alleles are classified as frameshift or in-frame indels
when the full VCF REF span maps contiguously to one CDS segment. Ambiguous,
symbolic, multi-base substitution and splice-boundary alleles are not guessed.
"""

from .gff import read_annotation

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_NAMES = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "Stop",
}

# Most severe first. When a variant hits several transcripts, the worst one wins.
SEVERITY = [
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "inframe_insertion",
    "inframe_deletion",
    "start_lost",
    "missense_variant",
    "synonymous_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_exon_variant",
    "intron_variant",
    "gene_region",
    "intergenic_variant",
    "not_classified",
]


def complement(base):
    return base.upper().translate(COMPLEMENT)


def reverse_complement(sequence):
    return sequence.upper().translate(COMPLEMENT)[::-1]


def translate(codon):
    return CODON_TABLE.get(codon.upper(), "X")


def validate_cds_phases(transcript):
    """Validate GFF3 CDS phase continuity in transcript (5' to 3') order.

    GFF3 phase is not trimmed from internal exons: those bases complete a
    codon started in the previous CDS segment. It is checked against the
    cumulative coding length instead. A non-zero first phase indicates a
    partial 5' CDS, which this complete-CDS annotator refuses to translate.
    """
    if not transcript.cds_phases:
        return
    if len(transcript.cds_phases) != len(transcript.cds):
        raise ValueError(f"CDS phase count does not match CDS segments for transcript {transcript.id!r}")
    if any(phase not in {"0", "1", "2"} for phase in transcript.cds_phases):
        raise ValueError(f"invalid or missing GFF3 CDS phase for transcript {transcript.id!r}")
    if transcript.cds_phases[0] != "0":
        raise ValueError(
            f"transcript {transcript.id!r} has a partial 5' CDS (first phase "
            f"{transcript.cds_phases[0]}); only complete CDS starts with phase 0 are supported"
        )
    cumulative = 0
    for (start, end), phase in zip(transcript.cds, transcript.cds_phases):
        expected = (3 - (cumulative % 3)) % 3
        if int(phase) != expected:
            raise ValueError(
                f"inconsistent GFF3 CDS phase for transcript {transcript.id!r} "
                f"at interval {start}-{end}: expected {expected}, found {phase}"
            )
        cumulative += end - start + 1


def coding_sequence(transcript, reference):
    """The spliced coding sequence of a transcript, ready to read in codons."""
    validate_cds_phases(transcript)
    pieces = []
    for start, end in transcript.cds:
        expected_length = end - start + 1
        piece = reference.fetch(start, end)
        if len(piece) != expected_length:
            raise ValueError(
                f"reference does not fully cover CDS interval {start}-{end} "
                f"for transcript {transcript.id!r}"
            )
        pieces.append(piece if transcript.strand == "+" else reverse_complement(piece))
    return "".join(pieces)


def index_in_cds(transcript, position):
    """Where a genomic position sits in the coding sequence, or None."""
    offset = 0
    for start, end in transcript.cds:
        if start <= position <= end:
            return offset + (position - start if transcript.strand == "+" else end - position)
        offset += end - start + 1
    return None


def _utr_side(transcript, position):
    """5' or 3' untranslated region, judged against the first coding base."""
    if not transcript.cds:
        return "non_coding_exon_variant"
    first_start, first_end = transcript.cds[0]
    if transcript.strand == "+":
        return "5_prime_UTR_variant" if position < first_start else "3_prime_UTR_variant"
    return "5_prime_UTR_variant" if position > first_end else "3_prime_UTR_variant"


def classify(gene, transcript, variant, alt, reference):
    """One gene/transcript pair, one alt allele."""
    result = {
        "gene": gene.name,
        "transcript": transcript.id,
        "strand": transcript.strand,
        "codon_change": "",
        "amino_acid_change": "",
        "codon_number": "",
        "consequence": "not_classified",
    }

    index = index_in_cds(transcript, variant.pos)
    if index is not None:
        cds = coding_sequence(transcript, reference)
        codon_start = (index // 3) * 3
        reference_codon = cds[codon_start : codon_start + 3]
        coding_alt = alt if transcript.strand == "+" else complement(alt)
        offset = index % 3
        alternate_codon = reference_codon[:offset] + coding_alt + reference_codon[offset + 1 :]
        reference_aa = translate(reference_codon)
        alternate_aa = translate(alternate_codon)

        if reference_aa == alternate_aa:
            consequence = "synonymous_variant"
        elif alternate_aa == "*":
            consequence = "stop_gained"
        elif reference_aa == "*":
            consequence = "stop_lost"
        elif index < 3 and reference_aa == "M":
            consequence = "start_lost"
        else:
            consequence = "missense_variant"

        result.update(
            consequence=consequence,
            codon_change=f"{reference_codon}>{alternate_codon}",
            amino_acid_change=f"{AA_NAMES.get(reference_aa, reference_aa)}>{AA_NAMES.get(alternate_aa, alternate_aa)}",
            codon_number=index // 3 + 1,
        )
        return result

    for start, end in transcript.exons:
        if start <= variant.pos <= end:
            result["consequence"] = _utr_side(transcript, variant.pos)
            return result

    if transcript.start <= variant.pos <= transcript.end:
        result["consequence"] = "intron_variant"
        return result

    result["consequence"] = "gene_region"
    return result



def _translate_cds(sequence):
    """Translate complete codons; an incomplete terminal codon is not guessed."""
    return [translate(sequence[i:i + 3]) for i in range(0, len(sequence) - 2, 3)]


def classify_indel(gene, transcript, variant, alt, reference):
    """Classify a length-changing allele wholly contained in one CDS segment."""
    positions = range(variant.pos, variant.pos + len(variant.ref))
    indices = [index_in_cds(transcript, position) for position in positions]
    if not any(index is not None for index in indices):
        return None
    if any(index is None for index in indices):
        raise ValueError(
            f"indel {variant.chrom}:{variant.pos} crosses a CDS boundary for "
            f"transcript {transcript.id!r}; splice-boundary indels are not classified"
        )
    ordered = sorted(indices)
    if ordered != list(range(ordered[0], ordered[0] + len(ordered))):
        raise ValueError(f"indel does not map to one contiguous CDS segment for transcript {transcript.id!r}")

    ref_oriented = variant.ref.upper() if transcript.strand == "+" else reverse_complement(variant.ref)
    alt_oriented = alt.upper() if transcript.strand == "+" else reverse_complement(alt)
    cds = coding_sequence(transcript, reference)
    start_index = ordered[0]
    if cds[start_index:start_index + len(ref_oriented)] != ref_oriented:
        raise ValueError(
            f"VCF REF allele {variant.ref} does not match transcript {transcript.id!r} "
            "at the mapped coding interval"
        )
    altered = cds[:start_index] + alt_oriented + cds[start_index + len(ref_oriented):]
    delta = len(alt_oriented) - len(ref_oriented)
    if delta == 0:
        return None
    if delta % 3:
        consequence = "frameshift_variant"
    elif delta > 0:
        consequence = "inframe_insertion"
    else:
        consequence = "inframe_deletion"

    old_protein = _translate_cds(cds)
    new_protein = _translate_cds(altered)
    old_codons = [cds[i:i + 3] for i in range(0, len(cds) - 2, 3)]
    new_codons = [altered[i:i + 3] for i in range(0, len(altered) - 2, 3)]
    first_changed = None
    for i in range(max(len(old_protein), len(new_protein))):
        old_aa = old_protein[i] if i < len(old_protein) else "-"
        new_aa = new_protein[i] if i < len(new_protein) else "-"
        if old_aa != new_aa:
            first_changed = i
            break

    event_index = start_index + 1 if transcript.strand == "+" else start_index
    result = {
        "gene": gene.name, "transcript": transcript.id, "strand": transcript.strand,
        "codon_change": "", "amino_acid_change": "", "codon_number": event_index // 3 + 1,
        "consequence": consequence,
        "note": (f"in-frame {consequence.replace('inframe_', '')} of {abs(delta)} nt; "
                 "reported as an indel, not a single amino-acid substitution")
                if consequence.startswith("inframe_") else
                "frameshift; downstream translation may change until a stop codon",
    }
    if consequence == "frameshift_variant" and first_changed is not None:
        old_codon = old_codons[first_changed] if first_changed < len(old_codons) else "-"
        new_codon = new_codons[first_changed] if first_changed < len(new_codons) else "-"
        old_aa = old_protein[first_changed] if first_changed < len(old_protein) else "-"
        new_aa = new_protein[first_changed] if first_changed < len(new_protein) else "-"
        result.update(
            codon_number=first_changed + 1,
            codon_change=f"{old_codon}>{new_codon}",
            amino_acid_change=f"{AA_NAMES.get(old_aa, old_aa)}>{AA_NAMES.get(new_aa, new_aa)}",
        )
    return result


def annotate_variant(variant, alt, genes, reference):
    """The most severe consequence of one alt allele across the genes given."""
    ref = variant.ref.upper()
    alt = alt.upper()
    if not ref or any(base not in "ACGT" for base in ref):
        return {
            "chrom": variant.chrom, "pos": variant.pos, "id": variant.id,
            "ref": variant.ref, "alt": alt, "gene": "", "transcript": "",
            "strand": "", "consequence": "not_classified", "codon_change": "",
            "amino_acid_change": "", "codon_number": "",
            "note": "symbolic or non-DNA REF allele is not classified",
        }
    observed_ref = reference.fetch(variant.pos, variant.pos + len(ref) - 1).upper()
    if observed_ref != ref:
        raise ValueError(
            f"{variant.chrom}:{variant.pos} REF {variant.ref} does not match "
            f"the supplied reference allele {observed_ref}; refusing consequence annotation"
        )
    if len(ref) == 1 and len(alt) == 1 and alt in "ACGT":
        pass
    elif any(base not in "ACGT" for base in alt) or len(ref) == len(alt):
        return {
            "chrom": variant.chrom, "pos": variant.pos, "id": variant.id,
            "ref": variant.ref, "alt": alt, "gene": "", "transcript": "",
            "strand": "", "consequence": "not_classified", "codon_change": "",
            "amino_acid_change": "", "codon_number": "",
            "note": "symbolic alleles and equal-length multi-base substitutions are not classified",
        }

    hits = []
    for gene in genes:
        variant_end = variant.pos + len(ref) - 1
        if not (gene.start <= variant_end and variant.pos <= gene.end):
            continue
        for transcript in gene.transcripts.values():
            if len(ref) == 1 and len(alt) == 1:
                hits.append(classify(gene, transcript, variant, alt, reference))
            elif len(ref) != len(alt):
                indel_hit = classify_indel(gene, transcript, variant, alt, reference)
                hits.append(indel_hit if indel_hit is not None else classify(gene, transcript, variant, alt, reference))

    if not hits:
        hits = [
            {
                "gene": "",
                "transcript": "",
                "strand": "",
                "consequence": "intergenic_variant",
                "codon_change": "",
                "amino_acid_change": "",
                "codon_number": "",
            }
        ]

    hits.sort(key=lambda hit: SEVERITY.index(hit["consequence"]))
    best = dict(hits[0])
    best.update(
        chrom=variant.chrom,
        pos=variant.pos,
        id=variant.id,
        ref=variant.ref,
        alt=alt,
        note=best.get("note", ""),
    )
    return best


def annotate_variants(variants, annotation, reference, seqid):
    """Annotate every alt allele of every variant."""
    if seqid not in annotation:
        available = ", ".join(sorted(annotation)) or "(none)"
        raise ValueError(
            f"seqid {seqid!r} is not present in the GFF3 annotation; "
            f"available seqids: {available}"
        )
    genes = annotation[seqid]
    # Validate every transcript's complete CDS before annotating any variant.
    # Otherwise a truncated FASTA could go unnoticed when the input variants
    # happen to fall only in introns, UTRs, or intergenic regions.
    for gene in genes:
        for transcript in gene.transcripts.values():
            if transcript.cds:
                validate_cds_phases(transcript)
                coding_sequence(transcript, reference)

    records = []
    for variant in variants:
        for alt in variant.alts:
            records.append(annotate_variant(variant, alt, genes, reference))
    return records


def summarize(records):
    """How many of each consequence."""
    counts = {}
    for record in records:
        counts[record["consequence"]] = counts.get(record["consequence"], 0) + 1
    return dict(sorted(counts.items(), key=lambda item: SEVERITY.index(item[0])))


def write_tsv(records, path):
    columns = [
        "chrom", "pos", "id", "ref", "alt", "gene", "transcript",
        "consequence", "codon_number", "codon_change", "amino_acid_change", "strand", "note",
    ]
    with open(path, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for record in records:
            handle.write("\t".join(str(record.get(column, "")) for column in columns) + "\n")
    return path


def load_annotation(path):
    return read_annotation(path)
