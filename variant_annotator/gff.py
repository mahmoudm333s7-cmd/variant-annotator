"""Read a GFF3 gene model into genes, transcripts, exons and coding segments."""

from dataclasses import dataclass, field


@dataclass
class Feature:
    seqid: str
    source: str
    type: str
    start: int  # 1-based, inclusive
    end: int  # 1-based, inclusive
    strand: str
    phase: str
    attributes: dict = field(default_factory=dict)


def parse_attributes(text):
    """Turn 'ID=x;Parent=y' into {'ID': 'x', 'Parent': 'y'}."""
    attributes = {}
    for part in text.strip().strip(";").split(";"):
        if not part:
            continue
        if "=" in part:
            key, value = part.split("=", 1)
            attributes[key.strip()] = value.strip()
        else:  # GTF style 'key "value"'
            key, _, value = part.partition(" ")
            attributes[key.strip()] = value.strip().strip('"')
    return attributes


def read_gff3(path):
    """Every feature in the file, in file order. Comments and blanks are skipped."""
    features = []
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            seqid, source, kind, start, end, score, strand, phase, attributes = fields[:9]
            # GFF3 writes "+" or "-", but Ensembl style exports use "1" and "-1"
            strand = "-" if strand.strip().startswith("-") else "+"
            features.append(
                Feature(
                    seqid=seqid,
                    source=source,
                    type=kind,
                    start=int(start),
                    end=int(end),
                    strand=strand,
                    phase=phase,
                    attributes=parse_attributes(attributes),
                )
            )
    return features


@dataclass
class Transcript:
    id: str
    gene_id: str
    seqid: str
    start: int
    end: int
    strand: str
    exons: list = field(default_factory=list)  # [(start, end)] in transcript order
    cds: list = field(default_factory=list)  # [(start, end)] in transcript order
    cds_phases: list = field(default_factory=list)  # GFF3 phase for each CDS segment, same order


@dataclass
class Gene:
    id: str
    name: str
    seqid: str
    start: int
    end: int
    strand: str
    transcripts: dict = field(default_factory=dict)


def _in_transcript_order(spans, strand):
    """Exons and CDS pieces ordered the way the transcript is read."""
    return sorted(spans, key=lambda span: span[0], reverse=(strand == "-"))


def build_genes(features):
    """Group features into Gene objects with their transcripts."""
    genes = {}
    transcripts = {}

    for feature in features:
        if feature.type == "gene":
            name = (
                feature.attributes.get("Name")
                or feature.attributes.get("gene_name")
                or feature.attributes.get("ID")
            )
            gene_id = feature.attributes.get("ID", f"gene:{feature.start}-{feature.end}")
            genes[gene_id] = Gene(
                id=gene_id,
                name=name,
                seqid=feature.seqid,
                start=feature.start,
                end=feature.end,
                strand=feature.strand,
            )

    for feature in features:
        if feature.type not in ("mRNA", "transcript"):
            continue
        parent = feature.attributes.get("Parent", "").split(",")[0]
        transcript_id = feature.attributes.get("ID", "")
        transcripts[transcript_id] = Transcript(
            id=transcript_id,
            gene_id=parent,
            seqid=feature.seqid,
            start=feature.start,
            end=feature.end,
            strand=feature.strand,
        )

    for feature in features:
        if feature.type not in ("exon", "CDS"):
            continue
        for parent in feature.attributes.get("Parent", "").split(","):
            transcript = transcripts.get(parent)
            if transcript is None:
                continue
            if feature.type == "exon":
                transcript.exons.append((feature.start, feature.end))
            else:
                transcript.cds.append((feature.start, feature.end, feature.phase))

    for transcript in transcripts.values():
        transcript.exons = _in_transcript_order(transcript.exons, transcript.strand)
        transcript.cds = _in_transcript_order(transcript.cds, transcript.strand)
        transcript.cds_phases = [str(span[2]).strip() for span in transcript.cds]
        transcript.cds = [(span[0], span[1]) for span in transcript.cds]
        gene = genes.get(transcript.gene_id)
        if gene is not None:
            gene.transcripts[transcript.id] = transcript

    return genes


def read_annotation(path):
    """{seqid: [Gene, ...]} ready for annotation."""
    by_seqid = {}
    for gene in build_genes(read_gff3(path)).values():
        by_seqid.setdefault(gene.seqid, []).append(gene)
    return by_seqid
