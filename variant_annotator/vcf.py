"""Read and write VCF files, keeping the header intact."""

from dataclasses import dataclass, field


@dataclass
class Variant:
    chrom: str
    pos: int  # 1-based
    id: str
    ref: str
    alts: list
    qual: str = "."
    filter: str = "."
    info: str = "."
    alt_field: str = ""
    extra_fields: list = field(default_factory=list)


def read_vcf(path):
    """Return (header_lines, variants). Header lines keep their '##' prefix."""
    header = []
    variants = []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("##"):
                header.append(line)
                continue
            if line.startswith("#"):
                header.append(line)
                continue
            fields = line.split("\t")
            if len(fields) < 5:
                raise ValueError(f"not a VCF data line: {line!r}")
            chrom, pos, identifier, ref, alt = fields[:5]
            rest = fields[5:]
            rest += ["."] * max(0, 3 - len(rest))
            variants.append(
                Variant(
                    chrom=chrom,
                    pos=int(pos),
                    id=identifier if identifier not in ("", ".") else f"{chrom}:{pos}",
                    ref=ref.upper(),
                    alts=[allele.upper() for allele in alt.split(",") if allele not in ("", ".")],
                    qual=rest[0],
                    filter=rest[1],
                    info=rest[2] if rest[2] != "" else ".",
                    alt_field=alt,
                    extra_fields=fields[8:],
                )
            )
    return header, variants


def write_vcf(variants, records, path, header=None):
    """Write annotations while retaining the original VCF header and sample columns."""
    by_key = {(record["chrom"], record["pos"], record["alt"]): record for record in records}
    header = list(header or [])
    info_definition = '##INFO=<ID=ANN,Number=.,Type=String,Description="Consequence|gene|transcript|codon change|amino acid change">'
    if not any(line.startswith("##INFO=<ID=ANN,") for line in header):
        insert_at = next((i for i, line in enumerate(header) if line.startswith("#CHROM")), len(header))
        header.insert(insert_at, info_definition)
    if not any(line.startswith("#CHROM") for line in header):
        header.append("#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO")

    with open(path, "w") as handle:
        for line in header:
            handle.write(line + "\\n")
        for variant in variants:
            annotations = []
            for alt in variant.alts:
                record = by_key.get((variant.chrom, variant.pos, alt))
                if record:
                    annotations.append("|".join([
                        record["consequence"],
                        record["gene"] or "-",
                        record["transcript"] or "-",
                        record["codon_change"] or "-",
                        record["amino_acid_change"] or "-",
                    ]))
            info = variant.info
            if annotations:
                annotation_value = ",".join(annotations)
                info = f"ANN={annotation_value}" if info in ("", ".") else f"{info};ANN={annotation_value}"
            alt_field = variant.alt_field or ",".join(variant.alts)
            columns = [
                variant.chrom, str(variant.pos), variant.id, variant.ref, alt_field,
                variant.qual, variant.filter, info,
            ] + list(variant.extra_fields)
            handle.write("\\t".join(columns) + "\\n")
    return path
