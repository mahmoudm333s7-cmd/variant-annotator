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
            rest = fields[5:] + [".", ".", "."]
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
                )
            )
    return header, variants


def write_vcf(variants, records, path):
    """Write the variants back with the annotation in the INFO column."""
    by_key = {(record["chrom"], record["pos"], record["alt"]): record for record in records}
    with open(path, "w") as handle:
        handle.write("##fileformat=VCFv4.2\n")
        handle.write('##INFO=<ID=ANN,Number=.,Type=String,Description="Consequence|gene|transcript|codon change|amino acid change">\n')
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for variant in variants:
            for alt in variant.alts:
                record = by_key.get((variant.chrom, variant.pos, alt))
                info = variant.info
                if record:
                    annotation = "|".join(
                        [
                            record["consequence"],
                            record["gene"] or "-",
                            record["transcript"] or "-",
                            record["codon_change"] or "-",
                            record["amino_acid_change"] or "-",
                        ]
                    )
                    info = f"ANN={annotation}" if info in ("", ".") else f"{info};ANN={annotation}"
                handle.write(
                    f"{variant.chrom}\t{variant.pos}\t{variant.id}\t{variant.ref}\t{alt}\t"
                    f"{variant.qual}\t{variant.filter}\t{info}\n"
                )
    return path
