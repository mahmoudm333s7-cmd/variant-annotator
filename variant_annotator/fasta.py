"""Just enough FASTA reading for one reference sequence."""

import re


def read_fasta(path):
    """Return {name: sequence} with line breaks removed."""
    sequences = {}
    name = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if name is not None:
        sequences[name] = "".join(chunks)
    return sequences


def pick_sequence(sequences, name=None):
    """One sequence, by name when given, otherwise the only one present."""
    if name:
        if name not in sequences:
            raise KeyError(f"sequence {name!r} is not in the FASTA file")
        return sequences[name]
    if len(sequences) != 1:
        raise ValueError(
            f"the FASTA file holds {len(sequences)} sequences; name the one to use with --reference-name"
        )
    return next(iter(sequences.values()))


class Reference:
    """A sequence plus the genomic coordinate of its first base.

    A whole-chromosome FASTA starts at position 1, but a small region FASTA
    starts wherever the region starts. `offset` is the genomic position of the
    first base in the file, so a variant at 5,227,002 can still be looked up in
    a file that only covers 5,224,000 onwards.
    """

    def __init__(self, sequence, offset=0, name=None):
        self.sequence = sequence.upper()
        self.offset = int(offset)
        self.name = name

    def __len__(self):
        return len(self.sequence)

    def contains(self, position):
        return self.offset <= position < self.offset + len(self.sequence)

    def base(self, position):
        if not self.contains(position):
            raise IndexError(
                f"position {position} is outside this reference "
                f"({self.offset}-{self.offset + len(self.sequence) - 1}); check --offset"
            )
        return self.sequence[position - self.offset]

    def fetch(self, start, end):
        """Sequence from `start` to `end`, both 1-based and inclusive.

        Refuse partial slices: silently clipped CDS segments can produce plausible
        but invalid codon consequences.
        """
        if start > end:
            raise ValueError(f"invalid reference interval {start}-{end}")
        if not self.contains(start) or not self.contains(end):
            raise IndexError(
                f"interval {start}-{end} is not fully covered by this reference "
                f"({self.offset}-{self.offset + len(self.sequence) - 1}); "
                "check the FASTA region and --offset"
            )
        return self.sequence[start - self.offset : end - self.offset + 1]


def offset_from_name(name):
    """Read a region start out of a name like '11:5224000-5229500'."""
    match = re.search(r":(\d+)-(\d+)$", name or "")
    return int(match.group(1)) if match else 0
