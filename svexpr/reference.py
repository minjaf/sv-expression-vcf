"""Indexed uncompressed GRCh38 FASTA reader."""
from pathlib import Path

from .variants import DNA


class VariantError(ValueError):
    """Invalid FASTA or index."""


class IndexedFasta:
    """Read an uncompressed FASTA using a samtools-compatible .fai index."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        with self.path.open("rb") as fasta:
            if fasta.read(1) != b">":
                raise VariantError("Use an uncompressed FASTA with a matching samtools .fai")
        self._index = {}
        for line in Path(str(self.path) + ".fai").read_text().splitlines():
            try:
                name, length, offset, bases, width = line.split("\t")[:5]
                fields = tuple(map(int, (length, offset, bases, width)))
            except ValueError as exc:
                raise VariantError("Malformed FASTA index") from exc
            length, offset, bases, width = fields
            if name in self._index or length < 1 or offset < 0 or bases < 1 or not bases <= width <= bases + 2:
                raise VariantError(f"Invalid FASTA index entry: {name}")
            self._index[name] = fields
        if not self._index:
            raise VariantError("FASTA index is empty")
        self.lengths = {name: entry[0] for name, entry in self._index.items()}

    def verify_grch38(self) -> None:
        """Check diagnostic primary contig lengths. A reference checksum is preferable."""
        if self.lengths.get("chr1") != 248_956_422 or self.lengths.get("chrX") != 156_040_895:
            raise VariantError("Expected a GRCh38 FASTA with UCSC chr1 and chrX contig names and lengths")

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        if chrom not in self._index:
            raise VariantError(f"Unknown reference contig: {chrom}")
        length, offset, bases, width = self._index[chrom]
        if not 0 <= start0 <= end0 <= length:
            raise VariantError(f"Reference interval outside {chrom}: {start0}-{end0}")
        if start0 == end0:
            return ""

        def byte_position(base: int) -> int:
            line, column = divmod(base, bases)
            return offset + line * width + column

        pos = byte_position(start0)
        with self.path.open("rb") as fasta:
            fasta.seek(pos)
            buf = fasta.read(byte_position(end0 - 1) + 1 - pos)
        seq = buf.replace(b"\r", b"").replace(b"\n", b"").decode("ascii").upper()
        if len(seq) != end0 - start0 or not set(seq) <= DNA:
            raise VariantError(f"FASTA sequence/index mismatch or unsupported bases on {chrom}")
        return seq
