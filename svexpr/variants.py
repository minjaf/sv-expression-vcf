"""Sequence-resolved alleles and oriented VCF 4.3 breakends. Bounds are half-open."""
from __future__ import annotations

import re
from dataclasses import dataclass


DNA = frozenset("ACGTN")
WIDTH = 1_048_576


def rc(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


@dataclass(frozen=True)
class Event:
    id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    kind: str
    end: int
    partner: str = ""
    partner_pos: int = 0
    bracket: str = ""
    local_left: bool = False
    inserted: str = ""

    @property
    def cut(self):
        return self.pos if self.local_left else self.pos - 1

    def alleles(self, fasta):
        if self.kind == "BND":
            raise ValueError("Breakends require paired sequences")
        if self.end - self.pos + 1 > WIDTH:
            raise ValueError("Reference allele exceeds model window")
        if not self.alt.startswith("<"):
            return self.ref, self.alt
        seq = fasta.fetch(self.chrom, self.pos, self.end)
        if self.kind == "DEL":
            return self.ref + seq, self.ref
        if self.kind == "INV":
            return self.ref + seq, self.ref + rc(seq)
        if self.kind == "DUP":
            # Insert immediately before the original segment using its preceding
            # anchor. The window planner includes the full source segment.
            return self.ref, self.ref + seq
        raise ValueError("Unsupported symbolic allele")

    def junction(self, fasta, start, width=WIDTH):
        end = start + width
        cut = self.cut
        if not start < cut < end:
            raise ValueError("Breakend is outside the window")
        ref = fasta.fetch(self.chrom, start, end)
        length = (end - cut if self.local_left else cut - start) - len(self.inserted)
        if length < 1:
            raise ValueError("Inserted sequence leaves no room for partner flank")
        if self.bracket == "]":
            donor = fasta.fetch(self.partner, self.partner_pos - length, self.partner_pos)
        else:
            donor = fasta.fetch(self.partner, self.partner_pos - 1, self.partner_pos - 1 + length)
        if self.local_left == (self.bracket == "]"):
            donor = rc(donor)
        local_width = cut - start
        alt = (ref[:local_width] + self.inserted + donor if self.local_left
               else donor + self.inserted + ref[local_width:])
        if len(ref) != width or len(alt) != width:
            raise ValueError("Window extends beyond a reference contig")
        return ref, alt


def parse(line, fasta, assume_tandem=False):
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) < 8:
        raise ValueError("Expected eight VCF columns")
    chrom, pos, name, ref, alt, _, filt, info = fields[:8]
    pos = int(pos)
    if pos < 1 or filt not in ("PASS", ".") or "," in alt:
        raise ValueError("Require a passing biallelic record with a positive POS")
    if not ref or not set(ref) <= DNA or fasta.fetch(chrom, pos-1, pos-1+len(ref)) != ref:
        raise ValueError("VCF REF disagrees with FASTA")
    entries = [s.partition("=") for s in info.split(";") if s not in ("", ".")]
    attrs = {key: value for key, _, value in entries}
    if len(attrs) != len(entries):
        raise ValueError("Duplicate INFO key")
    if "IMPRECISE" in attrs or any(attrs.get(k, "0,0") != "0,0" for k in ("CIPOS", "CIEND")):
        raise ValueError("Uncertain breakpoints require an explicit scenario")
    if "[" in alt or "]" in alt:
        m = re.fullmatch(r"([ACGTN]*)([\[\]])([^:\[\]]+):(\d+)\2([ACGTN]*)", alt)
        if not m or len(ref) != 1:
            raise ValueError("Invalid VCF breakend")
        prefix, bracket, partner, coordinate, suffix = m.groups()
        if bool(prefix) == bool(suffix) or (prefix and not prefix.startswith(ref)) or (suffix and not suffix.endswith(ref)):
            raise ValueError("Breakend must contain exactly one local anchored side")
        partner_pos = int(coordinate)
        if not 1 <= partner_pos <= fasta.lengths.get(partner, 0):
            raise ValueError("Invalid partner coordinate")
        if attrs.get("SVTYPE", "BND") != "BND":
            raise ValueError("Breakend and SVTYPE disagree")
        return Event(name, chrom, pos, ref, alt, "BND", pos, partner, partner_pos,
                     bracket, bool(prefix), prefix[1:] if prefix else suffix[:-1])
    if alt.startswith("<"):
        if alt not in ("<DEL>", "<INV>", "<DUP:TANDEM>", "<DUP>"):
            raise ValueError("Unsupported symbolic ALT")
        if alt == "<DUP>" and not assume_tandem:
            raise ValueError("Duplication topology unknown; explicit tandem model required")
        kind = alt[1:-1].split(":")[0]
        if attrs.get("SVTYPE", kind) != kind or len(ref) != 1:
            raise ValueError("Inconsistent symbolic record or padding base")
        size = abs(int(attrs["SVLEN"])) if "SVLEN" in attrs else None
        end = int(attrs["END"]) if "END" in attrs else pos + (size or 0)
        if not pos < end <= fasta.lengths[chrom] or (size is not None and end-pos != size):
            raise ValueError("Invalid symbolic END/SVLEN")
        return Event(name, chrom, pos, ref, alt, kind, end)
    if not alt or not set(alt) <= DNA or alt == ref:
        raise ValueError("Unsupported or reference-identical allele")
    end = pos + len(ref) - 1
    if "END" in attrs and int(attrs["END"]) != end:
        raise ValueError("END disagrees with literal REF")
    return Event(name, chrom, pos, ref, alt, "LITERAL", end)


def native_start(event, gene, length, requested_shift, width=WIDTH):
    a, b = event.pos-1, event.end
    tss = gene.start if gene.strand == "+" else gene.end-1
    lo, hi = max(0, max(b, tss+1)-width), min(a, tss, length-width)
    if lo > hi:
        raise ValueError("Complete allele and target TSS do not fit in one window")
    left, right = min(a, gene.start), max(b, gene.end)
    if right-left > width:
        centered = min(max((gene.start+gene.end-width)//2, lo), hi)
        return min(max(centered + requested_shift, lo), hi)
    ideal = min(max((left+right-width)//2, lo), hi)
    low, high = max(0, right-width), min(length-width, left)
    shift = max(-((ideal-low)//2), min(requested_shift, (high-ideal)//2))
    return ideal+shift


def common_exons(event, exons, starts, width=WIDTH):
    a = max(starts) if event.local_left else event.cut
    b = event.cut if event.local_left else min(starts)+width
    covered = sorted(set((x,y) for x,y in exons if a <= x < y <= b))
    if not covered:
        raise ValueError("No complete target exon shared across reference and junction windows")
    return covered


def junction_start(event, lengths, shift, width=WIDTH):
    """Fit both derivative flanks, including near reference contig ends."""
    donor_length = (event.partner_pos if event.bracket == "]"
                    else lengths[event.partner] - event.partner_pos + 1)
    cut, inserted = event.cut, len(event.inserted)
    if event.local_left:
        low = cut + inserted + 1 - width
        high = min(cut - 1, cut + inserted + donor_length - width)
    else:
        low = max(cut - width + 1, cut - inserted - donor_length)
        high = cut - inserted - 1
    low, high = max(0, low), min(lengths[event.chrom] - width, high)
    if low > high:
        raise ValueError("No full reference and oriented partner window fits")
    return min(max(cut - width//2 + shift, low), high)
