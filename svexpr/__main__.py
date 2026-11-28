"""Command line entry point. See README.md for coordinate conventions."""
import argparse
import csv
import gzip
import math
import os
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from tempfile import NamedTemporaryFile

from .reference import IndexedFasta
from .scoring import BRAIN, CELLS, Model, summaries
from .variants import WIDTH, common_exons, junction_start, native_start, parse


FIELDS = """event_id gene gene_id transcript kind method shift_bp window_start0 window_end0 tss_in_window
exons_in_mask transcript_exons exonic_bp annotation_exon_bp window_exon_bp changed_interval_exon_bp interpretation model context row_type status
track track_strand gtex_tissue n_tracks lnfc adjusted_signal_change_pct ref_mean alt_mean""".split()


def open_text(path):
    return gzip.open(path, "rt", encoding="utf-8-sig") if str(path).endswith(".gz") else open(path,encoding="utf-8-sig")


@dataclass
class Gene:
    gene_id: str
    strand: str
    start: int
    end: int
    transcripts: dict = field(default_factory=lambda: defaultdict(set))


def read_genes(gtf, wanted):
    genes = {}
    attrs = re.compile(r'(?:^|;\s*)(gene_name|gene_id|transcript_id)\s+"([^"]+)"')
    with open_text(gtf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip().split("\t")
            if len(f) != 9 or f[2] not in ("gene","exon"):
                continue
            a = dict(attrs.findall(f[8]))
            symbol = a.get("gene_name")
            if symbol not in wanted:
                continue
            key = f[0],symbol
            lo, hi = int(f[3])-1,int(f[4])
            gid = a["gene_id"].split(".")[0]
            gene = genes.setdefault(key, Gene(gid,f[6],lo,hi))
            if gene.gene_id != gid or gene.strand != f[6]:
                raise ValueError(f"Ambiguous GTF symbol {symbol} on {f[0]}")
            gene.start, gene.end = min(lo,gene.start),max(hi,gene.end)
            if f[2] == "exon":
                gene.transcripts[a["transcript_id"]].add((lo,hi))
    return genes


def union_bp(intervals, start, end):
    total, cursor = 0, start
    for a,b in sorted(intervals):
        a,b = max(a,cursor),min(b,end)
        if b > a:
            total += b-a
            cursor = b
    return total


def load_events(path, fasta, tandem, wanted):
    events = {}
    with open_text(path) as source:
        for line in source:
            if line.startswith("##reference=") and re.search(r"grch37|hg19|chm13|hg18|hs37d5",line,re.I):
                raise ValueError("Reference header conflicts with GRCh38")
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split("\t",3)
            if len(fields)<3:
                raise ValueError("Malformed VCF row")
            key = fields[2]
            if key not in wanted:
                continue
            if key in events:
                raise ValueError("Duplicate VCF ID: "+key)
            try:
                events[key] = parse(line,fasta,tandem)
            except ValueError as exc:
                events[key] = str(exc)
    return events


def target_geometry(event, gene, tx, fasta, shifts):
    base = dict(kind=event.kind, gene_id=gene.gene_id)
    all_exons = {x for xs in gene.transcripts.values() for x in xs}
    if not all_exons:
        raise ValueError("GTF has no exons for target")
    base["annotation_exon_bp"] = union_bp(all_exons,gene.start,gene.end)
    if event.kind == "BND":
        matches = [k for k in gene.transcripts if k == tx or ("." not in tx and k.partition(".")[0]==tx)]
        if len(matches) != 1:
            raise ValueError("BND requires a single annotated transcript on the local chromosome")
        transcript = matches[0]
        exons = gene.transcripts[transcript]
        starts = [junction_start(event,fasta.lengths,s) for s in shifts]
        mask = common_exons(event,exons,starts)
        tss = min(a for a,b in exons) if gene.strand=="+" else max(b for a,b in exons)-1
        base.update(method="shared_transcript_exons",transcript=transcript,exons_in_mask=len(mask),
                    transcript_exons=len(exons),exonic_bp=sum(b-a for a,b in mask),interpretation="local_junction")
    else:
        starts = [native_start(event,gene,fasta.lengths[event.chrom],s) for s in shifts]
        mask = None
        tss = gene.start if gene.strand=="+" else gene.end-1
        base["method"] = "official_gene_RNA_SEQ"
        alleles = event.alleles(fasta)
        if max(len(a) for a in alleles)>WIDTH:
            raise ValueError("Allele exceeds model sequence width")
        a, b = event.pos, event.end
        if event.kind == "LITERAL":
            a = event.pos-1
            ref, alt = alleles
            prefix = 0
            while prefix < min(len(ref),len(alt)) and ref[prefix] == alt[prefix]:
                prefix += 1
            suffix = 0
            while suffix < min(len(ref),len(alt))-prefix and ref[-1-suffix] == alt[-1-suffix]:
                suffix += 1
            a += prefix
            b -= suffix
        overlap = union_bp(all_exons,a,b)
        exonic_insertion = a == b and any(x < a < y for x,y in all_exons)
        base.update(changed_interval_exon_bp=overlap,
                    interpretation="target_exon_affected" if overlap or exonic_insertion else "reference_gene_mask")
    for start in dict.fromkeys(starts):
        extent = union_bp(all_exons,start,start+WIDTH)
        if not extent:
            raise ValueError("No annotated target exon in model window")
        anchor_start = (junction_start(event,fasta.lengths,0) if event.kind=="BND"
                        else native_start(event,gene,fasta.lengths[event.chrom],0))
        tss_visible = start <= tss < start+WIDTH
        if event.kind == "BND":
            tss_visible &= tss < event.cut if event.local_left else tss >= event.cut
        meta = dict(**base,window_exon_bp=extent,window_start0=start,window_end0=start+WIDTH,
                    shift_bp=start-anchor_start,tss_in_window=tss_visible)
        data = event.junction(fasta,start) if event.kind=="BND" else alleles
        yield meta,data,mask


def score_event(event,gene,geometry,clients,contexts):
    for meta, data, mask in geometry:
        if not clients:
            yield {**meta,"status":"prepared","row_type":"geometry"}
        for name, model in clients.items():
            groups = [contexts] if name=="ag1" else [[c] for c in contexts]
            for group in groups:
                base = {**meta,"model":name}
                if name=="ag2" and model.catalog.get(group[0]) != "observed":
                    yield {**base,"context":group[0],"status":"no_observed_rna_seq","row_type":"context_median"}
                    continue
                try:
                    tracks = (model.junction(data,gene,meta["window_start0"],mask,group) if mask is not None
                              else model.native(event,gene,meta["window_start0"],data,group))
                    for t in tracks:
                        yield {**base,**t,"status":"scored","row_type":"track"}
                    for r in summaries(tracks,group,all_gtex=name=="ag1" and mask is None):
                        yield {**base,**r}
                except Exception as exc:
                    # SDK exceptions may carry payloads. Store the error class only.
                    yield {**base,"context":",".join(group),"status":"score_error:"+type(exc).__name__,
                           "row_type":"error"}


def run(args):
    files = [args.vcf,args.gtf,args.fasta,Path(str(args.fasta)+".fai"),args.targets]
    if args.output.resolve() in {p.resolve() for p in files}:
        raise ValueError("Output must differ from all inputs")
    fa = IndexedFasta(args.fasta)
    fa.verify_grch38()
    with open_text(args.targets) as fh:
        reader = csv.DictReader(fh,delimiter="\t")
        if not {"event_id","gene"}<=set(reader.fieldnames or ()):
            raise ValueError("Targets TSV requires event_id and gene")
        targets = [(r["event_id"],r["gene"],r.get("transcript") or "") for r in reader]
    if not targets or len(targets)!=len(set(targets)) or any(not g or e in ("",".") for e,g,t in targets):
        raise ValueError("Targets must contain unique event/gene/transcript rows with nonempty IDs")
    events = load_events(args.vcf,fa,args.assume_tandem,{r[0] for r in targets})
    genes = read_genes(args.gtf,{r[1] for r in targets})
    contexts = args.contexts.split(",")
    if args.cells:
        contexts += CELLS
    contexts = list(dict.fromkeys(contexts))
    if any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*:\d+",s) for s in contexts):
        raise ValueError("Specify ontology CURIEs in --contexts")
    shifts = [int(s) for s in args.shifts.split(",")]
    clients = {} if args.prepare_only else {name:Model(name) for name in args.models.split(",")}
    failures = 0
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with NamedTemporaryFile("w",dir=args.output.parent,encoding="utf-8",newline="",delete=False) as out:
        tmp = Path(out.name)
        try:
            writer = csv.DictWriter(out,FIELDS,delimiter="\t",lineterminator="\n")
            writer.writeheader()
            for eid,symbol,tx in targets:
                ident = dict(event_id=eid,gene=symbol)
                try:
                    event = events.get(eid,"Missing VCF ID")
                    if isinstance(event,str):
                        raise ValueError(event)
                    gene = genes.get((event.chrom,symbol))
                    if gene is None:
                        raise ValueError("Target is absent on local chromosome in GTF")
                    geometry = target_geometry(event,gene,tx,fa,shifts)
                    for row in score_event(event,gene,geometry,clients,contexts):
                        if row.get("lnfc") is not None:
                            row["adjusted_signal_change_pct"] = 100*math.expm1(row["lnfc"])
                        writer.writerow({**ident,**row})
                        failures += row["status"] not in ("scored","prepared")
                except ValueError as exc:
                    writer.writerow({**ident,"transcript":tx,"row_type":"error","status":"unscored: "+str(exc)})
                    failures += 1
            out.close()
            os.replace(tmp,args.output)
        finally:
            out.close()
            tmp.unlink(missing_ok=True)
    return int(bool(failures))


def main():
    p = argparse.ArgumentParser(description="Predict RNA-seq effects from a human GRCh38 VCF")
    p.add_argument("vcf",type=Path)
    for key in ("fasta","gtf","targets","output"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--models",default="ag1,ag2",help="Comma-separated ag1,ag2")
    p.add_argument("--contexts",default=",".join(BRAIN),help="Comma-separated RNA-seq ontology CURIEs")
    p.add_argument("--cells",action="store_true",help="Also score neural precursor cells and WTC11 iPSCs")
    p.add_argument("--shifts",default="0",help="Requested window offsets, e.g. --shifts=0,-32768,32768")
    p.add_argument("--prepare-only",action="store_true",help="Validate and reconstruct locally without model access")
    p.add_argument("--assume-tandem",action="store_true",help="Treat generic symbolic DUP as one direct tandem duplication")
    args = p.parse_args()
    try:
        return run(args)
    except (ValueError,OSError,ImportError) as exc:
        print(str(exc),file=sys.stderr)
        return 2


if __name__=="__main__":
    raise SystemExit(main())
