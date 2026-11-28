"""RNA-seq scoring with the hosted AlphaGenome 2.0 SDK."""
import math
import os
from collections import defaultdict
from statistics import median

from .variants import WIDTH


BRAIN = ("UBERON:0001870", "UBERON:0001954", "UBERON:0002037")
CELLS = ("CL:0011020", "EFO:0009747")
GTEX_BRAIN = dict(zip(BRAIN, ("Brain_Cortex", "Brain_Hippocampus", "Brain_Cerebellum")))


def track_means(track, mask, start):
    import numpy as np
    if track is None or track.resolution != 1 or track.values.shape[0] != WIDTH:
        raise ValueError("Expected full-width 1-bp RNA-seq output")
    n = sum(b-a for a,b in mask)
    return sum(np.sum(track.values[a-start:b-start, :], axis=0, dtype=np.float64)
               for a,b in mask) / n


def summaries(tracks, contexts, all_gtex=False):
    rows = []
    for ctx in contexts:
        values = [r["lnfc"] for r in tracks if r["context"] == ctx]
        rows.append(dict(row_type="context_median", context=ctx, status="scored" if values else "no_eligible_tracks",
                         n_tracks=len(values), lnfc=median(values) if values else None))
    if all_gtex:
        tissues = defaultdict(list)
        for r in tracks:
            if r.get("gtex_tissue"):
                tissues[r["gtex_tissue"]].append(r)
        medians = []
        for tissue, items in sorted(tissues.items()):
            value = median(r["lnfc"] for r in items)
            medians.append(value)
            rows.append(dict(row_type="gtex_tissue_median", context=tissue,
                             status="scored", n_tracks=len(items), lnfc=value))
        if medians:
            flat = [r for items in tissues.values() for r in items]
            peak = min(flat, key=lambda r: (-abs(r["lnfc"]), r["gtex_tissue"], r["track"], r["track_strand"]))
            rows.append(dict(row_type="gtex_signed_peak", context=peak["gtex_tissue"],
                             track=peak["track"], status="scored", n_tracks=len(flat), lnfc=peak["lnfc"]))
            rows.append(dict(row_type="gtex_balanced_median", context="GTEx", status="scored",
                             n_tracks=len(flat), lnfc=median(medians)))
        else:
            rows.append(dict(row_type="gtex_signed_peak", context="GTEx",status="no_eligible_tracks",n_tracks=0))
    return rows


class Model:
    def __init__(self, name):
        if name == "ag1":
            from alphagenome.models.v1 import dna_client, variant_scorers
        elif name == "ag2":
            from alphagenome.models.v2 import dna_client, variant_scorers
        else:
            raise ValueError("Unknown model")
        key = os.environ.get("ALPHAGENOME" + name[-1] + "_API_KEY") or os.environ.get("ALPHAGENOME_API_KEY")
        if not key:
            raise ValueError("Set ALPHAGENOME_API_KEY")
        self.name, self.library = name, variant_scorers
        self.output_type = dna_client.OutputType.RNA_SEQ
        self.client = dna_client.create(key, model_version=dna_client.ModelVersion.ALL_FOLDS, timeout=120)
        if name == "ag1":
            self.catalog = {(r["name"],r["strand"]):r for r in self.client.output_metadata().rna_seq.to_dict("records")}
        else:
            self.catalog = dict(self.client.supported_conditions()[["condition","rna_seq"]].itertuples(index=False,name=None))

    def annotation(self, key, item, strand, contexts):
        if key[1] not in (".", " ", strand):
            return None
        if self.name == "ag1":
            row = self.catalog.get(key)
            if row is None:
                return None
            curie = row.get("ontology_curie")
            curie = curie if isinstance(curie, str) else ""
            tissue = row.get("gtex_tissue") if row.get("data_source") == "gtex" else ""
            tissue = tissue if isinstance(tissue, str) and tissue.strip() else ""
            if curie in GTEX_BRAIN and tissue != GTEX_BRAIN[curie]:
                curie = ""
            context = curie if curie in contexts else ""
            if not context and not tissue:
                return None
            return dict(context=context, gtex_tissue=tissue)
        context = item.get("biosample_curie")
        if context not in contexts or item.get("imputation_mode") != "observed":
            return None
        return dict(context=context, gtex_tissue="")

    def native(self, event, gene, start, alleles, contexts):
        from alphagenome.data import genome
        ref, alt = alleles
        interval = genome.Interval(event.chrom, start, start+WIDTH)
        variant = genome.Variant(event.chrom, event.pos, ref, alt)
        opts = {"merge_stranded_gene_tracks":False} if self.name == "ag1" else {"condition":contexts[0]}
        matrix, = self.client.score_variant(interval=interval, variant=variant,
                    variant_scorers=[self.library.RECOMMENDED_VARIANT_SCORERS["RNA_SEQ"]], **opts)
        if not matrix.n_obs:
            return []
        ids = matrix.obs["gene_id"].astype("string").str.split(".", n=1, regex=False).str[0]
        mask = ids.eq(gene.gene_id).fillna(False).to_numpy(dtype=bool)
        if not mask.any():
            return []
        data = self.library.tidy_anndata(matrix[mask,:], match_gene_strand=False, include_extended_metadata=True)
        rows = []
        for item in data.to_dict("records"):
            key = (item["track_name"],item["track_strand"])
            tags = self.annotation(key,item,gene.strand,contexts)
            score = float(item["raw_score"])
            if tags is not None and item["gene_strand"] == gene.strand and math.isfinite(score):
                rows.append(dict(**tags, track=key[0], track_strand=key[1], lnfc=score))
        return rows

    def junction(self, sequences, gene, start, exons, contexts):
        opts = ({"ontology_terms":list(contexts)} if self.name == "ag1"
                else {"conditions":[contexts[0],contexts[0]]})
        ref, alt = self.client.predict_sequences(list(sequences), requested_outputs=[self.output_type],
                        progress_bar=False, max_workers=2, **opts)
        rr, aa = ref.rna_seq, alt.rna_seq
        av, bv = track_means(rr, exons, start), track_means(aa, exons, start)
        alt_keys = {}
        for j, row in enumerate(aa.metadata.to_dict("records")):
            key = (row["name"],row["strand"])
            if key in alt_keys:
                raise ValueError("Ambiguous ALT track identity")
            alt_keys[key] = j, row
        seen, rows = set(), []
        for i, item in enumerate(rr.metadata.to_dict("records")):
            key = (item["name"],item["strand"])
            if key in seen or key not in alt_keys:
                raise ValueError("Track identity mismatch")
            seen.add(key)
            j, other = alt_keys[key]
            tags = self.annotation(key,item,gene.strand,contexts)
            if tags is None or not tags["context"]:
                continue
            if self.annotation(key,other,gene.strand,contexts) != tags:
                raise ValueError("Track annotations differ between REF and ALT")
            a,b = float(av[i]),float(bv[j])
            if min(a,b)<0 or not all(map(math.isfinite,(a,b))):
                continue
            rows.append(dict(**tags,track=key[0],track_strand=key[1],lnfc=math.log(b+.001)-math.log(a+.001),
                             ref_mean=a,alt_mean=b))
        if seen != set(alt_keys):
            raise ValueError("Extra tracks in ALT")
        return rows
