# VCF to tissue-specific RNA-seq predictions

Score a human GRCh38 VCF against selected genes using the hosted AlphaGenome 1 and AlphaGenome 2 models. The output contains signed RNA-seq predictions for individual tracks and tissue summaries. One target row identifies the VCF record, the gene and, for a breakend, the transcript used to measure the effect of the local junction.

## Run

Use Python 3.11 or later, an uncompressed GRCh38 FASTA with UCSC chromosome names, its matching samtools index, and a GENCODE GRCh38 GTF. The study used GENCODE v46. Install the SDK in a virtual environment. Configure your own `ALPHAGENOME_API_KEY` in the environment for hosted inference. Alternatively, supply separate `ALPHAGENOME1_API_KEY` and `ALPHAGENOME2_API_KEY` values.

```sh
python -m pip install .
samtools faidx hg38.fa

# Validate the VCF, GTF, predicted windows and shared exon coverage locally.
python -m svexpr examples/synthetic.hg38.vcf --targets examples/synthetic.targets.tsv \
  --fasta hg38.fa --gtf gencode.v46.annotation.gtf.gz --prepare-only --output results/geometry.tsv

# Both all-folds models in three brain tissues, with neural precursor and WTC11 iPSC tracks.
python -m svexpr examples/synthetic.hg38.vcf --targets examples/synthetic.targets.tsv \
  --fasta hg38.fa --gtf gencode.v46.annotation.gtf.gz --cells --output results/synthetic.tsv

# Study deletions, including the two expected out-of-window target pairs.
python -m svexpr examples/analyzed/deletions.hg38.vcf --targets examples/analyzed/deletions.targets.tsv \
  --fasta hg38.fa --gtf gencode.v46.annotation.gtf.gz --shifts=0,-32768,32768 --output results/deletions.tsv

# SIX3 deletion and local AUTS2 derivative junction.
python -m svexpr examples/analyzed/khabarova_modeled.hg38.vcf --targets examples/analyzed/khabarova_targets.tsv \
  --fasta hg38.fa --gtf gencode.v46.annotation.gtf.gz --cells --shifts=0,-32768,32768 --output results/followup.tsv
```

The HBB examples are synthetic alleles placed at reference-checked bases on chromosome 11. [Study example inputs and their scope](examples/analyzed/README.md). Run the offline regression suite with `python -m unittest discover -s tests -v`. From a source checkout the tests and `--prepare-only` require only the Python standard library.

The CLI was also exercised against both hosted models with SDK 2.0.0 using a synthetic SNV and the two follow-up events. The four central-window cortex estimates for the SIX3 deletion and the AUTS2 junction reproduced the archived study results. The AUTS2 comparison covered 5,630 bases across exons 5–19 of the specified transcript.

## Inputs and allele conventions

Supply a tab-delimited targets file headed `event_id`, `gene`, `transcript`. A gene is a GENCODE gene symbol. Use a transcript ID for a BND and leave that field empty for native gene scores. A transcript in a native row does not change the SDK's gene mask. One VCF record can have multiple target rows. Each VCF ID must be unique among selected records. Input can be plain text or gzip. Select and normalize one ALT per record in advance. FILTER must be PASS or missing. Genotypes, carrier status, ploidy and phasing are outside this per-allele calculation.

| VCF input | Interpretation |
| --- | --- |
| Literal REF and ALT | SNV, substitution, insertion or deletion. The full REF is verified against FASTA. |
| `<DEL>` | Delete POS+1 through END inclusive, preserving the base at POS. |
| `<DUP:TANDEM>` | Insert one forward copy of POS+1 through END immediately after the padding base at POS, before the source copy. Generic `<DUP>` needs the explicit `--assume-tandem` option. |
| `<INV>` | Reverse-complement POS+1 through END as a simple inversion. |
| Paired-breakend ALT, e.g. `G]chr3:1234]` | Retain the local lower-coordinate side through the anchor and join it to the reverse complement of the partner's lower-coordinate side through position 1234. All four VCF bracket orientations and explicit junction insertions are supported. |

Symbolic spans require END or SVLEN. Exact breakpoints, nonempty partner flanks and an appropriate reference are required. BND is interpreted one local adjacency at a time. To score a gene on the partner chromosome, supply its reciprocal record and target row. Additional adjacencies, copy number changes and phased combinations require separate reconstruction. Unknown insertion sequence, single-ended breakends and imprecise intervals yield explicit errors. Alleles longer than the model window cannot receive native gene scores.

## Scoring

**Contiguous variants.** The window is 1,048,576 bp and contains the entire reference allele and the annotated target gene start on its transcribed strand. Window placement maximizes gene coverage and centers the combined interval when it fits. The SDK's recommended RNA_SEQ scorer uses a gene-level exon mask. Partial coverage is recorded as `window_exon_bp` versus `annotation_exon_bp`. A target gene disrupted or duplicated by the event needs interpretation beyond a nearby-gene regulatory hypothesis. The predicted RNA-seq changes do not directly measure copy dosage or cellular expression in a carrier.

The `target_exon_affected` flag identifies overlap with annotated exons or insertion inside an exon. For an inversion or duplication containing the gene, the score follows the reference gene annotation. Transcript orientation, fusion expression and total copy dosage require separate analysis.

**Breakends.** Reference and derivative sequence windows have equal length and share the local flank in forward reference orientation. The readout averages 1-bp RNA-seq signal over complete exons of the requested transcript that are common to both sequences and every requested window placement. The same bases are compared on the same strand for each track. `exons_in_mask`, `transcript_exons`, `exonic_bp` and `tss_in_window` document the readout. A subset of exons indicates model-window coverage. It does not establish deletion of the remaining exons. Missing exons or promoters limit inference about full-length transcript abundance.

**Contexts.** Native AG1 scores include per-track and per-tissue GTEx results, the signed track with largest absolute effect and the median of tissue medians, with each tissue weighted equally. Sample counts follow the installed model's metadata. AG2 reports the median of finite, strand-compatible tracks for each requested condition with observed RNA-seq data. Default ontology IDs are UBERON:0001870 (frontal cortex), UBERON:0001954 (Ammon's horn/hippocampus) and UBERON:0002037 (cerebellum). For matching these contexts in AG1 the GTEx labels are Brain_Cortex, Brain_Hippocampus and Brain_Cerebellum. Use `--cells` for CL:0011020 and EFO:0009747 (WTC11 iPSC). Override the panel with `--contexts`. Breakend AG1 runs request only the specified contexts and omit the all-GTEx summaries. Context selection precedes inference. See also the [AlphaBench expression benchmark](https://github.com/dpanc2/AlphaBench/tree/main/benchmarks/expression).

The original Tomsk AG1 frontal-cortex comparison uses GTEx `Brain_Frontal_Cortex_BA9`; select its `gtex_tissue_median` row. The focused junction panel uses `Brain_Cortex` for AG1. Both are explicitly labeled in native AG1 results if the tracks are available.

**Results.** Filter TSV rows on `row_type` and `status`. The `lnfc` column contains the native signed RNA_SEQ raw score or, for junctions, ln[(ALT mean + 0.001)/(REF mean + 0.001)]. The adjusted signal change is 100 × [exp(lnfc) − 1]. Positive values indicate more predicted RNA-seq signal on the alternate allele. Scores are model estimates, and the traffic through the API includes the allele or input sequences. Window sensitivity can be tested by specifying shifts. Offsets are clamped to fit complete input alleles and feasible reference/partner flanks. Consult the emitted coordinates for actual placement.

Successful scores, partial results and reasons for missing data are written together. Exit 0 indicates all requested outputs were generated, exit 1 identifies missing scores or unscorable targets, and exit 2 indicates invalid invocation or unavailable input. Missing estimates have an empty score. Rerunning replaces the output TSV atomically.

The reference reader, window-placement policy and AG1 GTEx aggregation follow the original CNV expression scoring workflow. Model interfaces follow the [AlphaGenome SDK](https://github.com/google-deepmind/alphagenome) and the breakend grammar follows the [VCF specification](https://samtools.github.io/hts-specs/VCFv4.3.pdf).
