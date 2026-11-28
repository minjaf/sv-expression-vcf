# Rearrangements used in the expression analysis

All coordinates use GRCh38. These are site-only VCFs. Each record describes an allele or one oriented junction. The target tables associate a VCF record ID with a candidate gene.

| VCF | Targets | Scope |
| --- | --- | --- |
| [deletions.hg38.vcf](deletions.hg38.vcf) | [deletions.targets.tsv](deletions.targets.tsv) | Thirteen distinct deletions selected for their proximity to neurodevelopmental candidate genes. The source selection contained fourteen records, including two with the same interval. Two independent deletions were paired with CHD8. |
| [khabarova_modeled.hg38.vcf](khabarova_modeled.hg38.vcf) | [khabarova_targets.tsv](khabarova_targets.tsv) | The modeled deletion near SIX3 and the local chr7–chr3 junction near AUTS2. See the [coordinate and orientation notes](khabarova_provenance.md) for differences between the model inputs and the publication. |

With a one-megabase model window, the complete deletion and the CHD8 transcription start do not fit together for either CHD8 record. In the original run, both records were reported as unscored. Eleven distinct deletion–gene pairs in the first VCF yielded results in both models.

For a symbolic deletion, `POS` is the base immediately before the first deleted base and `END` is the last deleted base (both are one-based). The AUTS2 breakend is a local reconstruction of one derivative in a complex event. It does not describe all derivative chromosomes. The CSV/TSV outputs are predictions of allelic RNA signal. The measured allele fractions for the published comparison are given in [Khabarova et al., Genome Medicine (2026)](https://doi.org/10.1186/s13073-026-01820-w).
