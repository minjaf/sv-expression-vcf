# Two modeled rearrangements with published expression measurements

The VCF uses the GRCh38 inputs scored in this project. Its eight site-only columns contain no genotypes. Khabarova et al. (2026) report expression measurements for two unrelated individuals and give genomic coordinates at a slightly different resolution. [Clinical study, Figures 4 and 5](https://doi.org/10.1186/s13073-026-01820-w)

| Event | Modeled allele | Published evidence |
| --- | --- | --- |
| SIX3_DEL | The 128,280 bp deletion spans chr2:44,953,053–45,081,332, both endpoints included. VCF POS 44,953,052 is its left anchor. The deletion includes SIX2 and the regulatory analysis concerns adjacent SIX3. | Methods and Results report GRCh38 chr2:44,953,051–45,081,332. This start is two bases upstream of the modeled interval. The endpoints given in the paper span 128,282 bp inclusive, while the prose calls the deletion 95 kb. |
| AUTS2_JUNCTION | The recorded local derivative joins chr7 through position 70,878,619 to the reverse complement of chr3 through position 66,919,404. The join describes one modeled adjacency in a complex rearrangement. | Supplementary Table S1 lists 16 separate breakpoints. Its hg19 coordinates include chr7:70,343,606 and chr3:66,969,828. As single reference bases these map by UCSC liftOver to GRCh38 chr7:70,878,620 and chr3:66,919,404. The model uses the preceding chr7 base as the retained anchor. Table S1 provides positions without mate assignments or breakend orientations; the orientation in the VCF is a reconstruction assumption. |

For AUTS2 the centered 1,048,576-base sequence spans only the 3′ portion of the canonical transcript. Exons 5–19 (5,630 exonic bases) supply the shared RNA-seq readout for the local junction. All 19 exons lie upstream of the chr7 breakpoint. The breakpoint leaves the coding sequence intact.

The experimental comparator for SIX3 is targeted allele-specific cDNA sequencing in neural progenitor cells. At the informative marker the G allele contributed 34 of 671 reads across three biological replicates. The paper does not establish the phase of this G allele relative to the deletion. For AUTS2, targeted allele-specific expression measurements were balanced in the tested cells. Model percentages quantify a change in predicted signal relative to the reference input, while allelic read fractions describe the composition of transcripts within a sample.

[Supplementary Tables S1 and S10](https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-026-01820-w/MediaObjects/13073_2026_1820_MOESM2_ESM.xlsx) · [UCSC hg19-to-hg38 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz)
