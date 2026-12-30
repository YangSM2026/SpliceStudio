# Reference, method and evaluation

## Reference scope

SpliceStudio 1.0.0 uses the [NCBI MANE human v1.4 release](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/) on GRCh38.p14. The index selects the primary chromosome rows for chr1–22, chrX and chrY, excluding alternate loci and MANE Plus Clinical transcripts. Of the 19,276 primary Select rows, 1,090 are single-exon transcripts and 18,186 have splice junctions. The latter supply 182,989 annotated introns and 365,978 transcript-specific donor and acceptor windows. The [manifest](data/manifest.json) identifies each reference file. The local bases came from the [UCSC hg38 primary chromosome FASTA files](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/). Repeat masking was converted to uppercase.

Each junction stores 25 bases on each side of the boundary. This region provides context for local REF checks and manual review. The scored regions are shorter.

| Site | Transcript offsets | Bases | Core |
| --- | --- | ---: | --- |
| Donor | −3 through −1 and +1 through +6 | 9 | +1, +2 |
| Acceptor | −20 through −1 and +1 through +3 | 23 | −2, −1 |

A cut is the number of genomic bases to the left of a boundary on the forward reference. At genomic position p the zero-based displacement is p − cut − 1 on the plus strand and cut − p on the minus strand. Negative displacements are displayed unchanged. Zero and higher displacements are displayed after adding one. This avoids a zero offset. The exon number is in 5′ to 3′ transcript order. Genomic REF and ALT stay in forward orientation in the input and TSV. The diagram and motif fields use transcript orientation. For a minus-strand transcript the sequence is reverse complemented.

VCF SNVs are analyzed one ALT at a time. A row is emitted for each junction whose stored context overlaps the reference allele. The REF allele must fit and match before a score can be issued. A change outside the motif, even at donor +7, receives no local score. The software reports counts for records outside every indexed region. The run log includes the first 1,000 exclusion references. Symbolic alleles, ambiguous VCF alleles and alleles longer than 1,000 bases are excluded. With no recognized build declaration the software warns and assumes GRCh38. An assembly check is not a substitute for verifying provenance.

The FASTA path compares complete genomic motifs. Multiple differences in a single window are scored together. FASTA partial windows, ambiguous bases within the motif and unplaced sequences cannot be scored. The orientation check looks at overlapping 50-base windows. With at least 20 comparable bases, more than 25% disagreement triggers a warning. Strong reverse-complement agreement above 94% in that situation triggers rejection. These checks are heuristics. They cannot replace alignment or reveal all coordinate errors.

## Local motif score

The algorithm uses two position-specific weight matrices for each held-out chromosome. For each site type, distinct reference boundaries are identified by chromosome, cut and strand. The training motifs include annotated noncanonical sites. Motifs containing ambiguous bases are excluded and duplicate sites are counted once. The index includes 182,790 distinct donor sites and 182,762 distinct acceptor sites before chromosome exclusion.

For a site on chromosome c, all counts come from other chromosomes. Let n(j,b) denote the count of base b at motif position j and N denote the number of training sites. Add 0.5 to each of the four base counts and use a uniform background.

```text
w(j,b) = log2(4 × [n(j,b) + 0.5] / [N + 2])
S(sequence) = sum over j of w(j, sequence[j])
Δ = S(query) − S(reference)
```

Weights are stored to nine decimal places. For an SNV, the change reduces to the difference between the two weights at the substituted position. The model assumes independence across motif positions. A two-bit decrease corresponds to a fourfold reduction in the product of the fitted base frequencies. It cannot be interpreted as a fourfold change in RNA abundance or a probability of splice loss.

Neither ClinVar classifications nor functional-assay labels entered these matrices. The matrix is a local statistical method, distinct from MaxEntScan and SpliceAI. Holding out the chromosome excludes the test locus itself from the counts. It does not remove all paralogs or sequence homology across chromosomes.

Any core difference is displayed first as a core change. For other positions, Δ ≤ −2 is categorized as weaker and Δ ≥ +2 as stronger. These cutoffs are descriptive and are not calibrated clinical criteria. Small shifts, core gains and unchanged sites must be read with the reference and query sequences. Abnormal RNA outcomes can occur outside these windows.

## Independent evidence

The VCF parser accepts the standard [SpliceAI INFO layout](https://github.com/Illumina/SpliceAI), with allele, symbol, four delta scores in AG/AL/DG/DL order and four offsets. The app only matches the literal genomic ALT and gene symbol. The external scores retain their own scale. An imported-only row is unverified. The maximum and full set of scores are available separately. Individual external scores may refer to other transcripts or nearby positions.

The optional [STAR](https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf) junction file uses chromosome, first and last intronic base, and strand 1 or 2. Only column 7, the unique-read count, is displayed. For internal exons the app also looks for the exact junction bypassing that exon. Missing or unknown-strand observations are left absent, never imputed as zero. Duplicate matching junctions raise an error. Count differences require suitable controls and adequate expression. No inference of phase, allele-specific splicing, percent spliced in, or causation is made.

Conditional frame predictions apply only to fully coding internal exons with coding bases on both sides. If the entire exon were removed, a coding length divisible by three would retain frame. Transcript rescue, alternative translation initiation, exon combinations, RNA degradation and protein effects are outside the model.

## Experimental evaluation

The independent data are the [MFASS study by Chong et al.](https://pubmed.ncbi.nlm.nih.gov/30503770/) and the [authors' published data](https://github.com/KosuriLab/MFASS). The task is to rank strong loss of exon recognition in this minigene assay using −Δ bits. We used the published strong_lof labels, retaining mutant records with a definite TRUE or FALSE. The score uses no fitted outcome intercept and makes no probability claim.

The published data contain 27,733 labeled SNVs including 1,050 positives. We excluded 236 without an exact matching internal MANE exon and 22,496 outside the scoring windows. Both exon coordinates, strand, reference allele, and full reference and query motifs had to agree. This left **5,001 distinct variants from 1,771 exons**, including **558 positives**. Coverage was **18.0%** of all labeled variants and **53.1%** of positives. The remaining 492 positives were outside the evaluated set.

| Matched subset | n | Positives | AUROC (95% CI) | Average precision (95% CI) |
| --- | ---: | ---: | --- | --- |
| All matched motifs | 5,001 | 558 | 0.868 (0.850–0.884) | 0.583 (0.532–0.633) |
| Excluding the two core bases | 4,788 | 380 | 0.814 (0.791–0.834) | 0.320 (0.272–0.373) |

Percentile intervals use 1,000 bootstrap draws of exon identifiers with replacement, keeping all rows in each sampled exon together. These intervals describe sampling uncertainty in the matched assay subset. They do not address assay selection, model choice or generalization to human tissues.

At the descriptive review rule of any core change or a decrease of at least 2 bits, the matched set included 367 true positives, 469 false positives, 191 false negatives and 3,974 true negatives. Sensitivity was 65.8%, specificity 89.4% and positive predictive value 43.9% on that selected subset. When considering the entire assay panel, 367 of 1,050 known positives were both in scope and flagged. The screen is unsuitable as a stand-alone exclusion test. The result does not establish clinical diagnostic performance or identify a specific isoform.

The source snapshot, all numeric details and full-precision intervals are in [tests/mfass.json](tests/mfass.json). The independent Python calculation agreed with the JavaScript workflow on all 5,001 matched deltas to within 10⁻⁸ bits. The largest observed absolute discrepancy was 7.11 × 10⁻¹⁵ bits.

## Additional integration check

The public [ClinVar GRCh38 VCF](https://www.ncbi.nlm.nih.gov/clinvar/docs/downloads/) dated 28 December 2026 was filtered to records with the first GENEINFO symbol among the 22 symbols in [tests/clinvar.json](tests/clinvar.json). This selection includes the 14 examples. Of 51,268 records, 34,721 lay outside the stored contexts and 203 were unsupported. The screen returned 16,465 overlapping junction rows and verified REF for 16,112 of these, with zero REF mismatches. For the other 353 rows, the full reference allele extended beyond the stored context. A long allele can overlap several sites. The screen issued 4,778 local scores. These are ingestion and coordinate checks. ClinVar labels are not RNA ground truth.

## Interpretation and sources

- The [MANE release](https://ncbiinsights.ncbi.nlm.nih.gov/2024/10/28/mane-v1-4-mane-select-non-coding-genes/) supplies one selected transcript where available. A clinically relevant alternative transcript may be missing.
- [ClinVar 15970](https://www.ncbi.nlm.nih.gov/clinvar/variation/15970/) and [15975](https://www.ncbi.nlm.nih.gov/clinvar/variation/15975/) summarize external GH1 evidence. Their evidence notes are limited to these exact reference-verified alleles.
- [Jaganathan et al., Cell, 2019](https://doi.org/10.1016/j.cell.2018.12.015) describes SpliceAI. SpliceStudio ships no SpliceAI weights or precomputed score database.
- [ClinGen SVI splicing guidance](https://clinicalgenome.org/docs/application-of-the-acmg-amp-framework-to-capture-evidence-relevant-to-predicted-and-observed-impact-on-splicing-recommendations/) discusses the distinction between computational and observed splicing evidence.

The screen does not search for de novo cryptic splice sites, distal regulatory changes, branch points or tissue-specific splice patterns. Unprioritized variants can still be functionally important. A clinical interpretation requires independent evidence and professional review.
