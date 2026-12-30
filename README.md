# SpliceStudio 1.0.0

SpliceStudio screens changes at annotated human splice junctions on GRCh38. It runs locally in a modern browser. The same reference and scoring functions support both VCF and coordinate-tagged genomic FASTA.

## Get started

1. Open **dist/index.html** in a current desktop browser. The separate SpliceStudio_1.0.0.html download is the same standalone file. No installation or server is needed.
2. Explore the NCBI ClinVar example or switch to **RefSeq FASTA**. Select a result to see the exon map, reference and query bases, local score, and evidence.
3. Choose **New analysis** for your own file or pasted text. Verify that the genome assembly is GRCh38 and that DNA is in the forward genomic orientation.
4. Inspect **Run summary** for excluded records, observations outside coverage, ambiguous bases and reference mismatches. An empty result set cannot exclude a splicing effect.
5. Use **Export** to save the selected junction as an editable PowerPoint, all result rows as TSV, or the run with quality checks as JSON. Search, sort and filter affect only the displayed list.

## Input formats

| Format | Expected contents |
| --- | --- |
| VCF, VCF.gz, BGZF | Tab-delimited #CHROM header and at least eight standard columns. Chromosome names can use 17, chr17 or the GRCh38 RefSeq accession NC_000017.11. Normalized, split records are recommended. |
| FASTA / FASTA.gz | One or more forward, ungapped genomic intervals. The first token must contain the accession or chromosome plus one-based inclusive coordinates. Each interval must have exactly the stated length and at most 10 Mb. |
| Optional RNA | A single GRCh38 STAR SJ.out.tab with nine columns. Only strand-specific junctions are matched. Read counts have no automatic effect on the DNA score. |

A valid FASTA header for the supplied GH1 record is `>NC_000017.11:63917101-63918900`. The app checks local motif sequences against the reference. It does not align transcript FASTA, unplaced reads, or indel-containing haplotypes. Verify interval identity yourself. A mismatch warning cannot catch every assembly or orientation error.

VCF sample 0 considers every ALT regardless of genotype. Positive numbers select the corresponding one-based sample column after FORMAT. Only called nonreference allele indices in GT are retained. The default FILTER setting includes PASS and the missing value (a dot). Phasing, allelic balance, genotype quality and patient relationships are outside scope. Split multiallelic sites before running if records require normalization.

## How to read results

- **Core change** marks a change in the two-base donor or acceptor core. The direction is shown separately in the signed score.
- **Weaker** and **Stronger** reflect changes of at least 2 bits in the local motif score. Smaller nonzero sequence changes are labeled **Small shift**. These are descriptive review categories.
- **Reference** means the complete submitted FASTA motif matches the genomic reference. Bases outside the motif can still differ.
- **Review**, **Unscored** and **REF mismatch** carry a reason. No local score is assigned to indels, VCF multibase alleles, mismatched REF or incomplete or ambiguous windows.
- **Imported** identifies an external SpliceAI annotation that lacks a matching local gene at this position. SpliceStudio reads existing SpliceAI annotations and does not run the SpliceAI model.
- The offset is relative to the splice cut in transcript direction. It is not a cDNA position or an HGVS assertion. A whole-exon frame statement is conditional on that exon being skipped.

The application has an explicit 75,000-result-row cap. Split larger inputs by chromosome or genomic region. Coordinate-sorted VCF is fastest. Regular and BGZF-compressed file inputs are streamed. Very large pasted text and JSON exports need additional memory.

## Public examples

The VCF contains 14 distinct ClinVar variants from GH1, MEN1 and AIP. They were selected for illustration and do not describe a single person. The FASTA contains three unaltered NCBI RefSeq genomic intervals, covering 36 junction motifs. All 900,000 bases of the three larger NCBI source regions agreed with the corresponding UCSC hg38 chromosome sequences. Source URLs, checksums and exact intervals are in [examples/sources.json](examples/sources.json).

The default GH1 example is [ClinVar 15970](https://www.ncbi.nlm.nih.gov/clinvar/variation/15970/). On the negative strand, chr17:63918016 C>T corresponds to NM_000515.5 c.291+1G>A. The exon 3 donor core changes from GT to AT. ClinVar submitters describe published evidence of exon 3 skipping. That observation is independent of the sequence score.

The [example outputs](examples/exports/) contain both TSV files and native, editable PowerPoint exports for GH1, MEN1 and AIP. The app exports figures in PowerPoint format. Exons are arranged in transcript order with schematic spacing.

## Research use and privacy

No sample data leave the page during analysis. The app has no telemetry, cookies, remote libraries or persistence of input data. External database links are optional and identify a record or transcript to the destination website when opened. Files, exported variants, sequence context, and RNA counts can be sensitive. Keep them on approved systems. Closing the tab ends the in-memory session. Browser history, local downloads and clipboard contents remain under your control.

This is a research screen. The local score is a sequence statistic. It cannot diagnose disease, assign pathogenicity, establish exon skipping or exclude a splicing abnormality. RNA studies, transcript relevance, tissue context and clinical evidence require independent evaluation. See [METHODS.md](METHODS.md) for the validation population and known failure modes.

## Build and test

The source package is complete for offline use. Run commands from the extracted project root.

```sh
python3 tools/build.py
node tests/check.js
```

The bundle step uses only Python's standard library and the included reference. For PowerPoint validation, install python-pptx in an isolated environment and run the following.

```sh
node tests/check.js .test-slides
python3 tests/inspect_exports.py .test-slides
```

For independent reproduction of the reference and the external tests, see [REPRODUCE.md](REPRODUCE.md). Those steps need public data access. The bundled HTML, two examples and core test suite run offline.
