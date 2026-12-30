# Reproducibility notes

## Offline checks

Run from the extracted SpliceStudio directory. The supplied HTML already contains the compressed human reference, scoring weights, examples, validation summary and PowerPoint template. Python 3.12 and Node.js 24 were used in the release environment. The application has no package-install step.

```sh
python3 tools/build.py
node --check src/app.js
node tests/check.js .test-slides
node tools/exports.js
```

The core tests use the bundled NCBI data. Checks for malformed rows, missing or incompatible metadata, genotype routing, STAR fields and SpliceAI import also use temporary parser fixtures. Zero-valued placeholder fields are never presented as measurements or shipped as assay evidence. The FASTA equivalence check re-expresses the documented GH1 allele within its real genomic motif in memory. The supplied RefSeq example file always contains the unaltered reference.

## Optional validation dependencies

The PowerPoint inspection and external assay statistics use Python packages pinned in requirements-validation.txt. The basic app, build command and Node tests run without these packages.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements-validation.txt
.venv/bin/python tests/inspect_exports.py .test-slides
```

All five test exports opened as PowerPoint presentations with native shapes, valid XML, unique object IDs and no off-slide objects in the release checks. All five also converted to PDF with LibreOffice. The GH1 donor and MEN1 acceptor were visually inspected. Browser checks covered the two example workflows, gene search, the summary, methods, the new-analysis dialog and a PowerPoint download. Optional user-supplied RNA and SpliceAI inputs were checked at parser level. No matched clinical RNA cohort was used.

## Recreate from public sources

Work in a separate copy to retain the supplied snapshot. The following commands download external files and overwrite generated references or results in the working copy. Use several gigabytes of free disk and sufficient memory to hold one uncompressed chromosome and intermediate data.

```sh
python3 tools/reference.py --raw raw
python3 tools/examples.py --raw raw
.venv/bin/python tools/benchmark.py --raw raw
node tests/parity.js raw/parity.tsv
node tests/clinvar.js raw/clinvar.vcf.gz
python3 tools/build.py
node tests/check.js
node tools/exports.js
```

- **tools/reference.py** downloads MANE v1.4 GFF3 and summary files and UCSC chromosome FASTA files. It writes data/grch38.json and data/manifest.json. The chromosome-specific matrices leave out the scored chromosome. Duplicate boundaries on the same strand are counted once.
- **tools/examples.py** selects 14 NCBI ClinVar Variation IDs. Clinical assertions and sample metadata are excluded. It cross-checks three NCBI 300 kb regions against the hg38 chromosome files and extracts the unmodified FASTA intervals.
- **tools/benchmark.py** uses the authors' public processed MFASS data. It independently calculates loss scores and exon-clustered confidence intervals. The Python script writes an intermediate parity file under raw/ and summary statistics under tests/. No external assay sequences are redistributed in this package.
- **tests/parity.js** runs the same 5,001 public variants as VCF through the actual JavaScript engine. Its acceptance tolerance is 10⁻⁸ bits per locus. It also checks core-change agreement.
- **tests/clinvar.js** extracts records with the first GENEINFO symbol in the listed 22 genes. It recomputes the integration counts. The release-specific assertions apply only to the recorded ClinVar SHA-256.
- **tools/exports.js** regenerates the included TSV and editable PowerPoint outputs with the same code that runs in the browser.

The ClinVar current-release URL moves over time. Record identifiers or placements can change. Compare input SHA-256 values with the original [NCBI example manifest](examples/sources.json), [reference manifest](data/manifest.json), and [assay record](tests/mfass.json) before claiming an exact reproduction. A release-matched source file can be placed in raw/ under its manifest key before running the relevant command. A change in Python or zlib can affect compressed bytes without changing the decoded reference. Never reinterpret new results as the original snapshot.

## Files and safeguards

- src/index.html, src/style.css and src/app.js provide the user interface. src/engine.js runs in a local worker. src/export.js and src/blank.json produce editable, single-slide OOXML files. External database links are optional.
- tests/mfass.json and tests/clinvar.json are numeric summaries from the public data checks. examples/exports/ holds the reproducible worked examples.
- The package excludes source downloads, personal files, clinical genotype records, credentials and patient metadata. Avoid adding sensitive files to a repository. The supplied ignore patterns are a convenience, not an access control.
- The research screen does not implement a medical-device workflow, an ACMG/AMP classification system, or a clinically calibrated risk model.
