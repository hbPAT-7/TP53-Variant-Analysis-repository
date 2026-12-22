# TP53 variant analysis on GRCh38

How many different changes can ClinVar report at one position in the human TP53 gene? This Python project follows public records from NCBI through reference checks, allele classification, Ensembl Variant Effect Predictor (VEP) and a reproducible report. The interactive dashboard runs locally.

**[Read the four-page report](report/final_report.pdf)** · [Explore the cleaned CSV](data/processed/tp53_variants.csv) · [Check the counts](results/summary.csv) · [Review the exclusions](data/processed/excluded.csv)

![Records per genomic position on chromosome 17](results/figures/genomic_positions.png)

## Findings from the saved run

The ClinVar summary dated **15 December 2026** was retrieved on **22 December 2026**. Of 3,969 exact TP53 records on GRCh38, 3,942 passed quality checks and occupied 1,689 distinct positions.

| Question | Observation | Evidence |
| --- | --- | --- |
| Which changes occur? | 2,773 single nucleotide variants (70.3%), 715 deletions, 312 insertions and 142 complex replacements | [Variant types](results/figures/variant_distribution.png) |
| Where do records coincide? | The maximum was 10 records anchored at chr17 position 7,676,040. Multiple alleles can share one anchor. | [All positions](results/positions.csv) |
| What did ClinVar report? | 952 records had uncertain significance, 537 had conflicting classifications and 123 lacked a reported germline classification. | [Clinical classifications](results/figures/clinical_significance.png) |
| What kind of review occurred? | 1,745 records had one submitter providing criteria. Expert panels reviewed 191. | [Review status](results/figures/review_status.png) |
| What did VEP predict? | Of 250 sampled alleles with a MANE Select match, 87 had only a missense term and 7 had both missense and splice-region terms. | [Consequence combinations](results/figures/consequences.png) |

The denominator for each full-table count is one record per retained ClinVar Variation ID. A record can summarize multiple submissions. The data describe an archive of reported variants. They cannot estimate population allele frequency, individual cancer risk or treatment response. Review status describes how classifications were evaluated. A predicted molecular consequence cannot establish causation.

## Run the project

Use Python 3.12 on Linux or macOS, or in WSL on Windows. From the project directory, create an isolated environment and install the packages.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-dev.txt
python -m scripts.pipeline
python -m pytest -q
streamlit run dashboard.py
~~~

For just the pipeline and dashboard, install [requirements.txt](requirements.txt) instead. The default run needs no network after installation. It rebuilds the CSVs, figures and PDF from [small saved inputs](data/snapshot/). Use `python -m scripts.pipeline --out runs/replay` to leave the published results untouched.

**Try a two-minute investigation.** Search for `rs11540652` in the sidebar and open **Records**. Compare the three alternate alleles at 7,674,220. Search for Variation ID `12356` to isolate one. Reset, choose **Deletion** and check **Only VEP-annotated records**. The display narrows from 715 to 36. Select a region with the slider to filter all tabs or download just the selected records.

## Follow the notebooks

Run `jupyter lab` in the active environment. The notebooks also contain saved results for reading on GitHub.

1. [Inspect the data and missing values](notebooks/01_data_exploration.ipynb)
2. [Validate coordinates, alleles and normalization](notebooks/02_data_cleaning.ipynb)
3. [Compare review status with classifications and replay VEP](notebooks/03_variant_analysis.ipynb)
4. [Explore position counts at different resolutions](notebooks/04_visualization.ipynb)

## Refresh from public databases

~~~bash
python -m scripts.pipeline --refresh --out runs/new --vep-count 250
streamlit run dashboard.py -- --run-dir runs/new
~~~

The refresh downloads [NCBI's compressed ClinVar summary](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz) and [its integrity marker](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz.md5), verifies the download, streams the table and fetches a RefSeq interval. Allow at least 1 GB of free space. The saved run used a 460 MB compressed source. The full raw data stay out of Git. Each output directory includes its own source projection, reference, VEP extract, report, statistics and QC file. Use a new directory to keep prior runs.

The default refresh queries at most 250 unique eligible alleles in batches of 25. Set `--vep-count 0` for no VEP requests. A new release may change records, transcripts and predictions. Replay a completed refresh without contacting the databases with `python -m scripts.pipeline --snapshot runs/new/data/snapshot --out runs/replayed`.

### Start from a local summary or ClinVar VCF

~~~bash
python -m scripts.pipeline --input data/raw/variant_summary.txt.gz --out runs/local
python -m scripts.pipeline --input data/raw/clinvar.vcf.gz --out runs/vcf
python -m scripts.compare . runs/vcf runs/comparison.json
~~~

Supply your own copy of the [GRCh38 ClinVar VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz) for the second command. A plain or gzip-compressed ClinVar summary or VCF is accepted. Local input uses the bundled reference and sends nothing to Ensembl by default. To request predictions for **public** alleles, add `--vep-count 50`. Only chromosome, position, reference and alternate alleles go into VEP requests. Do not use private or patient data.

The VCF reader needs a GRCh38 reference declaration, numeric ClinVar IDs and GENEINFO. It skips multigene records and keeps germline CLNSIG and CLNREVSTAT separate. Some NCBI VCFs omit contig declarations, which can produce htslib warnings during sequential reading. An absent or conflicting genome build stops the run.

In the [independent VCF cross-check](results/vcf_crosscheck.json), all 3,925 retained records from the 15 December 2026 VCF agreed with the summary on position, REF, ALT, type, clinical significance and review status. The summary retained 17 more Variation IDs. The files have [different inclusion rules](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/). The comparison lists those IDs without inferring a reason for each difference.

## How the pipeline works

| Stage | Method |
| --- | --- |
| [Source selection](scripts/data_loader.py) | Read exact TP53 entries, count assemblies separately and use GRCh38 only. Require the VCF position and allele columns together. The summary scan uses bounded memory for the national table. |
| [Preprocessing](scripts/preprocessing.py) | Check chromosome 17 and the supplied accession. Compare REF with [RefSeq NC_000017.11](https://www.ncbi.nlm.nih.gov/nuccore/NC_000017.11) from bases 7,570,000 through 7,700,000. Keep normalized anchors in the inclusive [Ensembl TP53 interval](https://rest.ensembl.org/lookup/symbol/homo_sapiens/TP53?content-type=application/json) 7,661,779–7,687,546, fixed to ENSG00000141510.21. |
| [Representation](scripts/variant_classifier.py) | Trim redundant bases and left-align repeat indels. Use SNV for a single-base substitution because a population frequency threshold has not been established. Count pure additions and removals separately from complex replacements. |
| [Annotation](scripts/annotation.py) | Rank distinct chromosome, position, REF and ALT keys by SHA-256 for a deterministic sample. Skip alleles if REF or ALT exceeds 100 bases. Check the [VEP response](https://rest.ensembl.org/documentation/info/vep_region_post) against the echoed input, allele representation, coordinates, assembly, TP53 gene and MANE Select transcript before joining. |
| [Statistics](scripts/statistics.py) | Count retained records by type, anchor, reported label, review and annotation status. Count each combination of predicted terms once per matched record. |
| [Reporting](scripts/visualization.py) | Generate five figures and the PDF directly from the run. Charts group low-count categories for readability. The summary CSV retains every category. |

### Read a result row

- **VariationID** links to a [ClinVar variation record](https://www.ncbi.nlm.nih.gov/clinvar/variation/12356/). **dbSNP** is an optional rsID that can group several alleles.
- **Position** is a one-based VCF anchor on the forward reference strand. **Reference** and **Alternate** include required padding for indels. **VariantType** describes the allele edit.
- **ClinicalSignificance** and **ReviewStatus** preserve germline labels. Combined and conflicting assertions remain visible. Missing values become *Unreported*.
- **AnnotationStatus** distinguishes matched predictions, unsampled alleles, length exclusions and missing MANE matches. Empty prediction fields do not mean benign.
- **Consequence** joins simultaneous terms with `&`. **Transcript**, **MANE**, **HGVSc**, **HGVSp** and **Impact** contain available Ensembl annotations. The saved run used Ensembl release 116 and the TP53 MANE Select pair ENST00000269305 and NM_000546.6. Transcript choice can affect the result.

### Quality and reproducibility

The [QC manifest](results/qc.json) records missing values, duplicate checks, source columns, version information, dates and checksums. The saved run excluded 20 missing alleles, two ambiguous alleles, four anchors outside the interval and one unchanged allele. Symbolic and multiallelic fields also receive explicit exclusion reasons when encountered. Duplicate Variation IDs keep the first usable record. Distinct IDs sharing one normalized allele are counted independently and flagged in QC.

The exact gene, assembly, anchor and allele filters can exclude flanking or structural changes. The VEP sample excludes 11 long alleles and leaves 3,681 other records unsampled. The included VEP extract stores only the response fields needed for matching and reporting. The tests rebuild the tables offline and check them against the published CSVs. GitHub Actions is configured to run tests and execute the notebooks on pushes and pull requests.

For background, see [ClinVar identifiers](https://www.ncbi.nlm.nih.gov/clinvar/docs/identifiers/), [ClinVar review status](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/), [NCBI MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) and [Ensembl VEP](https://www.ensembl.org/info/docs/tools/vep/index.html).
