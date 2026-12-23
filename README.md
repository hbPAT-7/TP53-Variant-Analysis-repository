# Analyzing Genetic Variations in the Human TP53 Gene Using Python

Before a cell divides, it copies its deoxyribonucleic acid (DNA). When that DNA is damaged, a protein called p53 can pause cell division while the cell makes repairs. The **tumor protein p53 gene (TP53)** carries the instructions for making this protein. I chose this gene because problems with p53 can allow damaged cells to keep dividing.

I wanted to know **which type of DNA change appeared most often in TP53**. I compared records from ClinVar, a public database where labs report genetic variants. A variant is a difference from a shared reference sequence.

**[Read the four-page research report](report/final_report.pdf)** · [View the records](data/processed/tp53_variants.csv) · [See all counts](results/summary.csv)

## What I found

**2,773 of the 3,942 records (70.3%) showed a change in one DNA letter.** These changes are called single nucleotide variants (SNVs). Deletions were the next largest group, followed by insertions and complex replacements.

![A bar graph comparing 2,773 single-letter substitutions, 715 deletions, 312 insertions and 142 complex replacements](results/figures/variant_distribution.png)

Each record describes a different variant. Many people can have the same variant. These counts cannot tell us how common a change is in the population or predict a person's cancer risk.

## One change in the TP53 gene

I looked more closely at [ClinVar record 12356](https://www.ncbi.nlm.nih.gov/clinvar/variation/12356/). At position **7,674,220** on chromosome 17, the reference DNA has cytosine (C). The variant has thymine (T) in its place. The nearby letters also include guanine (G).

| Sequence | Four letters before | Position 7,674,220 | Four letters after |
| --- | --- | :---: | --- |
| Reference | CCTC | **C** | GGTT |
| Record 12356 | CCTC | **T** | GGTT |

The full ClinVar entry describes what happens in p53. At position 248 in the protein, one amino acid, arginine, is replaced by another, glutamine. I counted this as a single-letter substitution. Three other records start at the same DNA position. Two replace C with adenine (A) or G, and one adds a G directly after the C.

## What the five graphs show

| Figure | What I found | Why it matters |
| --- | --- | --- |
| [1. Types of changes](results/figures/variant_distribution.png) | About seven in ten records showed a single-letter substitution. | This answered my main question about the most frequent change in the records. |
| [2. Positions on chromosome 17](results/figures/genomic_positions.png) | The 3,942 records covered 1,689 positions. Ten different changes started at 7,676,040. | Counting positions alone would miss variants that start at the same place. |
| [3. Classifications](results/figures/clinical_significance.png) | For 952 variants the evidence was inconclusive. For 537, labs reported conflicting classifications. | Limited evidence and disagreement can both leave a question about disease unanswered. |
| [4. Review process](results/figures/review_status.png) | One submitter gave criteria for 1,745 records. Expert panels reviewed 191, including record 12356. | The review information tells us who evaluated a variant and how they reached a decision. |
| [5. Predicted effects](results/figures/consequences.png) | Of 250 records with predictions, 87 had only a missense prediction. Another seven had a missense prediction and a second effect. | A missense change replaces an amino acid. That change alone cannot establish whether a variant causes disease. |

Of the 87 records labeled only missense, ClinVar classified seven as benign and eight as pathogenic. The other records had several different labels, including 34 with uncertain significance. This comparison helped me see why scientists look at more than a protein prediction when they study a variant.

## How I used Python

I started with 3,969 TP53 records from the ClinVar file dated December 15, 2026, downloaded on December 22. I used Python to compare the records with the reference sequence on chromosome 17. I [excluded 27 records](data/processed/excluded.csv). Twenty had missing DNA letters, two had unclear letters, four fell outside the region I studied and one showed no change.

I used Ensembl's **Variant Effect Predictor (VEP)** to estimate possible effects for 250 variants. The remaining 3,692 have no prediction in this project. The protein description for record 12356 came directly from ClinVar because that record was outside the sample.

## Sources

- [MedlinePlus Genetics on TP53](https://medlineplus.gov/genetics/gene/tp53/) and [how variants are classified](https://medlineplus.gov/genetics/understanding/mutationsanddisorders/neutralmutations/)
- [ClinVar data files](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/), [record numbers](https://www.ncbi.nlm.nih.gov/clinvar/docs/identifiers/) and [review levels](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)
- [Reference sequence for chromosome 17](https://www.ncbi.nlm.nih.gov/nuccore/NC_000017.11) and [Ensembl's definitions of predicted effects](https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html)

## Optional technical details

<details>
<summary>Run the analysis and dashboard</summary>

The saved results above can be read without installing anything. To reproduce them, use Python 3.12 on Linux or macOS, or the Windows Subsystem for Linux. Run these commands from the project directory.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-dev.txt
python -m scripts.pipeline --out runs/replay
python -m pytest -q
streamlit run dashboard.py -- --run-dir runs/replay
~~~

For the analysis and dashboard alone, [requirements.txt](requirements.txt) is sufficient. Running `python -m scripts.pipeline` without a separate output folder rebuilds the saved tables, figures and report in place from [the saved inputs](data/snapshot/). Both options work offline after installation. The results table uses comma-separated values (CSV).

Try these searches in the saved run with all other filters cleared.

| Search | What it matches | Records |
| --- | --- | ---: |
| `12356` | One exact ClinVar identifier | 1 |
| `rs11540652` | A shared reference cluster number | 3 |
| `chr17:7,674,220` or `17:7674220` | All changes starting at this position, including one insertion | 4 |
| `p.Asp49Asn` | Part of a protein change description | 1 |

A number alone searches ClinVar identifiers. For example, `12` returns no records. Text can match part of a protein or coding change in Human Genome Variation Society (HGVS) notation. All filters apply together. Selecting the missense term includes every record with that term, including seven with a second prediction.

</details>

<details>
<summary>Data checks, predictions and file formats</summary>

- [Data selection](scripts/data_loader.py) uses the exact TP53 gene symbol and Genome Reference Consortium Human Build 38 (GRCh38). Biopython reads the saved chromosome 17 reference sequence, accession NC_000017.11.
- [Quality checks](scripts/preprocessing.py) compare the recorded reference letters to the sequence. Positions must fall between 7,661,779 and 7,687,546 inclusive, using the [Ensembl gene boundaries](https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000141510). These rules can exclude nearby changes, large structural changes and records that span several genes.
- [Variant classification](scripts/variant_classifier.py) trims shared ends and moves insertions and deletions in repeated sequences to the leftmost equivalent position. A single change can include an unchanged neighboring letter to mark its position. The project counts each retained ClinVar variation identifier once and flags duplicate sequences in the [quality report](results/qc.json).
- [Prediction matching](scripts/annotation.py) uses a repeatable ordering based on a hash of each unique change. The program skips a change if its reference or alternate sequence is longer than 100 letters. In the saved run, 11 exceeded this limit and 3,681 others fell outside the sample. For each of the 250 selected changes, the program checked the genome version, position, sequence and gene before keeping a prediction.
- All saved predictions use Ensembl release 116 and one shared version of the gene's instructions, called a transcript. The [Matched Annotation from the National Center for Biotechnology Information and the European Molecular Biology Laboratory's European Bioinformatics Institute (MANE) Select](https://www.ncbi.nlm.nih.gov/refseq/MANE/) pair is ENST00000269305 and NM_000546.6. Predictions can differ across transcripts.
- [Statistics](scripts/statistics.py) keep combined labels together. The [graphs](scripts/visualization.py) and [report](scripts/report.py) group smaller categories under “Other” for readability. [The full summary](results/summary.csv) lists each combination separately.
- In a [cross-check](results/vcf_crosscheck.json) against ClinVar's Variant Call Format (VCF) data, all 3,925 retained records from that file matched the summary on position, reference, alternate, type, classification and review. The summary had 17 additional records. The files use [different inclusion rules](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/).
- The original column headings appear in the dashboard's Records tab with a guide to their meanings. The four notebooks cover [data exploration](notebooks/01_data_exploration.ipynb), [cleaning](notebooks/02_data_cleaning.ipynb), [variant analysis](notebooks/03_variant_analysis.ipynb) and [visualization](notebooks/04_visualization.ipynb).

</details>

<details>
<summary>Refresh the public data or analyze another ClinVar file</summary>

A refresh downloads the [ClinVar summary](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz), verifies its checksum, fetches the reference sequence and requests predictions in batches of 25. Use a new output folder and allow at least one gigabyte of free space. A new database release can change the results.

~~~bash
python -m scripts.pipeline --refresh --out runs/new --vep-count 250
streamlit run dashboard.py -- --run-dir runs/new
python -m scripts.pipeline --snapshot runs/new/data/snapshot --out runs/replayed
~~~

For local public data, provide a plain or compressed ClinVar summary or [Variant Call Format (VCF) file for build 38](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/). The VCF reader requires a reference build, numeric ClinVar identifiers and the gene information field. The local mode uses the saved reference sequence and makes no prediction requests by default.

~~~bash
python -m scripts.pipeline --input data/raw/variant_summary.txt.gz --out runs/local
python -m scripts.pipeline --input data/raw/clinvar.vcf.gz --out runs/vcf
python -m scripts.compare . runs/vcf runs/comparison.json
~~~

The option `--vep-count 0` disables online predictions during a refresh. A positive count sends chromosome, position and sequence changes to Ensembl. Use only public variant data.

</details>
