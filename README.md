# fasta-toolkit — length, GC and ORF stats for BRCA1, TP53 and KRAS mRNAs

A small, tested Python toolkit (based on basic Python syntax) that downloads three human RefSeq mRNAs from NCBI,
validates them and reports sequence statistics and the translated ORF.

## Overview

Question: how do GC content and coding-region length differ between three
well-known cancer genes? Built at the end of Phase 1 of my Python-for-bioinformatics
training, using only the Python standard library.

## Data

|Gene|Accession|Source|
|-|-|-|
|BRCA1|NM_007294.4|[NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/NM_007294.4)|
|TP53|NM_000546.6|[NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/NM_000546.6)|
|KRAS|NM_004985.5|[NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/NM_004985.5)|

The sequences are not stored in this repo. Download them with NCBI E-utilities:

```bash
mkdir -p data
wget -O data/genes.fasta "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_007294.4,NM_000546.6,NM_004985.5&rettype=fasta&retmode=text"
```

The notebook does this step for you. NCBI terms of use: https://www.ncbi.nlm.nih.gov/home/about/policies/

## Methods

1. Download the FASTA file with NCBI E-utilities (efetch).
2. Parse multi-line FASTA with `parse_fasta()` and `load_records()` (`FastaRecord` objects).
3. Sanity checks: header count = record count (`count_headers()`); valid DNA / N count (`check_records()`).
4. Stats per record: length and GC % (`FastaRecord.length()`, `FastaRecord.gc()`).
5. ORF: `first_orf(seq, CODON_TABLE)` finds the first ATG and translates to the first stop codon
with the full 64-codon table; protein lengths compared with the RefSeq proteins.
6. `write_results()` writes one row per record to `results/results.tsv`.

## Results

|Gene|mRNA (bp)|GC %|First ATG|Protein (aa)|
|-|-|-|-|-|
|BRCA1|7088|41.8|113|1863|
|TP53|2512|53.4|142|393|
|KRAS (4B)|5306|36.3|190|188|

* **Finding 1:** KRAS has the lowest GC (36.3 %) vs TP53 (53.4 %). At first it looked like a bug,
but it is biology (long AT-rich 3′ UTR).
* **Finding 2:** my ORF finder gives KRAS = 188 aa. My reference value said 189 aa, but that was the
other isoform: NM_004985 encodes KRAS4B (188 aa). Trust but verify.
* **Finding 3:** all three ORFs match the RefSeq protein lengths, so the first-ATG rule was enough for
these mRNAs (the first ATG is the annotated CDS start in each case).

## Repository structure

```
fasta-toolkit/
├── README.md
├── LICENSE
├── .gitignore
├── fasta_tools.py           # the toolkit: functions, FastaRecord / DnaRecord classes, self-tests
├── notebooks/project.ipynb  # step-by-step analysis on the real data
├── tests/
│   ├── test.fasta           # tiny multi-line test file (3 records)
│   └── bad.fasta            # test file with an invalid record (N bases)
└── results/results.tsv      # output table (tab-separated)
```

## How to run

Requires Python 3.8+ and no extra packages.

```bash
git clone https://github.com/Biosteve/fasta-toolkit.git
cd fasta-toolkit
python fasta_tools.py        # prints: fasta_tools self-test passed
```

Or open `notebooks/project.ipynb` in Google Colab and choose **Runtime → Run all**.

## Tests

* `python fasta_tools.py` runs the assert-based self-tests in the `if __name__ == "__main__":` block
(codon table size, `FastaRecord` length/GC/text, reverse complement, `first_orf` with and without ATG).
`import fasta_tools` runs nothing.
* The notebook adds test tables on `tests/test.fasta` and `tests/bad.fasta`, plus the real-data sanity checks.

## Skills demonstrated

* Python: functions, dicts, comprehensions, file I/O, error handling (`try`/`except`, `raise`), OOP (classes, inheritance)
* Parsing real biological data (multi-line FASTA from NCBI) with sanity checks
* Testing with `assert` and test tables; a reusable module with a `__main__` self-test
* Checking results against published references

## Author

Stefanos N. Fragkoulis · [LinkedIn](https://www.linkedin.com/in/stefanos-fragkoulis-333341205) · GitHub [@Biosteve](https://github.com/Biosteve)

## Licence

Code: MIT (see `LICENSE`). Sequence data: NCBI terms (see Data).

## Acknowledgements

Learning resources: *Think Python* (Downey), *Effective Python* (Slatkin),
*Python for Biologists* (Jones), Tommy Tang's bioinformatics tips.
I learned Python with an AI tutor (Claude): it set lessons and quizzes and reviewed my code.
The code, decisions and analysis in this repo are mine.

