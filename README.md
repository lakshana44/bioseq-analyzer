# BioSeq Analyzer

**Live Application:** [Launch BioSeq Analyzer](https://bioseq-analyzer-ljv.streamlit.app/)

An interactive bioinformatics web application for analyzing DNA, RNA and protein sequences. Built with Python, Streamlit and Biopython, it combines sequence processing, public database retrieval and interactive visualization in a single interface.

## Features

| Module | Capabilities |
| --- | --- |
| Sequence input | Manual entry, multi-record FASTA upload, automatic type detection, manual override and validation |
| DNA and RNA | Nucleotide composition, GC and AT/AU content, reverse complement, DNA transcription and translation |
| Coding regions | Six-frame translation and complete start-to-stop ORF detection on both strands |
| Motif analysis | Exact nucleotide motif search, including overlapping matches |
| Protein analysis | Amino acid composition, molecular weight, isoelectric point, GRAVY, instability index and aromaticity |
| Visualization | Interactive composition charts, sliding-window GC plots, ORF maps and sequence comparisons |
| Database integration | Accession-based FASTA retrieval from NCBI and UniProt |
| Export | CSV results, FASTA sequences and PNG charts through the Plotly toolbar |

## Technology stack

Python · Streamlit · Biopython · Pandas · Plotly · Requests

## Workflow

```mermaid
flowchart TD
    A[Manual input / FASTA / public database] --> B[Parse and validate sequences]
    B --> C[Identify sequence type]
    C --> D[DNA and RNA analysis]
    C --> E[Protein analysis]
    D --> F[Interactive charts and results]
    E --> F
    F --> G[CSV / FASTA / PNG export]
```

## Project structure

```text
bioseq-analyzer/
├── app.py
├── requirements.txt
├── README.md
├── .gitignore
├── modules/
│   ├── __init__.py
│   ├── sequence_utils.py
│   ├── dna_rna_analysis.py
│   ├── protein_analysis.py
│   ├── database_api.py
│   └── visualization.py
├── data/
│   └── sample.fasta
└── tests/
    └── test_analysis.py
```

## Run locally

From the project directory, with Python installed:

```bash
python -m venv .venv
```

Activate the environment on Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

On macOS or Linux, use `source .venv/bin/activate` instead.

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open the local URL displayed in the terminal (normally http://localhost:8501).

## Example usage

1. Choose manual input, FASTA upload or public database retrieval.
2. Enter `ATGGCTGCTTAA`, upload `data/sample.fasta`, or try UniProt accession `P69905` with an internet connection.
3. Select a valid sequence and explore the available analysis panels.
4. Export results using the download controls or chart toolbar.

## Testing

Run the included regression tests from the project root:

```bash
python -m unittest discover -s tests -v
```

The sample FASTA contains synthetic sequences for demonstration and testing. Live database requests require internet access.

## Limitations

- Automatic sequence-type detection is heuristic; ambiguous inputs may require manual selection.
- Protein physicochemical calculations require the 20 standard amino acids.
- ORF detection uses the standard genetic code and identifies complete start-to-stop regions, not experimentally verified genes.
- Secondary structure fractions are composition-based estimates, not structural predictions.
- Interactive input is limited to 100 records and 500,000 total residues; ORF analysis is limited to 50,000 residues per selected sequence.
- Public database availability depends on external services.

For educational and research use, not clinical diagnosis.

## Author

Lakshana J V — B.Tech Bioinformatics
