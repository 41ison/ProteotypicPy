# ProteotypicPy ☕

ProteotypicPy is a Streamlit application that performs *in silico* tryptic digestion of proteins from a given FASTA file. It identifies peptides, calculates various properties, and determines whether they are proteotypic (unique to a single protein) or shared among multiple proteins.
Disclaim: This repo was created using Antigravity IDE by Google.

## Features

- **Tryptic Digestion**: Performs *in silico* tryptic digestion of protein sequences from an uploaded FASTA file (`.fasta`, `.fa`, or `.txt`).
- **Missed Cleavages**: Allows users to configure the maximum number of missed cleavage sites (0, 1, or 2).
- **Peptide Properties Calculation**: Calculates peptide length, monoisotopic mass, and counts missed cleavages.
- **Proteotypicity Determination**: Classifies resulting peptides as either "Proteotypic" (unique to one protein) or "Shared" (found in multiple proteins).
- **Data Export**: Displays results in an interactive table and allows downloading the processed data as a Parquet file.

## Requirements

The required Python packages are listed in `requirements.txt`:
- `streamlit`
- `pandas`
- `pyarrow`  (Required for Parquet export functionality)

## Installation & Usage

1. Clone this repository.
2. Install the necessary dependencies:
   ```bash
   pip install -r requirements.txt
   ```
3. Run the Streamlit application:
   ```bash
   streamlit run app.py
   ```
4. Open your browser at `http://localhost:8501`.
5. Upload a FASTA file using the sidebar menu and adjust the maximum missed cleavages.
6. Click "Run Digestion" to process.
