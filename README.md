# EXCEED-Style Genomic Epidemiology Dashboard

Interactive Streamlit dashboard simulating a University of Leicester-style EXCEED cohort genetic epidemiology analysis platform for respiratory disease research.

## Features
- Synthetic cohort of 500 participants with GWAS-style association testing
- Manhattan plot visualisation of genetic associations
- Drug repurposing candidate analysis
- Linked health records simulation

## Tech Stack
Python | Streamlit | Pandas | NumPy | Plotly | SciPy | pytest

## Run
```bash
pip install -r requirements.txt
streamlit run app.py
```

## Tests
```bash
pytest tests/
```
