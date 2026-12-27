# Chou–Fasman Secondary Structure Predictor

A small Python implementation of a simplified Chou–Fasman propensity method. It labels each residue as alpha helix (`H`), beta sheet (`E`), or coil (`C`). The project includes both a command-line version and an interactive Streamlit web app.

**Live app:** https://chou-fasman-secondary-structure-predictor-j5zt4siurp5zsusswpcx.streamlit.app/

This is an educational heuristic, not a validated structure-prediction service. It uses fixed propensity values and simplified nucleation and extension rules; predictions should not be treated as experimental structures or as a substitute for modern prediction methods. Despite the original uploaded filename, this program does not use the Biopython package.

## Run the web app

```bash
python -m pip install -r requirements.txt
streamlit run app.py
```

The app accepts the 20 standard one-letter amino-acid codes, ignores whitespace and FASTA headers, displays a prediction and summary chart, and lets you download the result.

## Run the command-line version

Interactive sequence entry:

```bash
python chou_fasman.py
```

Pass a sequence directly:

```bash
python chou_fasman.py MKWVTFISLL --no-plot
```

Use `--no-plot` to skip chart display.

## Output labels

- `H`: alpha helix
- `E`: beta sheet
- `C`: coil / not assigned to helix or sheet by this heuristic

## Method

The implementation scans six-residue windows for helix nucleation and five-residue windows for sheet nucleation, extends candidate regions using four-residue mean propensities, then resolves overlaps by comparing per-residue helix and sheet propensity. The thresholds and rules are simplified for clarity and may differ from particular published implementations.
