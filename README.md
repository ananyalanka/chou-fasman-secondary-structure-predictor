# Chou–Fasman Secondary Structure Predictor

A small Python command-line implementation of a simplified Chou–Fasman propensity method. It labels each residue as alpha helix (`H`), beta sheet (`E`), or coil (`C`), prints a count and percentage summary, and displays a chart.

This is an educational heuristic, not a validated structure-prediction service. It uses fixed propensity values and simplified nucleation and extension rules; predictions should not be treated as experimental structures or as a substitute for modern prediction methods. Despite the original uploaded filename, this program does not use the Biopython package.

## Requirements

- Python 3.9 or newer
- Matplotlib for the chart

Install the dependency:

```bash
python -m pip install -r requirements.txt
```

## Usage

Interactive sequence entry:

```bash
python chou_fasman.py
```

Pass a sequence directly:

```bash
python chou_fasman.py MKWVTFISLL --no-plot
```

The program accepts the 20 standard one-letter amino-acid codes. Whitespace around the sequence is removed and lowercase letters are accepted. Use `--no-plot` to skip chart display.

## Output labels

- `H`: alpha helix
- `E`: beta sheet
- `C`: coil / not assigned to helix or sheet by this heuristic

## Method

The implementation scans six-residue windows for helix nucleation and five-residue windows for sheet nucleation, extends candidate regions using four-residue mean propensities, then resolves overlaps by comparing per-residue helix and sheet propensity. The thresholds and rules are simplified for clarity and may differ from particular published implementations.
