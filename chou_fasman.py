#!/usr/bin/env python3
"""Educational Chou–Fasman protein secondary-structure predictor."""

import argparse
from collections import Counter

try:
    import matplotlib.pyplot as plt
except ImportError:  # Plotting is optional when --no-plot is used.
    plt = None

PROPENSITY = {
    "A": (1.42, 0.83), "R": (0.98, 0.93), "N": (0.67, 0.89),
    "D": (1.01, 0.54), "C": (0.70, 1.19), "Q": (1.11, 1.10),
    "E": (1.51, 0.37), "G": (0.57, 0.75), "H": (1.00, 0.87),
    "I": (1.08, 1.60), "L": (1.21, 1.30), "K": (1.14, 0.74),
    "M": (1.45, 1.05), "F": (1.13, 1.38), "P": (0.57, 0.55),
    "S": (0.77, 0.75), "T": (0.83, 1.19), "W": (1.08, 1.37),
    "Y": (0.69, 1.47), "V": (1.06, 1.70),
}


def validate_sequence(sequence: str) -> bool:
    """Return whether sequence is a nonempty sequence of the 20 standard residues."""
    return bool(sequence) and all(residue in PROPENSITY for residue in sequence)


def _extend_region(sequence: str, start: int, end: int, index: int) -> tuple[int, int]:
    """Extend a nucleation region while four-residue mean propensity is >= 1."""
    n = len(sequence)
    while start > 0 and sum(PROPENSITY[a][index] for a in sequence[start - 1:start + 3]) / 4 >= 1.0:
        start -= 1
    while end < n and sum(PROPENSITY[a][index] for a in sequence[end - 3:end + 1]) / 4 >= 1.0:
        end += 1
    return start, end


def predict_structure(sequence: str) -> str:
    """Predict H (helix), E (sheet), and C (coil) labels for each residue."""
    sequence = sequence.upper()
    if not validate_sequence(sequence):
        raise ValueError("Sequence must contain only the 20 standard amino-acid letters.")

    n = len(sequence)
    helix = [False] * n
    sheet = [False] * n

    for i in range(max(0, n - 5)):
        window = sequence[i:i + 6]
        if sum(PROPENSITY[a][0] > 1.0 for a in window) >= 4:
            start, end = _extend_region(sequence, i, i + 6, 0)
            region = sequence[start:end]
            alpha = sum(PROPENSITY[a][0] for a in region) / len(region)
            beta = sum(PROPENSITY[a][1] for a in region) / len(region)
            if len(region) >= 6 and alpha > 1.03 and alpha > beta:
                helix[start:end] = [True] * (end - start)

    for i in range(max(0, n - 4)):
        window = sequence[i:i + 5]
        if sum(PROPENSITY[a][1] > 1.0 for a in window) >= 3:
            start, end = _extend_region(sequence, i, i + 5, 1)
            region = sequence[start:end]
            alpha = sum(PROPENSITY[a][0] for a in region) / len(region)
            beta = sum(PROPENSITY[a][1] for a in region) / len(region)
            if len(region) >= 5 and beta > 1.05 and beta > alpha:
                sheet[start:end] = [True] * (end - start)

    labels = []
    for i, residue in enumerate(sequence):
        if helix[i] and sheet[i]:
            labels.append("H" if PROPENSITY[residue][0] > PROPENSITY[residue][1] else "E")
        elif helix[i]:
            labels.append("H")
        elif sheet[i]:
            labels.append("E")
        else:
            labels.append("C")
    return "".join(labels)


def show_summary(result: str) -> None:
    counts = Counter(result)
    total = len(result)
    print("\nPrediction summary")
    for code, label in (("H", "Alpha helix"), ("E", "Beta sheet"), ("C", "Coil")):
        count = counts[code]
        print(f"{label}: {count} ({count / total * 100:.2f}%)")


def show_graph(result: str) -> None:
    if plt is None:
        raise RuntimeError("Matplotlib is required for plotting. Install requirements.txt or use --no-plot.")
    counts = Counter(result)
    labels = ["Alpha helix", "Beta sheet", "Coil"]
    values = [counts["H"], counts["E"], counts["C"]]
    plt.bar(labels, values, color=["#3977b8", "#e39b39", "#8a9b68"])
    plt.title("Chou–Fasman secondary-structure prediction")
    plt.xlabel("Predicted structure")
    plt.ylabel("Residue count")
    plt.tight_layout()
    plt.show()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sequence", nargs="?", help="protein sequence (20 standard amino acids)")
    parser.add_argument("--no-plot", action="store_true", help="skip the Matplotlib chart")
    args = parser.parse_args()

    sequence = (args.sequence if args.sequence is not None else input("Enter protein sequence: ")).strip().upper()
    try:
        result = predict_structure(sequence)
    except ValueError as exc:
        parser.error(str(exc))

    print("Protein sequence:   ", sequence)
    print("Predicted structure:", result)
    show_summary(result)
    if not args.no_plot:
        try:
            show_graph(result)
        except RuntimeError as exc:
            parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
