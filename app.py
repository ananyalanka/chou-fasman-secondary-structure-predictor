"""Interactive Streamlit interface for the educational Chou–Fasman predictor."""

import streamlit as st

from chou_fasman import predict_structure

st.set_page_config(page_title="Chou–Fasman Predictor", page_icon="🧬", layout="centered")
st.title("🧬 Protein Secondary Structure Predictor")
st.caption("A simplified Chou–Fasman propensity method for learning and exploration.")
st.info(
    "This educational heuristic is not a validated structure-prediction service. "
    "It uses simplified nucleation and extension rules and should not be used for clinical or research decisions."
)

st.markdown("Enter a protein sequence using the 20 standard one-letter amino-acid codes. You can paste a FASTA record too.")
sequence_input = st.text_area(
    "Protein sequence",
    value="",
    height=150,
    placeholder=">example\nMKWVTFISLLFLFSSAYS",
    help="Whitespace and FASTA header lines are ignored.",
)


def clean_sequence(raw: str) -> str:
    """Remove FASTA headers and whitespace from the user-entered sequence."""
    return "".join(
        "".join(line.split())
        for line in raw.splitlines()
        if line.strip() and not line.strip().startswith(">")
    ).upper()


if st.button("Predict structure", type="primary"):
    sequence = clean_sequence(sequence_input)
    if not sequence:
        st.error("Enter a protein sequence first.")
    else:
        try:
            prediction = predict_structure(sequence)
        except ValueError as exc:
            st.error(str(exc))
        else:
            counts = {"Alpha helix (H)": prediction.count("H"), "Beta sheet (E)": prediction.count("E"), "Coil (C)": prediction.count("C")}
            st.subheader("Prediction")
            st.code(prediction, language=None)
            st.caption(f"{len(sequence)} residues • one output label per residue")

            col1, col2, col3 = st.columns(3)
            for column, (label, count) in zip((col1, col2, col3), counts.items()):
                column.metric(label, f"{count} ({count / len(sequence) * 100:.1f}%)")

            st.subheader("Residue counts")
            chart_data = {"Structure": list(counts), "Residues": list(counts.values())}
            st.bar_chart(chart_data, x="Structure", y="Residues", x_label="Predicted structure", y_label="Residue count")

            result_text = f">protein_sequence\n{sequence}\n>predicted_structure (H=helix, E=sheet, C=coil)\n{prediction}\n"
            st.download_button(
                "Download sequence and prediction",
                data=result_text,
                file_name="chou_fasman_prediction.fasta",
                mime="text/plain",
            )

with st.expander("About this method"):
    st.write(
        "The implementation scans six-residue windows for helix nucleation and five-residue "
        "windows for sheet nucleation, extends candidate regions using four-residue mean "
        "propensities, then resolves overlaps by comparing per-residue helix and sheet propensity. "
        "Thresholds and rules are simplified for clarity and may differ from published implementations."
    )
