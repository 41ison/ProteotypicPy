import streamlit as st
import pandas as pd
import io
import utils

st.set_page_config(page_title="ProteotypicPy", page_icon="☕", layout="wide")

st.markdown("""
<style>
    .stApp {
        background: linear_gradient(to bottom right, #001a0d, #00331a);
        color: #e6ffe6;
    }
    div[data-testid="stMetricValue"] {
        color: #00FF7F;
    }
    .stButton>button {
        background-color: #00FF7F;
        color: #001a0d;
        border: none;
    }
    .stButton>button:hover {
        background-color: #00cc66;
        color: #001a0d;
    }
</style>
""", unsafe_allow_html=True)

st.title("☕ ProteotypicPy")
st.markdown("""
This app performs *in silico* tryptic digestion of proteins from a FASTA file.
It identifies peptides, calculates their properties, and determines if they are proteotypic (unique to one protein) or shared.
""")

st.sidebar.header("Settings")
missed_cleavages = st.sidebar.slider(
    "Max Missed Cleavages",
    min_value=0,
    max_value=2,
    value=0,
    help="Allow 0, 1, or 2 missed cleavage sites."
)

uploaded_file = st.file_uploader("Upload FASTA file", type=["fasta", "fa", "txt"])

if uploaded_file is not None:

    content = uploaded_file.getvalue().decode("utf-8")
    
    st.info(f"Loaded file: {uploaded_file.name}")
    
    if st.button("Run Digestion"):
        with st.spinner("Digesting and processing..."):
            try:
                df = utils.processing_pipeline(content, missed_cleavages)
                
                st.success("Processing complete!")
                
                col1, col2, col3 = st.columns(3)
                col1.metric("Total Peptides", len(df))
                col2.metric("Proteotypic Peptides", len(df[df['proteotypicity'] == 'Proteotypic']))
                col3.metric("Shared Peptides", len(df[df['proteotypicity'] == 'Shared']))
                
                st.subheader("Peptide Table")
                st.dataframe(df)
                
                buffer = io.BytesIO()
                df.to_parquet(buffer, index=False)
                buffer.seek(0)
                
                st.download_button(
                    label="Download Results (Parquet)",
                    data=buffer,
                    file_name="proteotypic_peptides.parquet",
                    mime="application/octet-stream"
                )
                
            except Exception as e:
                st.error(f"An error occurred: {e}")
                st.exception(e)

else:
    st.info("Please upload a FASTA file to begin.")
