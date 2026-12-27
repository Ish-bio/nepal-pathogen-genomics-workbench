import streamlit as st
from Bio import Entrez, SeqIO
from io import StringIO
import pandas as pd

# --- 1. PAGE SETUP ---
st.set_page_config(page_title="Nepal Disease DNA Explorer", page_icon="🧬", layout="wide")
st.title("🧬 Nepal Disease DNA Explorer")
st.markdown("Fetch, inspect, and analyze real genomic sequences from **NCBI GenBank** for prevalent diseases in Nepal.")

# --- 2. SIDEBAR: NCBI CREDENTIALS & DISEASE SELECTION ---
st.sidebar.header("1. NCBI Configuration")
user_email = st.sidebar.text_input("Your Email (Required by NCBI)", value="researcher@example.com")
Entrez.email = user_email

NEPAL_DISEASES = {
    "Dengue Fever (DENV-1/2/3/4)": '"Dengue virus"[Organism] AND (polyprotein[Title] OR envelope[Title]) AND 1000:12000[SLEN]',
    "Tuberculosis (Mycobacterium tuberculosis)": '"Mycobacterium tuberculosis"[Organism] AND (rpoB[Gene] OR katG[Gene] OR inhA[Gene]) AND 500:5000[SLEN]',
    "Typhoid / Enteric Fever (Salmonella Typhi)": '"Salmonella enterica subsp. enterica serovar Typhi"[Organism] AND (fliC[Gene] OR viaB[Gene]) AND 500:5000[SLEN]',
    "Cholera (Vibrio cholerae O1/O139)": '"Vibrio cholerae"[Organism] AND (ctxA[Gene] OR ctxB[Gene] OR tcpA[Gene]) AND 300:3000[SLEN]',
    "Malaria (Plasmodium vivax & falciparum)": '("Plasmodium vivax"[Organism] OR "Plasmodium falciparum"[Organism]) AND (msp1[Gene] OR circumsporozoite[Title]) AND 500:5000[SLEN]',
    "Kala-azar / Visceral Leishmaniasis (Leishmania donovani)": '"Leishmania donovani"[Organism] AND (kDNA[Title] OR gp63[Gene] OR rK39[Title]) AND 300:4000[SLEN]',
    "Japanese Encephalitis (JEV)": '"Japanese encephalitis virus"[Organism] AND (polyprotein[Title] OR envelope[Title]) AND 1000:12000[SLEN]',
    "Scrub Typhus (Orientia tsutsugamushi)": '"Orientia tsutsugamushi"[Organism] AND (56-kDa[Title] OR groEL[Gene]) AND 300:3000[SLEN]',
    "Leptospirosis (Leptospira interrogans)": '"Leptospira interrogans"[Organism] AND (lipL32[Gene] OR secY[Gene]) AND 300:3000[SLEN]',
    "Hepatitis E (HEV)": '"Hepatitis E virus"[Organism] AND (ORF1[Gene] OR ORF2[Gene]) AND 1000:8000[SLEN]',
    "Hepatitis B (HBV)": '"Hepatitis B virus"[Organism] AND (S[Gene] OR surface antigen[Title]) AND 500:4000[SLEN]',
    "Rabies (Rabies lyssavirus)": '"Rabies lyssavirus"[Organism] AND (nucleoprotein[Title] OR glycoprotein[Title]) AND 500:5000[SLEN]',
    "COVID-19 (SARS-CoV-2)": '"Severe acute respiratory syndrome coronavirus 2"[Organism] AND (spike[Title] OR S[Gene]) AND 3000:4500[SLEN]',
    "Sickle Cell Disease / Beta-Thalassemia (HBB)": '"Homo sapiens"[Organism] AND HBB[Gene] AND (hemoglobin[Title] OR beta-globin[Title]) AND 500:3000[SLEN]',
    "G6PD Deficiency (G6PD)": '"Homo sapiens"[Organism] AND G6PD[Gene] AND "complete cds"[Title] AND 1000:6000[SLEN]',
    "Custom NCBI Search Query": ""
}

st.sidebar.header("2. Select Disease")
selected_disease = st.sidebar.selectbox("Prevalent Diseases in Nepal", list(NEPAL_DISEASES.keys()))

if selected_disease == "Custom NCBI Search Query":
    search_query = st.sidebar.text_input("Enter Custom NCBI Query", value='"Dengue virus"[Organism] AND 1000:5000[SLEN]')
else:
    search_query = NEPAL_DISEASES[selected_disease]
    st.sidebar.caption(f"**Active Query:** `{search_query}`")

max_results = st.sidebar.slider("Max Sequences to Fetch", min_value=1, max_value=15, value=5)

# --- 3. CACHED NCBI FETCH FUNCTIONS ---
@st.cache_data(show_spinner=False)
def search_ncbi(query, retmax):
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=retmax, sort="relevance")
    record = Entrez.read(handle)
    handle.close()
    return record["IdList"]

@st.cache_data(show_spinner=False)
def fetch_fasta(id_list):
    ids = ",".join(id_list)
    handle = Entrez.efetch(db="nucleotide", id=ids, rettype="fasta", retmode="text")
    fasta_data = handle.read()
    handle.close()
    return fasta_data

# --- 4. MAIN EXECUTION & DISPLAY ---
if st.sidebar.button("🔍 Fetch DNA Sequences", type="primary"):
    if not user_email or "@" not in user_email:
        st.error("Please enter a valid email address in the sidebar for NCBI API access.")
    elif not search_query.strip():
        st.warning("Please enter a valid NCBI search query.")
    else:
        with st.spinner(f"Searching NCBI GenBank for {selected_disease}..."):
            try:
                id_list = search_ncbi(search_query, max_results)
                if not id_list:
                    st.warning("No sequences found. Try broadening your query or increasing sequence length limits.")
                else:
                    raw_fasta = fetch_fasta(id_list)
                    records = list(SeqIO.parse(StringIO(raw_fasta), "fasta"))
                    st.session_state["records"] = records
                    st.session_state["raw_fasta"] = raw_fasta
                    st.session_state["disease_name"] = selected_disease
            except Exception as e:
                st.error(f"NCBI API Error: {e}")

# --- 5. SEQUENCE ANALYSIS DASHBOARD ---
if "records" in st.session_state and st.session_state["records"]:
    records = st.session_state["records"]
    st.success(f"Loaded **{len(records)}** sequences for **{st.session_state['disease_name']}**")

    # Download all button
    st.download_button(
        label="⬇️ Download All Sequences (.FASTA)",
        data=st.session_state["raw_fasta"],
        file_name="nepal_disease_sequences.fasta",
        mime="text/plain"
    )

    # Dropdown to inspect a specific isolate/record
    record_labels = [f"{r.id} | {r.description[:80]}..." for r in records]
    chosen_idx = st.selectbox("Select a Sequence Record to Analyze", range(len(records)), format_func=lambda i: record_labels[i])
    seq_record = records[chosen_idx]
    dna_seq = seq_record.seq.upper()
    seq_len = len(dna_seq)

    # Nucleotide counts & GC%
    count_a = dna_seq.count("A")
    count_t = dna_seq.count("T")
    count_g = dna_seq.count("G")
    count_c = dna_seq.count("C")
    gc_content = ((count_g + count_c) / seq_len * 100) if seq_len > 0 else 0

    col1, col2, col3, col4 = st.columns(4)
    col1.metric("Accession ID", seq_record.id)
    col2.metric("Sequence Length", f"{seq_len:,} bp")
    col3.metric("GC Content", f"{gc_content:.2f}%")
    col4.metric("AT / GC Ratio", f"{(count_a + count_t)/(count_g + count_c):.2f}" if (count_g + count_c) > 0 else "N/A")

    st.subheader("Base Composition")
    base_df = pd.DataFrame({
        "Nucleotide": ["Adenine (A)", "Thymine (T)", "Guanine (G)", "Cytosine (C)"],
        "Count": [count_a, count_t, count_g, count_c]
    }).set_index("Nucleotide")
    st.bar_chart(base_df)

    st.subheader("Raw Nucleotide Sequence (First 1,500 bp)")
    st.code(str(dna_seq[:1500]) + ("..." if seq_len > 1500 else ""), language="text")

    with st.expander("🧬 View Translated Amino Acid Sequence (Frame 1)"):
        trimmed_len = seq_len - (seq_len % 3)
        protein_seq = dna_seq[:trimmed_len].translate(to_stop=False)
        st.code(str(protein_seq[:1000]) + ("..." if len(protein_seq) > 1000 else ""), language="text")
else:
    st.info("👈 Choose a prevalent disease in Nepal from the sidebar and click **Fetch DNA Sequences** to begin.")
