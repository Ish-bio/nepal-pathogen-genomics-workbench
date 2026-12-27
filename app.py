	import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils import gc_fraction, MeltingTemp as mt

st.set_page_config(page_title="Universal Disease DNA Explorer", page_icon="🧬")
st.title("🧬 Universal Disease & Pathogen DNA Explorer")
st.caption("Live NCBI GenBank lookup, protein translation & PCR primer designer for students worldwide")

Entrez.email = "student.bio.explorer@gmail.com"

mode = st.radio("Choose Mode:", ["🌍 Live Global Disease / Gene Search (All Diseases)", "🇳🇵 Quick Nepal Rural Health Panel"])

if mode == "🌍 Live Global Disease / Gene Search (All Diseases)":
    col_a, col_b = st.columns(2)
    organism = col_a.text_input("Pathogen / Organism Name:", "Plasmodium falciparum")
    gene = col_b.text_input("Gene or Protein Name (optional):", "kelch13")
    st.caption("Examples: Mycobacterium tuberculosis + rpoB | Dengue virus + envelope | Homo sapiens + TP53 | Vibrio cholerae + ctxA")

    if st.button("Search Global NCBI Database"):
        with st.spinner(f"Searching global NCBI GenBank for {organism} {gene}..."):
            try:
                query = f"{organism}[Organism] AND {gene}[Gene]" if gene.strip() else f"{organism}[Organism] AND complete genome[Title]"
                search = Entrez.esearch(db="nucleotide", term=query, retmax=1)
                ids = Entrez.read(search)["IdList"]

                if not ids and gene.strip():
                    search = Entrez.esearch(db="nucleotide", term=f"{organism} {gene}", retmax=1)
                    ids = Entrez.read(search)["IdList"]

                if ids:
                    fetch = Entrez.efetch(db="nucleotide", id=ids[0], rettype="fasta", retmode="text")
                    record = SeqIO.read(fetch, "fasta")
                    dna = record.seq[:3000]

                    st.success(f"✅ Found: {record.description}")
                    c1, c2, c3 = st.columns(3)
                    c1.metric("Fetched Length", f"{len(dna)} bp")
                    c2.metric("GC Content", f"{gc_fraction(dna)*100:.1f}%")

                    if len(dna) >= 250:
                        fwd = dna[40:60]
                        rev = dna[220:240].reverse_complement()
                        c3.metric("Forward Tm", f"{mt.Tm_NN(fwd):.1f} °C")
                        st.code(f"Forward Primer (5'->3'): {fwd} | GC: {gc_fraction(fwd)*100:.1f}% | Tm: {mt.Tm_NN(fwd):.1f}°C")
                        st.code(f"Reverse Primer (5'->3'): {rev} | GC: {gc_fraction(rev)*100:.1f}% | Tm: {mt.Tm_NN(rev):.1f}°C")

                    st.text_area("Live DNA Sequence (5' -> 3'):", str(dna), height=110)
                    protein = dna[:(len(dna)//3)*3].translate(to_stop=True)
                    st.text_area("Translated Amino Acid (Protein) Sequence:", str(protein), height=80)
                else:
                    st.warning("No exact sequence found. Try 'Mycobacterium tuberculosis' + 'rpoB' or leave Gene blank.")
            except Exception as e:
                st.error(f"NCBI connection busy—try again in 3 seconds. ({e})")

else:
    quick_db = {
        "Cholera (Vibrio cholerae - ctxA)": "Spreads via contaminated water; ctxA encodes cholera toxin causing acute watery diarrhea.",
        "Typhoid (Salmonella Typhi - invA)": "Endemic enteric fever; invA enables bacterial invasion of human intestinal epithelial cells.",
        "Tuberculosis (Mycobacterium tuberculosis - rpoB)": "Airborne bacterial infection; mutations in rpoB cause rifampicin drug resistance.",
        "Malaria (Plasmodium falciparum - kelch13)": "Mosquito-borne parasite; kelch13 mutations serve as key markers for artemisinin resistance.",
        "Dengue (DENV-2 - Envelope E)": "Aedes mosquito-borne virus; Envelope protein mediates host cell binding and entry.",
        "Kala-azar / Visceral Leishmaniasis (Leishmania donovani)": "NC_018228.1",
        "Chikungunya (CHIKV)": "NC_004162.2",
"Rabies (Lyssavirus rabies)": "NC_001542.1",
"Leptospirosis (Leptospira interrogans)": "NC_005823.1",
"Hepatitis A (HAV)": "AB279735.1",
"Hepatitis B (HBV)": "NC_003977.2",
"Rotavirus Diarrhea (Rotavirus A)": "NC_011502.2",
"Falciparum Malaria (Plasmodium falciparum)": "NC_036769.1",
"Dengue Fever Type 1 (DENV-1)": "NC_001477.1",
"Dengue Fever Type 3 (DENV-3)": "NC_001475.2","Dengue Fever Type 4 (DENV-4)": "NC_002640.1",
"Influenza A / Seasonal Flu (H1N1)": "NC_026433.1",
"COVID-19 (SARS-CoV-2)": "NC_045512.2",
"Hepatitis C (HCV)": "NC_004102.1",
"Measles (Measles morbillivirus)": "NC_001498.1",
"Mumps (Mumps orthorubulavirus)": "NC_002200.1",
"Rubella / German Measles (Rubella virus)": "NC_001545.2",
"Enterovirus / Hand, Foot, and Mouth Disease (EV-A71)": "NC_001765.1",
"Shigellosis / Bacillary Dysentery (Shigella flexneri)": "NC_004337.2",
"Melioidosis (Burkholderia pseudomallei)": "NC_006350.1","Ascariasis / Roundworm (Ascaris lumbricoides)": "NC_016198.1",
"Hookworm Infection (Ancylostoma duodenale)": "NC_003415.1",
"Lymphatic Filariasis / Elephantiasis (Wuchereria bancrofti)": "NC_016186.1",
"Giardiasis / Waterborne Diarrhea (Giardia lamblia)": "NC_001622.1",
"Amoebic Dysentery (Entamoeba histolytica)": "NC_001427.1",
"Neurocysticercosis / Pork Tapeworm (Taenia solium)": "NC_004022.1",
"Scabies / Skin Mite (Sarcoptes scabiei)": "NC_031334.1",
"Leprosy / Hansen's Disease (Mycobacterium leprae)": "NC_002677.1",
"Pneumonia / Respiratory Infection (Streptococcus pneumoniae)": "NC_003028.3",
"Whooping Cough / Pertussis (Bordetella pertussis)": "NC_002929.2",
 }
    pick = st.selectbox("Select Rural Health Priority Pathogen:", list(quick_db.keys()))
    st.info(quick_db[pick])
    st.write("Switch to **Live Global Disease / Gene Search** above and type the organism and gene name shown in parentheses to pull its live DNA!")
