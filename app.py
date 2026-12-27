import streamlit as st
from Bio import Entrez, SeqIO
from Bio.SeqUtils import gc_fraction, MeltingTemp as mt

st.set_page_config(page_title="Universal Disease DNA Explorer", page_icon="🧬")
st.title("🧬 Universal Disease & Pathogen DNA Explorer")
st.caption("Live NCBI GenBank lookup, protein translation & PCR primer designer for students worldwide")

Entrez.email = "student.bio.explorer@gmail.com"

NEPAL_PANEL = {
    "Cholera (Vibrio cholerae - ctxA)": {
        "accession": "NC_002505.1",
        "info": "Spreads via contaminated water; ctxA encodes cholera toxin causing acute watery diarrhea.",
    },
    "Typhoid (Salmonella Typhi - invA)": {
        "accession": "NC_003198.1",
        "info": "Endemic enteric fever; invA enables bacterial invasion of human intestinal epithelial cells.",
    },
    "Tuberculosis (Mycobacterium tuberculosis - rpoB)": {
        "accession": "NC_000962.3",
        "info": "Airborne bacterial infection; mutations in rpoB cause rifampicin drug resistance.",
    },
    "Malaria (Plasmodium falciparum - kelch13)": {
        "accession": "NC_036769.1",
        "info": "Mosquito-borne parasite; kelch13 mutations serve as key markers for artemisinin resistance.",
    },
    "Dengue (DENV-2 - Envelope E)": {
        "accession": "NC_001474.2",
        "info": "Aedes mosquito-borne virus; Envelope protein mediates host cell binding and entry.",
    },
    "Kala-azar / Visceral Leishmaniasis (Leishmania donovani)": {
        "accession": "NC_018228.1",
        "info": "Sandfly-transmitted protozoan disease causing prolonged fever, weight loss, and enlarged spleen/liver in the Terai.",
    },
    "Chikungunya (CHIKV)": {
        "accession": "NC_004162.2",
        "info": "Mosquito-borne alphavirus causing acute fever and severe, sometimes lingering joint pain.",
    },
    "Rabies (Lyssavirus rabies)": {
        "accession": "NC_001542.1",
        "info": "Fatal neurotropic virus usually transmitted by dog bites; post-exposure prophylaxis is critical.",
    },
    "Leptospirosis (Leptospira interrogans)": {
        "accession": "NC_005823.1",
        "info": "Zoonotic spirochete spread through floodwater or soil contaminated by animal urine during monsoon.",
    },
    "Hepatitis A (HAV)": {
        "accession": "AB279735.1",
        "info": "Fecal-oral picornavirus causing acute self-limiting hepatitis; linked to unsafe drinking water.",
    },
    "Hepatitis B (HBV)": {
        "accession": "NC_003977.2",
        "info": "Bloodborne/perinatal DNA virus that can cause chronic hepatitis, cirrhosis, and liver cancer.",
    },
    "Rotavirus Diarrhea (Rotavirus A)": {
        "accession": "NC_011502.2",
        "info": "Leading cause of severe dehydrating diarrhea in infants and young children.",
    },
    "Falciparum Malaria (Plasmodium falciparum)": {
        "accession": "NC_036769.1",
        "info": "Most dangerous malaria species; can cause cerebral malaria and rapid complications if untreated.",
    },
    "Dengue Fever Type 1 (DENV-1)": {
        "accession": "NC_001477.1",
        "info": "One of four dengue serotypes; prior infection with another serotype raises severe dengue risk.",
    },
    "Dengue Fever Type 3 (DENV-3)": {
        "accession": "NC_001475.2",
        "info": "Aedes-borne flavivirus serotype linked to seasonal urban and semi-urban outbreaks in Nepal.",
    },
    "Dengue Fever Type 4 (DENV-4)": {
        "accession": "NC_002640.1",
        "info": "Fourth dengue serotype; co-circulation across seasons complicates vector surveillance.",
    },
    "Influenza A / Seasonal Flu (H1N1)": {
        "accession": "NC_026433.1",
        "info": "Segmented RNA respiratory virus driving seasonal outbreaks and occasional pandemic shifts.",
    },
    "COVID-19 (SARS-CoV-2)": {
        "accession": "NC_045512.2",
        "info": "Coronavirus causing respiratory and systemic illness; spike gene tracks variants of concern.",
    },
    "Hepatitis C (HCV)": {
        "accession": "NC_004102.1",
        "info": "Bloodborne RNA virus that frequently establishes chronic infection and liver fibrosis.",
    },
    "Measles (Measles morbillivirus)": {
        "accession": "NC_001498.1",
        "info": "Highly contagious paramyxovirus causing fever, rash, and immune suppression when vaccine coverage drops.",
    },
    "Mumps (Mumps orthorubulavirus)": {
        "accession": "NC_002200.1",
        "info": "Viral infection classically causing parotid gland swelling; can affect testes, ovaries, or meninges.",
    },
    "Rubella / German Measles (Rubella virus)": {
        "accession": "NC_001545.2",
        "info": "Mild rash illness in children, but maternal infection can cause congenital rubella syndrome.",
    },
    "Enterovirus / Hand, Foot, and Mouth Disease (EV-A71)": {
        "accession": "NC_001765.1",
        "info": "Picornavirus causing mouth ulcers and palm/sole rashes in kids; EV-A71 can rarely cause neurologic issues.",
    },
    "Shigellosis / Bacillary Dysentery (Shigella flexneri)": {
        "accession": "NC_004337.2",
        "info": "Invasive bacterial dysentery causing bloody/mucoid stools; spreads easily in crowded sanitation settings.",
    },
    "Melioidosis (Burkholderia pseudomallei)": {
        "accession": "NC_006350.1",
        "info": "Soil-dwelling bacterium causing pneumonia and abscesses; under-recognized in warm, wet agricultural zones.",
    },
    "Ascariasis / Roundworm (Ascaris lumbricoides)": {
        "accession": "NC_016198.1",
        "info": "Soil-transmitted helminth common in rural communities; heavy loads can cause malnutrition or bowel blockage.",
    },
    "Hookworm Infection (Ancylostoma duodenale)": {
        "accession": "NC_003415.1",
        "info": "Intestinal parasite entering through bare skin; causes chronic blood loss and iron-deficiency anemia.",
    },
    "Lymphatic Filariasis / Elephantiasis (Wuchereria bancrofti)": {
        "accession": "NC_016186.1",
        "info": "Mosquito-transmitted filarial worm that damages lymphatics, leading to lymphedema and hydrocele.",
    },
    "Giardiasis / Waterborne Diarrhea (Giardia lamblia)": {
        "accession": "NC_001622.1",
        "info": "Flagellated protozoan spread via untreated water; causes greasy diarrhea, bloating, and malabsorption.",
    },
    "Amoebic Dysentery (Entamoeba histolytica)": {
        "accession": "NC_001427.1",
        "info": "Protozoan parasite causing colitis and occasional liver abscesses in areas with contaminated water.",
    },
    "Neurocysticercosis / Pork Tapeworm (Taenia solium)": {
        "accession": "NC_004022.1",
        "info": "Larval tapeworm cysts in the brain/CNS; a leading preventable cause of adult-onset seizures in endemic regions.",
    },
    "Scabies / Skin Mite (Sarcoptes scabiei)": {
        "accession": "NC_031334.1",
        "info": "Burrowing skin mite causing intense itching and secondary bacterial skin infections in households.",
    },
    "Leprosy / Hansen's Disease (Mycobacterium leprae)": {
        "accession": "NC_002677.1",
        "info": "Slow-growing bacterium affecting peripheral nerves and skin; curable with multidrug therapy.",
    },
    "Pneumonia / Respiratory Infection (Streptococcus pneumoniae)": {
        "accession": "NC_003028.3",
        "info": "Major bacterial cause of community-acquired pneumonia, meningitis, and otitis media.",
    },
    "Whooping Cough / Pertussis (Bordetella pertussis)": {
        "accession": "NC_002929.2",
        "info": "Contagious respiratory bacterium causing severe coughing fits, especially dangerous for infants.",
    },
}

def render_sequence_analysis(record):
    dna = record.seq[:3000]
    st.success(f"✅ Loaded: {record.description}")
    c1, c2, c3 = st.columns(3)
    c1.metric("Fetched Length", f"{len(dna)} bp")
    c2.metric("GC Content", f"{gc_fraction(dna) * 100:.1f}%")

    if len(dna) >= 250:
        fwd = dna[40:60]
        rev = dna[220:240].reverse_complement()
        c3.metric("Forward Tm", f"{mt.Tm_NN(fwd):.1f} °C")
        st.code(f"Forward Primer (5'->3'): {fwd} | GC: {gc_fraction(fwd) * 100:.1f}% | Tm: {mt.Tm_NN(fwd):.1f}°C")
        st.code(f"Reverse Primer (5'->3'): {rev} | GC: {gc_fraction(rev) * 100:.1f}% | Tm: {mt.Tm_NN(rev):.1f}°C")

    st.text_area("Live DNA Sequence (5' -> 3'):", str(dna), height=110)
    protein = dna[: (len(dna) // 3) * 3].translate(to_stop=True)
    st.text_area("Translated Amino Acid (Protein) Sequence:", str(protein), height=80)

mode = st.radio(
    "Choose Mode:",
    ["🌍 Live Global Disease / Gene Search (All Diseases)", "🇳🇵 Quick Nepal Rural Health Panel"],
)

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
                search.close()

                if not ids and gene.strip():
                    search = Entrez.esearch(db="nucleotide", term=f"{organism} {gene}", retmax=1)
                    ids = Entrez.read(search)["IdList"]
                    search.close()

                if ids:
                    fetch = Entrez.efetch(db="nucleotide", id=ids[0], rettype="fasta", retmode="text", seq_stop=3000)
                    record = SeqIO.read(fetch, "fasta")
                    fetch.close()
