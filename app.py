import streamlit as st
import pandas as pd
from Bio import Entrez, SeqIO
import io

# ---------------------------------------------------------
# 1. PAGE CONFIGURATION & NCBI SETUP
# ---------------------------------------------------------
st.set_page_config(
    page_title="Nepal & Global Disease NCBI DNA Explorer",
    page_icon="🧬",
    layout="wide"
)

Entrez.email = "nepal.bioinformatics.explorer@example.com"

# ---------------------------------------------------------
# 2. NEPAL-PRIORITIZED & UNIVERSAL DISEASE DATABASE
# ---------------------------------------------------------
DISEASE_DB = []
    {
        "name": "Dengue Fever",
        "category": "Vector-Borne Viral",
        "nepal_context": "High burden in Koshi Province (Sunsari, Morang, Jhapa), Terai, and Kathmandu Valley during monsoon/post-monsoon.",
        "pathogen": "Dengue Virus (DENV-1, DENV-2, DENV-3)",
        "gene_target": "NS1 Glycoprotein / Polyprotein",
        "accession": "NC_001477.1",
        "causes": "Bite of infected female Aedes aegypti and Aedes albopictus mosquitoes breeding in clean stagnant water.",
        "symptoms": "Sudden high fever, severe frontal headache, retro-orbital (behind eyes) pain, severe joint/muscle pain, skin rash.",
        "effects": "Dengue Hemorrhagic Fever, plasma leakage, thrombocytopenia (low platelets), dengue shock syndrome.",
        "prevention": "Weekly water container cleaning, mosquito nets, repellents, full-sleeve clothing.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Sickle Cell Anemia (Tharu Belt Focus)",
        "category": "Genetic / Hereditary",
        "nepal_context": "Endemic hereditary hemoglobinopathy in Western Terai Nepal (Dang, Banke, Bardiya, Kailali, Kanchanpur), primarily affecting the Tharu population.",
        "pathogen": "Inherited HBB Gene Point Mutation (rs334, GAG->GTG)",
        "gene_target": "HBB (Hemoglobin Subunit Beta)",
        "accession": "NM_000518.5",
        "causes": "Autosomal recessive single-nucleotide substitution replacing glutamic acid with valine at codon 6 of beta-globin.",
        "symptoms": "Vaso-occlusive pain crises, chronic hemolytic anemia, dactylitis (hand-foot swelling), jaundice, fatigue.",
        "effects": "Organ ischemia, splenic sequestration, stroke risk, acute chest syndrome, susceptibility to infections.",
        "prevention": "Pre-marital genetic carrier screening, newborn screening programs in Terai hospitals, hydroxyurea therapy.",
        "fallback_seq": "ATGGTGCACCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGC"
    },
    {
        "name": "Japanese Encephalitis (JE)",
        "category": "Vector-Borne Viral",
        "nepal_context": "Endemic across Nepal's Terai districts (including Sunsari and Morang) and inner valleys; linked to paddy fields and pig farming.",
        "pathogen": "Japanese Encephalitis Virus (Flavivirus)",
        "gene_target": "Envelope (E) Protein Gene",
        "accession": "NC_001437.1",
        "causes": "Transmitted by Culex tritaeniorhynchus mosquitoes amplifying in wading birds and pigs.",
        "symptoms": "Rapid onset high fever, severe headache, neck stiffness, disorientation, tremors, convulsions.",
        "effects": "Acute viral encephalitis, permanent motor/cognitive deficits, coma, 20-30% fatality in severe cases.",
        "prevention": "Routine childhood JE immunization in Nepal, bed nets, mosquito control near agricultural fields.",
        "fallback_seq": "ATGAAGTTGTCGAATTTCCAGGGGAAGCTTTTGATGACCATCAACAACACGGACATTGCAGACGTTATCGTGATTCCCACCTCAAAAGGAGAGAACAGATGCTGGGTCCGGGCAATCGACGTCGGCTACATGTGTGAGGACACTATCACGTACGAATGTCCTAAGCTTACCATGGGCAATGATCCAGAGGATGTGGATTGCTGGTGTGACAACCAAGAAGTCTACGTCCAATATGGACGGTGCACGCGGACC"
    },
    {
        "name": "Kala-azar (Visceral Leishmaniasis)",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Historically concentrated in Eastern and Central Terai districts of Nepal (Koshi and Madhesh Provinces); targeted for elimination.",
        "pathogen": "Leishmania donovani",
        "gene_target": "GP63 Surface Protease / kDNA",
        "accession": "XM_003858662.1",
        "causes": "Bite of infected female Phlebotomus argentipes sandflies active at night in rural mud-plastered homes.",
        "symptoms": "Prolonged irregular fever (>2 weeks), progressive weight loss, massive splenomegaly, hepatomegaly, anemia.",
        "effects": "Pancytopenia, secondary bacterial infections, post-kala-azar dermal leishmaniasis (PKDL), fatal if untreated.",
        "prevention": "Indoor residual spraying (IRS), fine-mesh bed nets, sealing cracks in mud walls, single-dose liposomal amphotericin B.",
        "fallback_seq": "ATGTCCGTCGACAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGC"
    },
    {
        "name": "Scrub Typhus",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Major cause of acute undifferentiated febrile illness across Nepal's Terai and mid-hills, especially post-2015 earthquake.",
        "pathogen": "Orientia tsutsugamushi",
        "gene_target": "56-kDa Type-Specific Antigen Gene",
        "accession": "M33004.1",
        "causes": "Bite of infected larval trombiculid mites (chiggers) found in agricultural fields, bushes, and rodent habitats.",
        "symptoms": "High fever, chills, severe headache, myalgia, characteristic black necrotic eschar at bite site, lymphadenopathy.",
        "effects": "Interstitial pneumonia, meningoencephalitis, acute kidney injury, septic shock if doxycycline is delayed.",
        "prevention": "Avoid sitting directly on grass/scrub, wear protective boots/clothing during farming, rodent control.",
        "fallback_seq": "ATGAAAAAAATTATGTTAATTGCTAGTGCAATGTCAGCATTAAGTTTACCATTTAGTGCAATAGCAATAGAATTAGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGT"
    },
    {
        "name": "Typhoid & Paratyphoid Fever",
        "category": "Bacterial Waterborne",
        "nepal_context": "One of Nepal's leading causes of febrile hospitalizations due to seasonal monsoon water contamination; rising XDR/MDR strains.",
        "pathogen": "Salmonella enterica serovar Typhi",
        "gene_target": "fliC Flagellin / viaB Locus",
        "accession": "NC_003198.1",
        "causes": "Fecal-oral ingestion of contaminated drinking water, street food, or raw vegetables washed in unsafe water.",
        "symptoms": "Step-ladder rising high fever, abdominal pain, headache, coated tongue, constipation or diarrhea.",
        "effects": "Ileal perforation, gastrointestinal hemorrhage, typhoid encephalopathy, bacteremia.",
        "prevention": "Typhoid Conjugate Vaccine (TCV) in Nepal's national schedule, boiling/chlorinating water, handwashing.",
        "fallback_seq": "ATGGCACAAGTCATTAATACAAACAGCCTGTCGCTGTTGACCCAGAATAACCTGAACAAATCCCAGTCCGCTCTGGGCACCGCTATCGAGCGTCTGTCTTCCGGTCTGCGTATCAACAGCGCGAAAGACGATGCGGCAGGTCAGGCGATTGCTAACCGTTTTACCGCGAACATCAAAGGTCTGACTCAGGCTTCCCGTAACGCTAACGACGGTATCTCCATTGCGCAGACCACTGAAGGCGCGCTGAACGAA"
    },
    {
        "name": "Tuberculosis (MDR & Drug-Sensitive TB)",
        "category": "Bacterial Respiratory",
        "nepal_context": "Top public health priority across urban centers (Kathmandu, Biratnagar, Dharan) and hills; monitored via Nepal National TB Program.",
        "pathogen": "Mycobacterium tuberculosis",
        "gene_target": "rpoB (Rifampicin Resistance Determining Region)",
        "accession": "NC_000962.3",
        "causes": "Airborne droplet nuclei inhaled when individuals with active pulmonary TB cough or sneeze.",
        "symptoms": "Chronic cough (>2-3 weeks), hemoptysis (blood in sputum), evening rise in temperature, drenching night sweats, weight loss.",
        "effects": "Pulmonary cavitation, pleural effusion, miliary TB, tuberculous meningitis, spinal TB (Pott's disease).",
        "prevention": "BCG vaccine at birth, GeneXpert molecular screening, complete DOTS therapy adherence.",
        "fallback_seq": "ATGGCTGACGTCCCGCCGGTCGTCGACGTCGTCGACGTCGGCGAGCTGATCGAGGCCGGCCGCGTCGCCGTCGCCGACGACGTCGTCGTCGTCGACGTCGACGTCGGCGAGCTGATCGAGGCCGGCCGCGTCGCCGTCGCCGACGACGTCGTCGTCGTCGACGTCGACGTCGGCGAGCTGATCGAGGCCGGCCGCGTCGCCGTCGCCGACGACGTCGTCGTCGTCGACGTCGACGTCGGCGAGCTGATCGAG"
    },
    {
        "name": "Cholera (Acute Watery Diarrhea)",
        "category": "Bacterial Waterborne",
        "nepal_context": "Sporadic seasonal outbreaks in Kathmandu Valley, Terai flood zones, and districts with disrupted sanitation.",
        "pathogen": "Vibrio cholerae O1 / O139",
        "gene_target": "ctxA (Cholera Toxin Subunit A)",
        "accession": "NC_002505.1",
        "causes": "Ingestion of water or food contaminated with toxigenic Vibrio cholerae bacteria.",
        "symptoms": "Sudden painless profuse watery diarrhea ('rice-water stools'), effortless vomiting, severe leg cramps.",
        "effects": "Rapid loss of liters of fluid, severe hypovolemic shock, metabolic acidosis, acute renal failure.",
        "prevention": "Safe treated drinking water, immediate Oral Rehydration Solution (ORS), sanitation hygiene."
    }
