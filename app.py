import streamlit as st
import pandas as pd
from Bio import Entrez, SeqIO
import io

# --- PAGE CONFIGURATION ---
st.set_page_config(
    page_title="Universal & Nepal Disease DNA Explorer",
    page_icon="🧬",
    layout="wide"
)

# --- NCBI ENTREZ SETUP ---
Entrez.email = "disease.dna.explorer@example.com"

# --- DISEASE DATABASE (105 Global & Nepal Prevalent Diseases) ---
# Format: (Name, Category, Region, Pathogen/Gene, Cause, Symptoms, Effects)
RAW_DISEASES = [
    # --- NEPAL HIGH-PRIORITY & VECTOR-BORNE ---
    ("Dengue Fever", "Viral / Vector-borne", "Nepal & Global", "DENV NS1 / Polyprotein", "Dengue virus transmitted by Aedes aegypti mosquitoes.", "High fever, severe headache, pain behind eyes, joint/muscle pain, rash.", "Plasma leakage, severe bleeding, dengue shock syndrome."),
    ("Japanese Encephalitis", "Viral / Vector-borne", "Nepal (Terai) & Asia", "JEV Envelope (E) gene", "Flavivirus transmitted by Culex tritaeniorhynchus mosquitoes.", "Sudden fever, headache, neck stiffness, disorientation, seizures.", "Permanent neurological damage, coma, high fatality in severe cases."),
    ("Kala-azar (Visceral Leishmaniasis)", "Parasitic / Vector-borne", "Nepal (Terai) & Global", "Leishmania donovani kinetoplast DNA", "Protozoan parasite transmitted by infected female sandflies.", "Irregular fever, weight loss, enlarged spleen and liver, anemia.", "Immune suppression, fatal organ failure if untreated."),
    ("Scrub Typhus", "Bacterial / Vector-borne", "Nepal & Asia-Pacific", "Orientia tsutsugamushi 56-kDa gene", "Bacterium transmitted by bites of infected larval mites (chiggers).", "Fever, chills, headache, dark scab (eschar) at bite site, rash.", "Acute respiratory distress, encephalitis, multi-organ failure."),
    ("Malaria (Plasmodium falciparum)", "Parasitic / Vector-borne", "Nepal & Global", "PfHRP2 / 18S rRNA", "Parasite transmitted by female Anopheles mosquitoes.", "Cyclical high fever, shaking chills, profuse sweating, nausea.", "Cerebral malaria, severe anemia, kidney failure."),
    ("Malaria (Plasmodium vivax)", "Parasitic / Vector-borne", "Nepal & Global", "PvMSP1 / 18S rRNA", "Relapsing malaria parasite transmitted by Anopheles mosquitoes.", "Periodic fever, chills, fatigue, splenomegaly.", "Dormant liver hypnozoites causing recurrent relapses."),
    ("Lymphatic Filariasis", "Parasitic / Vector-borne", "Nepal & Tropical", "Wuchereria bancrofti Ssp I repeat", "Microscopic thread-like worms transmitted by mosquitoes.", "Often asymptomatic initially; fever, swollen lymph nodes.", "Elephantiasis (severe limb/genital swelling), permanent disability."),
    ("Chikungunya", "Viral / Vector-borne", "Nepal & Global", "CHIKV E1 envelope gene", "Alphavirus spread by Aedes mosquitoes.", "Abrupt fever, debilitating joint pain, muscle pain, headache.", "Chronic arthritis lasting months to years."),
    ("Zika Virus Disease", "Viral / Vector-borne", "Global", "ZIKV NS5 gene", "Flavivirus transmitted primarily by Aedes mosquitoes.", "Mild fever, rash, conjunctivitis, joint pain.", "Microcephaly in newborns, Guillain-Barre syndrome."),
    ("Yellow Fever", "Viral / Vector-borne", "Tropical Regions", "YFV 5' UTR / NS5", "Flavivirus spread by Aedes and Haemagogus mosquitoes.", "Fever, chills, severe back pain, nausea.", "Jaundice, liver/kidney failure, internal bleeding."),
    ("West Nile Virus", "Viral / Vector-borne", "Global", "WNV Envelope gene", "Flavivirus transmitted by Culex mosquitoes.", "Fever, headache, body aches, skin rash.", "Encephalitis, meningitis, muscle weakness."),
    ("Chagas Disease", "Parasitic / Vector-borne", "Americas", "Trypanosoma cruzi kDNA", "Parasite transmitted by triatomine (kissing) bugs.", "Fever, fatigue, swelling near bite (Romana's sign).", "Chronic heart failure, enlarged esophagus or colon."),
    ("Sleeping Sickness (African Trypanosomiasis)", "Parasitic / Vector-borne", "Sub-Saharan Africa", "Trypanosoma brucei VSG gene", "Protozoan transmitted by tsetse flies.", "Fever, headaches, joint pains, itching.", "Disrupted sleep cycle, confusion, fatal neurological decline."),
    ("Lyme Disease", "Bacterial / Vector-borne", "North America & Europe", "Borrelia burgdorferi OspA", "Spirochete bacterium transmitted by Ixodes ticks.", "Bull's-eye rash (erythema migrans), fever, fatigue.", "Chronic joint inflammation, facial palsy, heart block."),
    ("Plague", "Bacterial / Vector-borne", "Global (Foci)", "Yersinia pestis pla gene", "Bacterium transmitted by fleas from rodents.", "Swollen painful lymph nodes (buboes), fever, chills.", "Septicemia, tissue necrosis, pneumonic spread."),

    # --- WATERBORNE, ENTERIC & NEPAL MONSOON DISEASES ---
    ("Typhoid Fever", "Bacterial / Waterborne", "Nepal & Global", "Salmonella typhi viaB / fliC", "Ingestion of food/water contaminated with Salmonella enterica Typhi.", "Prolonged high fever, weakness, stomach pain, headache, constipation/diarrhea.", "Intestinal perforation, internal hemorrhage, sepsis."),
    ("Paratyphoid Fever", "Bacterial / Waterborne", "Nepal & Asia", "Salmonella paratyphi A spaO", "Salmonella enterica serovars Paratyphi A, B, or C.", "Sustained fever, malaise, rose spots on chest, abdominal discomfort.", "Bacteremia, intestinal complications."),
    ("Cholera", "Bacterial / Waterborne", "Nepal & Global", "Vibrio cholerae ctxA (cholera toxin)", "Ingestion of water/food contaminated with Vibrio cholerae.", "Profuse watery diarrhea ('rice-water stools'), vomiting, leg cramps.", "Rapid severe dehydration, hypovolemic shock, death within hours."),
    ("Hepatitis A", "Viral / Waterborne", "Nepal & Global", "HAV VP1/2A junction", "Fecal-oral transmission via contaminated water or food.", "Jaundice, dark urine, fatigue, nausea, abdominal pain.", "Acute liver inflammation; rarely acute liver failure."),
    ("Hepatitis E", "Viral / Waterborne", "Nepal & South Asia", "HEV ORF2 capsid gene", "Waterborne virus common during monsoon flooding in Nepal.", "Jaundice, anorexia, enlarged tender liver, nausea.", "High mortality risk in pregnant women due to fulminant hepatitis."),
    ("Amoebiasis (Amoebic Dysentery)", "Parasitic / Waterborne", "Nepal & Global", "Entamoeba histolytica 18S rRNA", "Ingestion of protozoan cysts in contaminated water/food.", "Bloody diarrhea, abdominal cramping, fever.", "Amoebic liver abscess, intestinal perforation."),
    ("Giardiasis", "Parasitic / Waterborne", "Nepal & Global", "Giardia lamblia beta-giardin", "Ingestion of Giardia cysts from untreated water.", "Greasy diarrhea, gas, abdominal cramps, bloating.", "Malabsorption, weight loss, chronic fatigue."),
    ("Shigellosis (Bacillary Dysentery)", "Bacterial / Waterborne", "Nepal & Global", "Shigella dysenteriae ipaH gene", "Direct fecal-oral contact or contaminated food/water.", "Bloody mucoid diarrhea, high fever, painful stomach cramps.", "Hemolytic uremic syndrome, severe dehydration."),
    ("Rotavirus Gastroenteritis", "Viral / Enteric", "Nepal & Global", "Rotavirus VP7 / VP4 genes", "Highly contagious fecal-oral virus affecting infants/children.", "Severe watery diarrhea, vomiting, fever.", "Life-threatening dehydration in infants."),
    ("Norovirus Infection", "Viral / Enteric", "Global", "Norovirus RdRp / VP1", "Contaminated food, water, or surfaces.", "Projectile vomiting, watery diarrhea, stomach cramps.", "Acute dehydration, rapid institutional outbreaks."),
    ("Leptospirosis", "Bacterial / Waterborne", "Nepal (Monsoon) & Tropical", "Leptospira interrogans lipL32", "Contact with water/soil contaminated with infected animal urine.", "High fever, red eyes, calf muscle pain, headache.", "Weil's disease (kidney damage, liver failure, meningitis)."),
    ("Ascariasis (Roundworm)", "Parasitic / Soil-transmitted", "Nepal & Global", "Ascaris lumbricoides ITS1", "Ingestion of worm eggs from soil-contaminated food.", "Abdominal discomfort, visible worms in stool, cough.", "Intestinal blockage, malnutrition in children."),
    ("Hookworm Infection", "Parasitic / Soil-transmitted", "Nepal & Tropical", "Ancylostoma duodenale / Necator americanus COI", "Larvae penetrating skin from contaminated soil.", "Itchy rash at entry, abdominal pain, fatigue.", "Severe iron-deficiency anemia, protein loss."),

    # --- RESPIRATORY & AIRBORNE DISEASES ---
    ("Tuberculosis (TB)", "Bacterial / Airborne", "Nepal & Global", "Mycobacterium tuberculosis rpoB / IS6110", "Airborne droplets containing Mycobacterium tuberculosis.", "Persistent cough (>2 weeks), coughing blood, night sweats, weight loss.", "Lung cavitation, extrapulmonary TB (spine, brain), drug resistance."),
    ("COVID-19 (SARS-CoV-2)", "Viral / Airborne", "Nepal & Global", "SARS-CoV-2 Spike (S) / RdRp", "Respiratory droplets and aerosols from infected individuals.", "Fever, dry cough, fatigue, loss of taste/smell, sore throat.", "Pneumonia, acute respiratory distress syndrome (ARDS), long COVID."),
    ("Influenza A (H1N1 / H3N2)", "Viral / Airborne", "Nepal & Global", "Influenza A Hemagglutinin (HA)", "Airborne droplets from coughing or sneezing.", "Sudden fever, body aches, cough, sore throat, runny nose.", "Viral pneumonia, secondary bacterial infections."),
    ("Influenza B", "Viral / Airborne", "Global", "Influenza B Neuraminidase (NA)", "Respiratory droplets from infected humans.", "Fever, chills, muscle aches, fatigue, cough.", "Respiratory complications in elderly and children."),
    ("Avian Influenza (H5N1)", "Viral / Zoonotic", "Global", "H5N1 HA cleavage site", "Direct contact with infected poultry or contaminated environments.", "High fever, cough, shortness of breath, conjunctivitis.", "Severe pneumonia, multi-organ dysfunction, high fatality."),
    ("Measles", "Viral / Airborne", "Nepal & Global", "Measles virus N (nucleoprotein) gene", "Highly contagious airborne morbillivirus.", "High fever, cough, runny nose, red eyes, Koplik spots, full-body rash.", "Pneumonia, encephalitis, subacute sclerosing panencephalitis."),
]
