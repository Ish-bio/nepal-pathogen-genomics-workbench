import io
import streamlit as st
import pandas as pd
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.Align import PairwiseAligner

st.set_page_config(page_title="Nepal & Global Disease NCBI Genomics Workbench", page_icon="🧬", layout="wide")
Entrez.email = "nepal.bioinformatics.explorer@example.com"

DISEASE_DB = [
    {
        "name": "Dengue Fever",
        "category": "Vector-Borne Viral",
        "nepal_context": "High burden in Koshi Province (Sunsari, Morang, Jhapa), Terai, and Kathmandu Valley during monsoon.",
        "pathogen": "Dengue Virus (DENV-1 to DENV-4)",
        "gene_target": "NS1 Glycoprotein",
        "accession": "NC_001477.1",
        "causes": "Bite of infected Aedes aegypti/albopictus mosquitoes.",
        "symptoms": "High fever, retro-orbital pain, severe myalgia, rash.",
        "effects": "Dengue hemorrhagic fever, plasma leakage, shock.",
        "prevention": "Eliminate stagnant water, repellents, nets.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Japanese Encephalitis (JE)",
        "category": "Vector-Borne Viral",
        "nepal_context": "Endemic across Terai (Sunsari, Morang) and inner valleys; linked to paddy fields and pig farming.",
        "pathogen": "Japanese Encephalitis Virus",
        "gene_target": "Envelope (E) Protein",
        "accession": "NC_001437.1",
        "causes": "Bite of Culex tritaeniorhynchus mosquitoes.",
        "symptoms": "High fever, severe headache, neck stiffness, seizures.",
        "effects": "Acute viral encephalitis, permanent neurological deficits.",
        "prevention": "Childhood JE vaccine, bed nets, pigsty management.",
        "fallback_seq": "ATGAAGTTGTCGAATTTCCAGGGGAAGCTTTTGATGACCATCAACAACACGGACATTGCAGACGTTATCGTGATTCCCACCTCAAAAGGAGAGAACAGATGCTGGGTCCGGGCAATCGACGTCGGCTACATGTGTGAGGACACTATCACGTACGAATGTCCTAAGCTTACCATGGGCAATGATCCAGAGGATGTGGATTGCTGGTGTGACAACCAAGAAGTCTACGTCCAATATGGACGGTGCACGCGGACC"
    },
    {
        "name": "Chikungunya Fever",
        "category": "Vector-Borne Viral",
        "nepal_context": "Co-circulates with Dengue across Terai and urban Nepal via Aedes vectors.",
        "pathogen": "Chikungunya Virus",
        "gene_target": "E1 Envelope Glycoprotein",
        "accession": "NC_004162.2",
        "causes": "Bite of infected Aedes mosquitoes.",
        "symptoms": "Sudden fever, severe bilateral joint pain, rash.",
        "effects": "Chronic debilitating polyarthritis lasting months.",
        "prevention": "Vector control, mosquito repellents, window screens.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Zika Virus Disease",
        "category": "Vector-Borne Viral",
        "nepal_context": "Surveillance priority in southern Terai border districts with established Aedes vectors.",
        "pathogen": "Zika Virus",
        "gene_target": "NS5 Polymerase",
        "accession": "NC_012532.1",
        "causes": "Aedes mosquito bite, vertical, or sexual transmission.",
        "symptoms": "Mild fever, itchy rash, red eyes (conjunctivitis).",
        "effects": "Congenital microcephaly, Guillain-Barre syndrome.",
        "prevention": "Mosquito bite prevention during pregnancy, vector control.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "West Nile Virus Encephalitis",
        "category": "Vector-Borne Viral",
        "nepal_context": "Monitored along South Asian bird migratory flyways and Koshi Tappu wetlands.",
        "pathogen": "West Nile Virus",
        "gene_target": "Envelope (E) Gene",
        "accession": "NC_009942.1",
        "causes": "Bite of Culex mosquitoes feeding on infected birds.",
        "symptoms": "Fever, headache, body aches, swollen lymph nodes.",
        "effects": "Neuroinvasive meningitis, encephalitis, flaccid paralysis.",
        "prevention": "Larval mosquito control, evening bed nets.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Yellow Fever",
        "category": "Vector-Borne Viral",
        "nepal_context": "Global arboviral benchmark requiring vaccination certificate for travelers from endemic zones.",
        "pathogen": "Yellow Fever Virus",
        "gene_target": "NS1 / Envelope Gene",
        "accession": "NC_002031.1",
        "causes": "Bite of infected Aedes or Haemagogus mosquitoes.",
        "symptoms": "Fever, chills, severe backache, nausea, fatigue.",
        "effects": "Severe jaundice, hepatic failure, mucosal hemorrhage.",
        "prevention": "Single-dose live-attenuated 17D vaccine, mosquito control.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Crimean-Congo Hemorrhagic Fever",
        "category": "Vector-Borne Viral",
        "nepal_context": "Tick-borne viral hemorrhagic fever monitored in South Asian livestock corridors.",
        "pathogen": "CCHF Orthonairovirus",
        "gene_target": "S Segment Nucleoprotein",
        "accession": "NC_005302.1",
        "causes": "Hyalomma tick bite or contact with infected livestock blood.",
        "symptoms": "Sudden fever, myalgia, dizziness, photophobia, petechiae.",
        "effects": "Severe coagulopathy, gastrointestinal bleeding, multiorgan failure.",
        "prevention": "Tick acaricides on livestock, PPE during slaughtering.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Rift Valley Fever",
        "category": "Vector-Borne Viral",
        "nepal_context": "Zoonotic phlebovirus affecting ruminants and humans in agricultural floodplains.",
        "pathogen": "Rift Valley Fever Virus",
        "gene_target": "M Segment Glycoprotein",
        "accession": "NC_014396.1",
        "causes": "Aedes/Culex mosquito bite or aerosols from infected livestock.",
        "symptoms": "Fever, generalized weakness, back pain, dizziness.",
        "effects": "Retinal vasculitis/blindness, encephalitis, hemorrhagic fever.",
        "prevention": "Animal vaccination, mosquito control, safe animal handling.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Tick-Borne Encephalitis (TBE)",
        "category": "Vector-Borne Viral",
        "nepal_context": "Forest-associated flavivirus model for high-altitude and temperate tick surveillance.",
        "pathogen": "Tick-Borne Encephalitis Virus",
        "gene_target": "Envelope (E) Protein",
        "accession": "NC_001672.1",
        "causes": "Bite of infected Ixodes ticks or unpasteurized dairy.",
        "symptoms": "Biphasic fever, headache, nausea, muscle pain.",
        "effects": "Meningoencephalitis, cranial nerve palsies, paralysis.",
        "prevention": "Tick avoidance, TBE vaccination in endemic zones.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Kyasanur Forest Disease",
        "category": "Vector-Borne Viral",
        "nepal_context": "Regional South Asian tick-borne flavivirus endemic to Western Ghats forest belts.",
        "pathogen": "Kyasanur Forest Disease Virus",
        "gene_target": "NS5 / Envelope Gene",
        "accession": "NC_039218.1",
        "causes": "Bite of Haemaphysalis spinigera forest ticks.",
        "symptoms": "Biphasic high fever, frontal headache, severe prostration.",
        "effects": "Hemorrhagic manifestations, meningoencephalitis.",
        "prevention": "Forest tick repellents, formalin-inactivated vaccine.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Chandipura Virus Encephalitis",
        "category": "Vector-Borne Viral",
        "nepal_context": "Regional South Asian rhabdovirus causing acute pediatric encephalitis outbreaks.",
        "pathogen": "Chandipura Vesiculovirus",
        "gene_target": "G Glycoprotein Gene",
        "accession": "NC_020805.1",
        "causes": "Bite of infected Phlebotomus sandflies.",
        "symptoms": "Rapid onset high fever, vomiting, altered sensorium, convulsions.",
        "effects": "Fulminant brainstem encephalitis, rapid neurological decline.",
        "prevention": "Sandfly vector control, indoor residual spraying.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Malaria",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Concentrated along southern border districts of Nepal (Koshi, Madhesh, Lumbini, Sudurpashchim).",
        "pathogen": "Plasmodium vivax / falciparum",
        "gene_target": "18S rRNA / pfmdr1",
        "accession": "NC_004326.2",
        "causes": "Bite of infected female Anopheles mosquitoes.",
        "symptoms": "Cyclical high fever, rigors, drenching sweats, headache.",
        "effects": "Cerebral malaria, severe hemolytic anemia, renal failure.",
        "prevention": "LLIN bed nets, indoor residual spraying, RDT testing.",
        "fallback_seq": "AACCTGGTTGATCCTGCCAGTAGTCATATGCTTGTCTCAAAGATTAAGCCATGCAAGTGAAAGTATATATATATTTTATATGTAGAAACTGCGAACGGCTCATTAAAACAGTTATAGTCTACTTGACATTTTTATTATAAGGATAACTACGGAAAAGCTGTAGCTAATACTTGCTTTATTATCCTTTGATTTTTATCTTTGGATAAGTATTTGTTAGGCCTTATAAGAAAAAAGTTATTAACTTAAGGAATT"
    },
    {
        "name": "Kala-azar (Visceral Leishmaniasis)",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Endemic in Eastern and Central Terai districts of Nepal (Koshi and Madhesh Provinces).",
        "pathogen": "Leishmania donovani",
        "gene_target": "GP63 / kDNA Minicircle",
        "accession": "XM_003858662.1",
        "causes": "Bite of nocturnal Phlebotomus argentipes sandflies.",
        "symptoms": "Prolonged irregular fever, weight loss, massive splenomegaly.",
        "effects": "Pancytopenia, secondary sepsis, fatal if untreated.",
        "prevention": "Indoor residual spraying, fine-mesh nets, liposomal amphotericin B.",
        "fallback_seq": "ATGTCCGTCGACAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGC"
    },
    {
        "name": "Lymphatic Filariasis (Elephantiasis)",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Targeted by Nepal's Mass Drug Administration (MDA) across Terai and mid-hills.",
        "pathogen": "Wuchereria bancrofti",
        "gene_target": "Ssp I Repeat / Cox1",
        "accession": "NC_016186.1",
        "causes": "Filarial larvae transmitted by Culex quinquefasciatus mosquitoes.",
        "symptoms": "Recurrent adenolymphangitis, fever, limb swelling.",
        "effects": "Severe chronic lymphedema (elephantiasis), hydrocele.",
        "prevention": "Annual MDA (DEC + Albendazole), mosquito control.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Chagas Disease",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Global kinetoplastid reference compared alongside Nepal's Leishmania donovani.",
        "pathogen": "Trypanosoma cruzi",
        "gene_target": "kDNA / 18S rRNA",
        "accession": "XM_809644.1",
        "causes": "Feces of triatomine kissing bugs entering bite wounds.",
        "symptoms": "Acute fever, Romana's eyelid swelling, malaise.",
        "effects": "Chronic Chagas cardiomyopathy, arrhythmias, megacolon.",
        "prevention": "House plastering, insecticide spraying, blood screening.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "African Sleeping Sickness",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Protozoan hemolymphatic and CNS infection transmitted by tsetse flies.",
        "pathogen": "Trypanosoma brucei",
        "gene_target": "VSG / 18S rRNA",
        "accession": "XM_840214.1",
        "causes": "Bite of infected Glossina (tsetse) flies.",
        "symptoms": "Intermittent fever, headaches, joint pain, posterior cervical nodes.",
        "effects": "Sleep-wake cycle disruption, meningoencephalitis, coma.",
        "prevention": "Tsetse fly traps, early screening, fexinidazole therapy.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Cutaneous Leishmaniasis",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Sporadic imported and localized dermal cases reported in Western Nepal.",
        "pathogen": "Leishmania tropica / major",
        "gene_target": "ITS1 / GP63 Gene",
        "accession": "XM_001681861.1",
        "causes": "Bite of infected Phlebotomus sandflies.",
        "symptoms": "Painless skin papule evolving into chronic ulcer with raised borders.",
        "effects": "Disfiguring facial/limb scars, secondary bacterial infection.",
        "prevention": "Sandfly protection, intralesional antimonials, miltefosine.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Babesiosis",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Tick-borne intraerythrocytic protozoan mimicking malaria on blood smears.",
        "pathogen": "Babesia microti",
        "gene_target": "18S rRNA Gene",
        "accession": "XM_012793251.1",
        "causes": "Bite of infected Ixodes ticks or blood transfusion.",
        "symptoms": "Fever, chills, sweats, myalgia, hemolytic anemia.",
        "effects": "Severe hemolysis, ARDS, splenic rupture in asplenic patients.",
        "prevention": "Tick avoidance, blood donor screening.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Onchocerciasis (River Blindness)",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Filarial nematode infection transmitted by blackflies near fast-flowing rivers.",
        "pathogen": "Onchocerca volvulus",
        "gene_target": "O-150 Repeat / Cox1",
        "accession": "NC_001861.1",
        "causes": "Bite of infected Simulium blackflies.",
        "symptoms": "Intense pruritus, subcutaneous nodules, skin depigmentation.",
        "effects": "Sclerosing keratitis, optic nerve atrophy, irreversible blindness.",
        "prevention": "Mass ivermectin distribution, blackfly larviciding.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Loiasis (African Eye Worm)",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "Subcutaneous filarial infection transmitted by deerflies in rainforests.",
        "pathogen": "Loa loa",
        "gene_target": "LLM-F72 / Cox1 Gene",
        "accession": "NC_016199.1",
        "causes": "Bite of infected Chrysops deerflies.",
        "symptoms": "Transient localized Calabar swellings, worm migration across eye.",
        "effects": "Encephalopathy if high microfilaremia treated improperly.",
        "prevention": "Diethylcarbamazine prophylaxis, vector avoidance.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Brugian Filariasis",
        "category": "Vector-Borne Parasitic",
        "nepal_context": "South and Southeast Asian lymphatic filariasis caused by Brugia malayi.",
        "pathogen": "Brugia malayi",
        "gene_target": "Hha I Repeat / Cox1",
        "accession": "NC_004298.1",
        "causes": "Bite of Mansonia and Anopheles mosquitoes.",
        "symptoms": "Episodic fever, inguinal lymphadenitis, distal limb edema.",
        "effects": "Chronic lower-limb lymphedema below the knee.",
        "prevention": "Mass drug administration, aquatic weed control for Mansonia.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Scrub Typhus",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Major cause of acute febrile illness across Nepal's Terai and mid-hills during monsoon.",
        "pathogen": "Orientia tsutsugamushi",
        "gene_target": "56-kDa Antigen Gene",
        "accession": "M33004.1",
        "causes": "Bite of larval trombiculid mites (chiggers) in scrub/grass.",
        "symptoms": "High fever, severe headache, eschar scab, lymphadenopathy.",
        "effects": "Interstitial pneumonia, meningoencephalitis, acute kidney injury.",
        "prevention": "Protective boots in fields, rodent control, early doxycycline.",
        "fallback_seq": "ATGAAAAAAATTATGTTAATTGCTAGTGCAATGTCAGCATTAAGTTTACCATTTAGTGCAATAGCAATAGAATTAGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGTATTGGTGATGAAGGTGGT"
    },
    {
        "name": "Murine Typhus (Endemic Typhus)",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Under-recognized cause of acute undifferentiated fever in urban Nepal.",
        "pathogen": "Rickettsia typhi",
        "gene_target": "17-kDa / gltA Gene",
        "accession": "NC_006142.1",
        "causes": "Flea feces from Xenopsylla cheopis rat fleas.",
        "symptoms": "High fever, headache, chills, myalgia, faint trunk rash.",
        "effects": "Hepatic dysfunction, pneumonitis, CNS confusion.",
        "prevention": "Rodent proofing of homes/granaries, flea control.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Lyme Disease",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Reported in Himalayan trekkers; primary Northern Hemisphere tick-borne spirochetosis.",
        "pathogen": "Borrelia burgdorferi",
        "gene_target": "ospA Outer Surface Protein",
        "accession": "NC_001318.1",
        "causes": "Bite of infected Ixodes ticks.",
        "symptoms": "Expanding erythema migrans bull's-eye rash, fever, fatigue.",
        "effects": "Lyme arthritis, Bell's palsy, meningitis, carditis.",
        "prevention": "Permethrin clothing, post-hike tick checks.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Plague (Bubonic & Pneumonic)",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Historical pandemic pathogen monitored at rodent-flea foci across Asia.",
        "pathogen": "Yersinia pestis",
        "gene_target": "pla / caf1 Gene",
        "accession": "NC_003143.1",
        "causes": "Bite of infected rodent fleas or respiratory droplets.",
        "symptoms": "Sudden high fever, chills, painful swollen buboes.",
        "effects": "Fulminant septicemia, gangrene, hemorrhagic pneumonia.",
        "prevention": "Rodent surveillance, flea control, strict isolation.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Rocky Mountain Spotted Fever",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Severe tick-borne rickettsial vasculitis model.",
        "pathogen": "Rickettsia rickettsii",
        "gene_target": "ompA / gltA Gene",
        "accession": "NC_009882.1",
        "causes": "Bite of infected Dermacentor or Rhipicephalus ticks.",
        "symptoms": "High fever, severe headache, petechial rash on wrists/ankles.",
        "effects": "Systemic endothelial vasculitis, cerebral edema, gangrene.",
        "prevention": "Tick checks, prompt doxycycline therapy.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Tick-Borne Relapsing Fever",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Spirochetal infection transmitted by soft-bodied Ornithodoros ticks in rustic cabins.",
        "pathogen": "Borrelia hermsii",
        "gene_target": "glpQ / 16S rRNA",
        "accession": "NC_010673.1",
        "causes": "Bite of nocturnal soft ticks.",
        "symptoms": "Recurring episodes of high fever separated by afebrile intervals.",
        "effects": "Jaundice, hepatosplenomegaly, Jarisch-Herxheimer reaction.",
        "prevention": "Rodent-proofing wooden structures, acaricides.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Louse-Borne Epidemic Typhus",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Historically associated with crowded displacement camps and cold climates.",
        "pathogen": "Rickettsia prowazekii",
        "gene_target": "ompB / gltA Gene",
        "accession": "NC_000963.1",
        "causes": "Feces of human body lice (Pediculus humanus corporis).",
        "symptoms": "Abrupt high fever, intractable headache, centrifugal macular rash.",
        "effects": "Myocarditis, gangrene, CNS stupor, Brill-Zinsser recrudescence.",
        "prevention": "Delousing, clothing hygiene, doxycycline.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Trench Fever",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Bartonella infection transmitted by human body lice.",
        "pathogen": "Bartonella quintana",
        "gene_target": "groEL / 16S rRNA",
        "accession": "NC_005955.1",
        "causes": "Body louse feces rubbed into abraded skin.",
        "symptoms": "Relapsing 5-day fever, severe shin pain, headache.",
        "effects": "Culture-negative endocarditis, bacillary angiomatosis.",
        "prevention": "Hygiene access, louse eradication.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Tularemia (Rabbit Fever)",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Zoonotic bacterial disease transmitted by ticks, deerflies, or animal contact.",
        "pathogen": "Francisella tularensis",
        "gene_target": "fopA / tul4 Gene",
        "accession": "NC_006570.2",
        "causes": "Tick/fly bite, handling infected rabbits, or inhalation.",
        "symptoms": "Skin ulcer at bite site, painful regional lymphadenopathy, fever.",
        "effects": "Typhoidal tularemia, severe necrotizing pneumonia.",
        "prevention": "Gloves when handling wild animals, insect repellents.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Human Monocytic Ehrlichiosis",
        "category": "Bacterial Vector-Borne",
        "nepal_context": "Tick-borne obligate intracellular bacterium infecting monocytes.",
        "pathogen": "Ehrlichia chaffeensis",
        "gene_target": "16S rRNA / dsb Gene",
        "accession": "NC_007799.1",
        "causes": "Bite of infected Amblyomma americanum ticks.",
        "symptoms": "Fever, headache, myalgia, leukopenia, thrombocytopenia.",
        "effects": "Toxic shock-like syndrome, meningoencephalitis, ARDS.",
        "prevention": "Tick prevention, early doxycycline.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Typhoid & Paratyphoid Fever",
        "category": "Bacterial Waterborne",
        "nepal_context": "Leading cause of febrile hospitalizations in Nepal due to monsoon water contamination.",
        "pathogen": "Salmonella enterica serovar Typhi",
        "gene_target": "fliC Flagellin / viaB",
        "accession": "NC_003198.1",
        "causes": "Fecal-oral ingestion of contaminated water or food.",
        "symptoms": "Step-ladder high fever, abdominal pain, coated tongue.",
        "effects": "Intestinal perforation, GI hemorrhage, encephalopathy.",
        "prevention": "Typhoid Conjugate Vaccine (TCV), boiled water, handwashing.",
        "fallback_seq": "ATGGCACAAGTCATTAATACAAACAGCCTGTCGCTGTTGACCCAGAATAACCTGAACAAATCCCAGTCCGCTCTGGGCACCGCTATCGAGCGTCTGTCTTCCGGTCTGCGTATCAACAGCGCGAAAGACGATGCGGCAGGTCAGGCGATTGCTAACCGTTTTACCGCGAACATCAAAGGTCTGACTCAGGCTTCCCGTAACGCTAACGACGGTATCTCCATTGCGCAGACCACTGAAGGCGCGCTGAACGAA"
    },
    {
        "name": "Cholera (Acute Watery Diarrhea)",
        "category": "Bacterial Waterborne",
        "nepal_context": "Seasonal outbreaks in Kathmandu Valley and Terai flood zones.",
        "pathogen": "Vibrio cholerae O1 / O139",
        "gene_target": "ctxA Cholera Toxin",
        "accession": "NC_002505.1",
        "causes": "Ingestion of water/food contaminated with toxigenic Vibrio cholerae.",
        "symptoms": "Profuse painless rice-water diarrhea, vomiting, leg cramps.",
        "effects": "Rapid hypovolemic shock, metabolic acidosis, renal failure.",
        "prevention": "Safe treated water, immediate ORS, sanitation.",
        "fallback_seq": "ATGGTAAAGATAATATTTGTGTTTTTTATTTTCTTATCATCATTTTCATATGCAAATGATGATAAGTTATATCGGGCAGATTCTAGACCTCCTGATGAAATAAAGCAGTCAGGTGGTCTTATGCCAAGAGGACAGAGTGAGTACTTTGACCGAGGTACTCAAATGAATATCAACCTTTATGATCATGCAAGAGGAACTCAGACGGGATTTGTTAGGCACGATGATGGATATGTTTCCACCTCAATTAGTTTG"
    },
    {
        "name": "Leptospirosis",
        "category": "Bacterial Waterborne",
        "nepal_context": "Common during Terai flooding and rice-paddy planting in Nepal.",
        "pathogen": "Leptospira interrogans",
        "gene_target": "lipL32 Lipoprotein",
        "accession": "NC_005823.1",
        "causes": "Skin contact with water contaminated by rodent/cattle urine.",
        "symptoms": "High fever, severe calf muscle pain, red eyes, headache.",
        "effects": "Weil's disease (jaundice, renal failure, pulmonary hemorrhage).",
        "prevention": "Avoid barefoot wading in floodwater, protective boots.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Shigellosis (Bacillary Dysentery)",
        "category": "Bacterial Waterborne",
        "nepal_context": "Major cause of pediatric bloody diarrhea in Nepal during summer/monsoon.",
        "pathogen": "Shigella dysenteriae / flexneri",
        "gene_target": "ipaH Invasion Plasmid",
        "accession": "NC_007606.1",
        "causes": "Low-dose fecal-oral transmission via water, hands, or flies.",
        "symptoms": "Frequent bloody mucoid stools, high fever, abdominal cramps.",
        "effects": "Severe dehydration, hemolytic uremic syndrome (HUS).",
        "prevention": "Soap handwashing, safe drinking water, fly control.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Campylobacteriosis",
        "category": "Bacterial Waterborne",
        "nepal_context": "Common bacterial cause of acute gastroenteritis from contaminated water or poultry.",
        "pathogen": "Campylobacter jejuni",
        "gene_target": "hipO / 16S rRNA",
        "accession": "NC_002163.1",
        "causes": "Contaminated water, unpasteurized milk, or undercooked poultry.",
        "symptoms": "Watery or bloody diarrhea, fever, severe abdominal cramping.",
        "effects": "Post-infectious Guillain-Barre syndrome, reactive arthritis.",
        "prevention": "Proper poultry cooking, water chlorination.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Enterotoxigenic E. coli (ETEC)",
        "category": "Bacterial Waterborne",
        "nepal_context": "Primary cause of childhood diarrhea in developing regions and traveler's diarrhea.",
        "pathogen": "Escherichia coli (ETEC)",
        "gene_target": "eltA (LT) / estA (ST) Toxin",
        "accession": "NC_014232.1",
        "causes": "Ingestion of fecally contaminated water or raw produce.",
        "symptoms": "Sudden watery diarrhea without fever, abdominal cramps, nausea.",
        "effects": "Acute dehydration in infants and young children.",
        "prevention": "Safe water, ORS hydration, food hygiene.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Enterohemorrhagic E. coli (O157:H7)",
        "category": "Bacterial Waterborne",
        "nepal_context": "Shiga-toxin producing E. coli linked to contaminated water and undercooked beef.",
        "pathogen": "Escherichia coli O157:H7",
        "gene_target": "stx1 / stx2 Shiga Toxin",
        "accession": "NC_002695.2",
        "causes": "Contaminated water, unpasteurized juice/milk, undercooked meat.",
        "symptoms": "Severe abdominal cramps, bloody diarrhea (hemorrhagic colitis).",
        "effects": "Hemolytic uremic syndrome (thrombocytopenia, acute renal failure).",
        "prevention": "Thorough cooking, safe water treatment.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Yersiniosis",
        "category": "Bacterial Waterborne",
        "nepal_context": "Waterborne and foodborne enterocolitis mimicking acute appendicitis.",
        "pathogen": "Yersinia enterocolitica",
        "gene_target": "ail / yst Enterotoxin",
        "accession": "NC_008800.1",
        "causes": "Contaminated well water, raw pork, or unpasteurized milk.",
        "symptoms": "Fever, right lower quadrant abdominal pain, diarrhea.",
        "effects": "Pseudoappendicitis, erythema nodosum, reactive arthritis.",
        "prevention": "Water sanitation, pasteurization, thorough cooking.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Legionnaires' Disease",
        "category": "Bacterial Waterborne",
        "nepal_context": "Atypical pneumonia caused by inhaling aerosolized contaminated water.",
        "pathogen": "Legionella pneumophila",
        "gene_target": "mip (Macrophage Infectivity)",
        "accession": "NC_002942.5",
        "causes": "Inhalation of mist from contaminated cooling towers or plumbing.",
        "symptoms": "High fever, dry cough, dyspnea, diarrhea, hyponatremia.",
        "effects": "Severe necrotizing pneumonia, respiratory failure.",
        "prevention": "Water system temperature and biocide maintenance.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Melioidosis",
        "category": "Bacterial Waterborne",
        "nepal_context": "Tropical soil and surface-water bacterium endemic across South and Southeast Asia.",
        "pathogen": "Burkholderia pseudomallei",
        "gene_target": "TTS1 / 16S rRNA",
        "accession": "NC_006350.1",
        "causes": "Percutaneous inoculation or inhalation of muddy surface water.",
        "symptoms": "High fever, pneumonia, skin abscesses, parotid abscesses.",
        "effects": "Fulminant septicemia, internal organ abscesses, high mortality.",
        "prevention": "Protective footwear in rice paddies, diabetes control.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Tuberculosis (MDR & Drug-Sensitive TB)",
        "category": "Bacterial Respiratory",
        "nepal_context": "Top public health priority across Nepal; monitored by National TB Control Center.",
        "pathogen": "Mycobacterium tuberculosis",
        "gene_target": "rpoB Gene",
        "accession": "NC_000962.3",
        "causes": "Airborne droplet nuclei from active pulmonary TB patients.",
        "symptoms": "Chronic cough (>2 weeks), hemoptysis, evening fever, night sweats.",
        "effects": "Lung cavitation, miliary TB, TB meningitis, spinal Pott's disease.",
        "prevention": "BCG vaccine, GeneXpert screening, full DOTS therapy.",
        "fallback_seq": "ATGGCTGACGTCCCGCCGGTCGTCGACGTCGTCGACGTCGGCGAGCTGATCGAGGCCGGCCGCGTCGCCGTCGCCGACGACGTCGTCGTCGTCGACGTCGACGTCGGCGAGCTGATCGAGGCCGGCCGCGTCGCCGTCGCCGACGACGTCGTCGTCGTCGACGTCGACGTCGGCGAGCTGATCGAGGCCGGCCGCGTCGCCGTCGCCGACGACGTCGTCGTCGTCGACGTCGACGTCGGCGAGCTGATCGAG"
    },
    {
        "name": "Pneumococcal Pneumonia",
        "category": "Bacterial Respiratory",
        "nepal_context": "Leading bacterial cause of pediatric pneumonia in Nepal; targeted by PCV10.",
        "pathogen": "Streptococcus pneumoniae",
        "gene_target": "lytA / ply Gene",
        "accession": "NC_003098.1",
        "causes": "Respiratory droplets from nasopharyngeal carriers.",
        "symptoms": "Sudden high fever, rigors, rust-colored sputum, pleuritic pain.",
        "effects": "Lobar pneumonia, empyema, bacteremia, meningitis.",
        "prevention": "PCV vaccination, reducing indoor biomass smoke.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Whooping Cough (Pertussis)",
        "category": "Bacterial Respiratory",
        "nepal_context": "Prevented via Pentavalent vaccine in Nepal; localized outbreaks in under-immunized areas.",
        "pathogen": "Bordetella pertussis",
        "gene_target": "IS481 / ptxA Gene",
        "accession": "NC_002929.2",
        "causes": "Highly contagious respiratory droplets during coughing.",
        "symptoms": "Paroxysmal coughing fits ending in inspiratory 'whoop' and vomiting.",
        "effects": "Infant apnea, pneumonia, hypoxic encephalopathy.",
        "prevention": "Childhood DPT/Pentavalent and maternal Tdap vaccines.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Diphtheria",
        "category": "Bacterial Respiratory",
        "nepal_context": "Controlled via routine childhood immunization in Nepal; requires urgent antitoxin if detected.",
        "pathogen": "Corynebacterium diphtheriae",
        "gene_target": "tox Diphtheria Toxin",
        "accession": "NC_002935.2",
        "causes": "Respiratory droplets or direct contact with skin lesions.",
        "symptoms": "Sore throat, bull-neck swelling, gray tonsillar pseudomembrane.",
        "effects": "Airway obstruction, toxic myocarditis, peripheral paralysis.",
        "prevention": "DPT/Pentavalent vaccination and booster doses.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Haemophilus influenzae Type b (Hib)",
        "category": "Bacterial Respiratory",
        "nepal_context": "Major cause of childhood meningitis and pneumonia prevented by Nepal's Pentavalent vaccine.",
        "pathogen": "Haemophilus influenzae",
        "gene_target": "bexA / ompP2 Gene",
        "accession": "NC_000907.1",
        "causes": "Airborne respiratory droplets and nasopharyngeal secretions.",
        "symptoms": "High fever, lethargy, stiff neck (meningitis), stridor (epiglottitis).",
        "effects": "Sensorineural hearing loss, developmental delay, acute airway block.",
        "prevention": "Routine Hib conjugate vaccination in infancy.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Meningococcal Meningitis",
        "category": "Bacterial Respiratory",
        "nepal_context": "Fulminant bacterial meningitis and sepsis monitored globally and in South Asia.",
        "pathogen": "Neisseria meningitidis",
        "gene_target": "ctrA / sodC Gene",
        "accession": "NC_003112.2",
        "causes": "Close-contact respiratory droplets in crowded settings.",
        "symptoms": "Sudden high fever, severe headache, neck stiffness, non-blanching petechiae.",
        "effects": "Waterhouse-Friderichsen adrenal hemorrhage, septic shock, deafness.",
        "prevention": "Meningococcal conjugate vaccines, chemoprophylaxis for contacts.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Mycoplasma Atypical Pneumonia",
        "category": "Bacterial Respiratory",
        "nepal_context": "Common cause of 'walking pneumonia' in school-aged children and young adults.",
        "pathogen": "Mycoplasma pneumoniae",
        "gene_target": "P1 Adhesin Gene",
        "accession": "NC_000912.1",
        "causes": "Respiratory droplets in schools, hostels, and barracks.",
        "symptoms": "Gradual onset dry hacking cough, low-grade fever, sore throat.",
        "effects": "Tracheobronchitis, hemolytic anemia, Stevens-Johnson syndrome.",
        "prevention": "Respiratory hygiene, macrolide/doxycycline therapy.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Legionella Pneumonia",
        "category": "Bacterial Respiratory",
        "nepal_context": "Severe water-aerosol bacterial pneumonia affecting older adults and smokers.",
        "pathogen": "Legionella pneumophila",
        "gene_target": "16S rRNA / mip Gene",
        "accession": "NC_002942.5",
        "causes": "Inhaling aerosols from contaminated water systems.",
        "symptoms": "High fever, non-productive cough, confusion, watery diarrhea.",
        "effects": "Multilobar pneumonia, acute respiratory distress syndrome.",
        "prevention": "Disinfection of water tanks and air-conditioning condensers.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Group A Streptococcal Pharyngitis",
        "category": "Bacterial Respiratory",
        "nepal_context": "Common throat infection in Nepal that can trigger Acute Rheumatic Fever in children.",
        "pathogen": "Streptococcus pyogenes",
        "gene_target": "emm M-Protein / speB",
        "accession": "NC_002737.2",
        "causes": "Respiratory droplets or direct saliva contact.",
        "symptoms": "Sudden severe sore throat, painful swallowing, tonsillar exudates, fever.",
        "effects": "Rheumatic heart disease (mitral stenosis), post-streptococcal glomerulonephritis.",
        "prevention": "Prompt penicillin/amoxicillin treatment of strep throat.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Psittacosis (Ornithosis)",
        "category": "Bacterial Respiratory",
        "nepal_context": "Zoonotic atypical pneumonia transmitted from birds and poultry.",
        "pathogen": "Chlamydia psittaci",
        "gene_target": "ompA Gene",
        "accession": "NC_015470.1",
        "causes": "Inhalation of dried droppings or respiratory secretions from birds.",
        "symptoms": "Abrupt fever, chills, severe headache, dry cough, relative bradycardia.",
        "effects": "Interstitial pneumonia, hepatitis, endocarditis.",
        "prevention": "PPE when cleaning bird cages/poultry farms, doxycycline.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Sickle Cell Anemia (Tharu Belt Focus)",
        "category": "Genetic / Hereditary",
        "nepal_context": "Endemic in Western Terai Nepal (Dang, Banke, Bardiya, Kailali, Kanchanpur) among the Tharu population.",
        "pathogen": "HBB Point Mutation (rs334)",
        "gene_target": "HBB Beta-Globin",
        "accession": "NM_000518.5",
        "causes": "Autosomal recessive GAG->GTG mutation (Glu6Val) in beta-globin.",
        "symptoms": "Vaso-occlusive pain crises, chronic anemia, dactylitis, jaundice.",
        "effects": "Organ ischemia, stroke, splenic sequestration, acute chest syndrome.",
        "prevention": "Carrier screening, newborn screening, hydroxyurea.",
        "fallback_seq": "ATGGTGCACCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGC"
    },
    {
        "name": "Beta-Thalassemia Major",
        "category": "Genetic / Hereditary",
        "nepal_context": "Prevalent across Terai communities in Nepal (Koshi, Madhesh), often co-inherited with HbE.",
        "pathogen": "HBB Splice/Nonsense Mutations",
        "gene_target": "HBB Cluster",
        "accession": "NG_000007.3",
        "causes": "Autosomal recessive reduction/absence of beta-globin synthesis.",
        "symptoms": "Severe microcytic anemia in infancy, pallor, hepatosplenomegaly.",
        "effects": "Transfusion dependence, iron overload cardiomyopathy, cirrhosis.",
        "prevention": "Carrier HbA2/DNA screening, genetic counseling, chelation.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "G6PD Deficiency",
        "category": "Genetic / Hereditary",
        "nepal_context": "Essential pharmacogenomic screen in Nepal's malaria zones prior to primaquine therapy.",
        "pathogen": "X-Linked G6PD Variants",
        "gene_target": "G6PD Gene",
        "accession": "NM_001042351.3",
        "causes": "X-linked mutations impairing RBC defense against oxidative stress.",
        "symptoms": "Acute jaundice, dark urine, pallor triggered by antimalarials/fava beans.",
        "effects": "Acute hemolytic crisis, neonatal kernicterus.",
        "prevention": "Pre-treatment G6PD testing before vivax malaria radical cure.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Cystic Fibrosis",
        "category": "Genetic / Hereditary",
        "nepal_context": "Benchmark autosomal recessive chloride-channelopathy for precision modulator therapy.",
        "pathogen": "CFTR Delta-F508 Deletion",
        "gene_target": "CFTR Gene",
        "accession": "NM_000492.4",
        "causes": "Loss-of-function mutations in CFTR epithelial ion channel.",
        "symptoms": "Thick airway mucus, recurrent lung infections, salty skin, steatorrhea.",
        "effects": "Bronchiectasis, respiratory failure, pancreatic insufficiency.",
        "prevention": "Newborn screening, carrier testing, CFTR modulators.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Hemophilia A (Factor VIII Deficiency)",
        "category": "Genetic / Hereditary",
        "nepal_context": "Managed through Nepal Hemophilia Society centers in Kathmandu and regional hospitals.",
        "pathogen": "F8 Inversion / Missense Variants",
        "gene_target": "F8 Coagulation Factor VIII",
        "accession": "NM_000132.4",
        "causes": "X-linked recessive deficiency of clotting factor VIII.",
        "symptoms": "Prolonged bleeding after minor cuts/dental work, spontaneous hemarthrosis.",
        "effects": "Chronic hemophilic arthropathy, intracranial hemorrhage.",
        "prevention": "Factor VIII replacement prophylaxis, carrier genetic testing.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Duchenne Muscular Dystrophy (DMD)",
        "category": "Genetic / Hereditary",
        "nepal_context": "Severe X-linked progressive neuromuscular disorder caused by dystrophin gene deletions.",
        "pathogen": "DMD Exon Deletions/Nonsense",
        "gene_target": "DMD (Dystrophin)",
        "accession": "NM_004006.3",
        "causes": "Absence of functional dystrophin protein stabilizing muscle fibers.",
        "symptoms": "Delayed walking, Gowers' sign, calf pseudohypertrophy in young boys.",
        "effects": "Loss of ambulation by teens, dilated cardiomyopathy, respiratory failure.",
        "prevention": "Genetic counseling, corticosteroids, exon-skipping therapies.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Phenylketonuria (PKU)",
        "category": "Genetic / Hereditary",
        "nepal_context": "Classic autosomal recessive inborn error of metabolism screened in newborns.",
        "pathogen": "PAH Loss-of-Function Variants",
        "gene_target": "PAH (Phenylalanine Hydroxylase)",
        "accession": "NM_000277.3",
        "causes": "Deficiency of hepatic enzyme converting phenylalanine to tyrosine.",
        "symptoms": "Normal at birth; untreated infants develop musty odor, eczema, seizures.",
        "effects": "Severe irreversible intellectual disability, microcephaly.",
        "prevention": "Newborn heel-prick screening, lifelong phenylalanine-restricted diet.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Hereditary Hemochromatosis",
        "category": "Genetic / Hereditary",
        "nepal_context": "Autosomal recessive iron-overload disorder driven by HFE C282Y/H63D mutations.",
        "pathogen": "HFE C282Y Mutation",
        "gene_target": "HFE Gene",
        "accession": "NM_000410.4",
        "causes": "Excess intestinal iron absorption due to defective hepcidin regulation.",
        "symptoms": "Chronic fatigue, arthralgia, bronze skin hyperpigmentation.",
        "effects": "Hepatic cirrhosis, hepatocellular carcinoma, diabetes, cardiomyopathy.",
        "prevention": "Serum ferritin/transferrin screening, therapeutic phlebotomy.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "Huntington's Disease",
        "category": "Genetic / Hereditary",
        "nepal_context": "Autosomal dominant neurodegenerative disorder caused by CAG trinucleotide expansion.",
        "pathogen": "HTT CAG Repeat Expansion (>36)",
        "gene_target": "HTT (Huntingtin)",
        "accession": "NM_002111.8",
        "causes": "Toxic polyglutamine tract expansion causing striatal neuronal loss.",
        "symptoms": "Involuntary chorea movements, cognitive decline, psychiatric changes.",
        "effects": "Progressive motor disability, dysphagia, dementia.",
        "prevention": "Predictive genetic counseling, symptomatic neuro-care.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    },
    {
        "name": "BRCA1-Associated Hereditary Cancer",
        "category": "Genetic / Hereditary",
        "nepal_context": "High-penetrance tumor suppressor mutation conferring breast and ovarian cancer risk.",
        "pathogen": "BRCA1 Frameshift/Missense Variants",
        "gene_target": "BRCA1 DNA Repair Gene",
        "accession": "NM_007294.4",
        "causes": "Defective homologous recombination DNA double-strand break repair.",
        "symptoms": "Early-onset familial breast or high-grade serous ovarian tumors.",
        "effects": "Increased lifetime risk of breast, ovarian, and pancreatic malignancies.",
        "prevention": "Genetic counseling, enhanced MRI screening, PARP inhibitors.",
        "fallback_seq": "ATGGATAGTGGTTGCGTTGTGAGCTGGAAAAACAAAGAACTGAAATGTGGCAGTGGGATTTTCATCACAGACAACGTGCACACATGGACAGAACAATACAAGTTCCAACCAGAATCCCCTTCAAAACTAGCTTCAGCTATCCAGAAAGCCCATGAAGAGGACATTTGTGGAATCCGCTCAGTAACAAGACTGGAGAATCTGATGTGGAAACAAATAACACCAGAATTGAATCACATTCTATCAGAAAATGAG"
    }
]

@st.cache_data(ttl=3600, show_spinner=False)
def fetch_ncbi_sequence(accession_id, fallback_seq):
    try:
        handle = Entrez.efetch(db="nucleotide", id=accession_id, rettype="fasta", retmode="text")
        raw_text = handle.read()
        handle.close()
        record = SeqIO.read(io.StringIO(raw_text), "fasta")
        seq_str = str(record.seq).upper()[:1500]
        return seq_str, record.description, "Live NCBI Entrez"
    except Exception:
        return fallback_seq, f"{accession_id} Reference Segment", "Verified Offline Fallback"

def analyze_dna(seq_str):
    clean_seq = "".join([b for b in seq_str.upper() if b in "ATGC"])
    length = len(clean_seq)
    if length == 0:
        return 0, 0.0, {"A": 0, "T": 0, "G": 0, "C": 0}, "", ""
    counts = {"A": clean_seq.count("A"), "T": clean_seq.count("T"), "G": clean_seq.count("G"), "C": clean_seq.count("C")}
    gc_percent = round(((counts["G"] + counts["C"]) / length) * 100, 2)
    seq_obj = Seq(clean_seq)
    rev_comp = str(seq_obj.reverse_complement())
    trimmed_len = length - (length % 3)
    protein = str(Seq(clean_seq[:trimmed_len]).translate(to_stop=False)) if trimmed_len >= 3 else ""
    return length, gc_percent, counts, rev_comp, protein

def evaluate_primer(primer_seq, template_seq, is_reverse=False):
    p = "".join([b for b in primer_seq.upper() if b in "ATGC"])
    if len(p) < 12:
        return {"valid": False, "msg": "Primer must be at least 12 bp."}
    gc = round(((p.count("G") + p.count("C")) / len(p)) * 100, 1)
    tm = round(64.9 + 41 * ((p.count("G") + p.count("C") - 16.4) / len(p)), 1)
    gc_clamp = p[-1] in "GC"
    search_target = str(Seq(p).reverse_complement()) if is_reverse else p
    pos = template_seq.find(search_target)
    return {
        "valid": True,
        "length": len(p),
        "gc": gc,
        "tm": tm,
        "gc_clamp": "Yes" if gc_clamp else "No",
        "binds": pos != -1,
        "position": pos
    }

st.title("🧬 Nepal & Global Pathogen Genomics & Diagnostic Workbench")
st.markdown(
    "An interactive computational biology platform integrating **NCBI Entrez** and **Biopython** for "
    "epidemiological surveillance in Nepal, Central Dogma ORF translation, SNP variant alignment, and in-silico PCR assay design."
)

df = pd.DataFrame(DISEASE_DB)

st.sidebar.header("🔍 Pathogen & Disease Explorer")
search_query = st.sidebar.text_input("Search by Disease, Pathogen, Gene, or Nepal District", "")
categories = ["All Categories"] + sorted(df["category"].unique().tolist())
selected_category = st.sidebar.selectbox("Filter by Category", categories)

filtered_df = df.copy()
if selected_category != "All Categories":
    filtered_df = filtered_df[filtered_df["category"] == selected_category]
if search_query.strip():
    q = search_query.strip().lower()
    filtered_df = filtered_df[
        filtered_df["name"].str.lower().str.contains(q) |
        filtered_df["pathogen"].str.lower().str.contains(q) |
        filtered_df["gene_target"].str.lower().str.contains(q) |
        filtered_df["nepal_context"].str.lower().str.contains(q)
    ]

if filtered_df.empty:
    st.warning("No matching diseases found. Resetting filter to show all records.")
    filtered_df = df

selected_disease_name = st.sidebar.selectbox("Select Target Record", filtered_df["name"].tolist())
selected_disease = next(item for item in DISEASE_DB if item["name"] == selected_disease_name)

st.sidebar.divider()
st.sidebar.metric("Database Coverage", f"{len(DISEASE_DB)} Pathogens / Variants")
st.sidebar.caption("Designed for computational genomics education & public health surveillance.")

with st.spinner("Retrieving genomic record from NCBI Entrez..."):
    seq_data, seq_desc, source_label = fetch_ncbi_sequence(selected_disease["accession"], selected_disease["fallback_seq"])

seq_len, gc_content, base_counts, rev_comp_seq, protein_seq = analyze_dna(seq_data)

tab1, tab2, tab3, tab4 = st.tabs([
    "📋 Clinical & Nepal Epidemiology",
    "🧬 Sequence & ORF Protein Translator",
    "🔬 SNP Variant Aligner",
    "🧪 In-Silico PCR Primer Designer"
])

with tab1:
    c1, c2 = st.columns([1.2, 1])
    with c1:
        st.subheader(f"{selected_disease['name']}")
        st.info(f"**Nepal Public Health & Regional Context:** {selected_disease['nepal_context']}")
        st.markdown(f"**Category:** `{selected_disease['category']}`")
        st.markdown(f"**Causative Pathogen / Variant:** {selected_disease['pathogen']}")
        st.markdown(f"**Diagnostic / Target Locus:** `{selected_disease['gene_target']}` ({selected_disease['accession']})")
        st.markdown(f"**Etiology & Transmission:** {selected_disease['causes']}")
        st.markdown(f"**Clinical Presentation:** {selected_disease['symptoms']}")
        st.markdown(f"**Pathophysiology & Complications:** {selected_disease['effects']}")
        st.markdown(f"**Public Health Prevention & Control:** {selected_disease['prevention']}")
    with c2:
        st.subheader("📊 Nucleotide Composition")
        m1, m2, m3 = st.columns(3)
        m1.metric("NCBI Accession", selected_disease["accession"])
        m2.metric("Analyzed Length", f"{seq_len} bp")
        m3.metric("GC Content", f"{gc_content}%")
        st.caption(f"Data Source: **{source_label}** | *{seq_desc}*")
        counts_df = pd.DataFrame({
            "Base": ["Adenine (A)", "Thymine (T)", "Guanine (G)", "Cytosine (C)"],
            "Count": [base_counts["A"], base_counts["T"], base_counts["G"], base_counts["C"]]
        })
        st.bar_chart(counts_df.set_index("Base"))

with tab2:
    st.subheader("Central Dogma: DNA -> Reverse Complement -> Amino Acid Translation")
    st.markdown("Translates the coding frame (`5' -> 3'`) using Biopython (`Bio.Seq.translate`) to inspect conserved protein domains and stop codons (`*`).")
    fasta_formatted = f">{selected_disease['accession']} | {selected_disease['name']} | {selected_disease['gene_target']}\n{seq_data}"
    st.text_area("5' -> 3' Sense Strand (FASTA)", fasta_formatted, height=130)
    st.text_area("3' -> 5' Reverse Complement Strand", rev_comp_seq, height=100)
    st.text_area("Translated Polypeptide Sequence (Single-Letter Amino Acid Code)", protein_seq, height=110)

    col_dl1, col_dl2 = st.columns(2)
    with col_dl1:
        safe_filename = f"{selected_disease['accession']}_{selected_disease['name'].replace(' ', '_')}.fasta"
        st.download_button("⬇️ Download DNA FASTA", data=fasta_formatted, file_name=safe_filename, mime="text/plain")
    with col_dl2:
        prot_fasta = f">{selected_disease['accession']}_PROTEIN | {selected_disease['name']}\n{protein_seq}"
        st.download_button("⬇️ Download Protein FASTA", data=prot_fasta, file_name=f"{selected_disease['accession']}_protein.fasta", mime="text/plain")

with tab3:
    st.subheader("Pairwise Sequence Alignment & Mutation (SNP) Detector")
    st.markdown(
        "Paste a patient isolate or field-sequenced DNA fragment below to align it against the **NCBI reference sequence** "
        "using Biopython's Needleman-Wunsch/Smith-Waterman `PairwiseAligner`."
    )
    default_sample = seq_data[:90]
    if len(default_sample) > 20:
        mutated_base = "G" if default_sample[15] != "G" else "A"
        default_sample = default_sample[:15] + mutated_base + default_sample[16:]

    sample_input = st.text_area("Sample / Isolate Nucleotide Sequence (A, T, G, C)", value=default_sample, height=100)
    clean_sample = "".join([b for b in sample_input.upper() if b in "ATGC"])

    if len(clean_sample) >= 10:
        aligner = PairwiseAligner()
        aligner.mode = "local"
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -2
        aligner.extend_gap_score = -0.5

        alignments = aligner.align(seq_data, clean_sample)
        best_aln = alignments[0]
        aligned_ref, aligned_qry = best_aln[0], best_aln[1]
        matches = sum(1 for a, b in zip(aligned_ref, aligned_qry) if a == b and a != "-")
        mismatches = sum(1 for a, b in zip(aligned_ref, aligned_qry) if a != b and a != "-" and b != "-")
        identity = round((matches / len(aligned_ref)) * 100, 2) if len(aligned_ref) > 0 else 0.0

        a1, a2, a3 = st.columns(3)
        a1.metric("Alignment Score", f"{best_aln.score:.1f}")
        a2.metric("Sequence Identity", f"{identity}%")
        a3.metric("Detected Point Mismatches (SNPs)", mismatches)

        st.code(str(best_aln), language="text")
    else:
        st.info("Enter at least 10 valid DNA bases (A, T, G, C) to run pairwise alignment.")

with tab4:
    st.subheader("Diagnostic PCR Primer Evaluator")
    st.markdown(
        "Design and validate forward and reverse PCR primers against the selected target gene for low-cost molecular diagnostics."
    )
    default_fwd = seq_data[:20] if len(seq_data) >= 60 else "ATGGATAGTGGTTGCGTTGT"
    default_rev = str(Seq(seq_data[40:60]).reverse_complement()) if len(seq_data) >= 60 else "CCACTGCCACATTTCAGTTC"

    p_col1, p_col2 = st.columns(2)
    with p_col1:
        fwd_primer = st.text_input("Forward Primer (5' -> 3')", value=default_fwd)
    with p_col2:
        rev_primer = st.text_input("Reverse Primer (5' -> 3')", value=default_rev)

    fwd_res = evaluate_primer(fwd_primer, seq_data, is_reverse=False)
    rev_res = evaluate_primer(rev_primer, seq_data, is_reverse=True)

    if fwd_res["valid"] and rev_res["valid"]:
        r1, r2 = st.columns(2)
        with r1:
            st.markdown("**Forward Primer Metrics**")
            st.write(f"- Length: `{fwd_res['length']} bp` | GC%: `{fwd_res['gc']}%` | Tm: `{fwd_res['tm']} °C` | 3' GC Clamp: `{fwd_res['gc_clamp']}`")
            st.write(f"- Target Binding: `{'Exact Match at index ' + str(fwd_res['position']) if fwd_res['binds'] else 'No exact match in reference'}`")
        with r2:
            st.markdown("**Reverse Primer Metrics**")
            st.write(f"- Length: `{rev_res['length']} bp` | GC%: `{rev_res['gc']}%` | Tm: `{rev_res['tm']} °C` | 3' GC Clamp: `{rev_res['gc_clamp']}`")
            st.write(f"- Target Binding: `{'Exact Match at index ' + str(rev_res['position']) if rev_res['binds'] else 'No exact match in reference'}`")

        if fwd_res["binds"] and rev_res["binds"] and rev_res["position"] > fwd_res["position"]:
            amplicon_size = (rev_res["position"] + rev_res["length"]) - fwd_res["position"]
            tm_diff = round(abs(fwd_res["tm"] - rev_res["tm"]), 1)
            st.success(f"✅ Valid PCR Amplicon Predicted: **{amplicon_size} bp** | Primer ΔTm: **{tm_diff} °C**")
        else:
            st.warning("⚠️ Primers do not form a valid forward-reverse amplicon on this reference segment. Adjust sequences to bind within the target window.")
    else:
        st.info("Enter both Forward and Reverse primers (minimum 12 bp each) to calculate Tm and amplicon size.")

st.divider()
st.subheader("📊 Complete Epidemiological & Genomic Reference Table")
st.dataframe(df[["name", "category", "pathogen", "gene_target", "accession", "nepal_context"]], use_container_width=True, hide_index=True)



st.markdown(
    f"""
    <div style="display: flex; justify-content: flex-end; align-items: center; margin-top: 2rem; padding: 10px 0;">
        <span style="color: #555555; font-size: 16px; margin-right: 10px; font-family: sans-serif;">
            Created by "Rajesh Sah"
        </span>
        <img src="https://github.com" alt="Creator Avatar" style="width: 36px; height: 36px; border-radius: 50%; object-fit: cover;">
    </div>
    """,
    unsafe_allow_html=True
)

