🧬 Nepal & Global Pathogen Genomics & Diagnostic Workbench
![Streamlit App](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)
![Python](https://img.shields.io/badge/Python-3.10%2B-blue)
![Biopython](https://img.shields.io/badge/Bioinformatics-Biopython%20%26%20NCBI%20Entrez-green)
📌 Problem Statement & Motivation
Low- and middle-income regions—including Nepal's Terai plains, mid-hills, and urban valleys—face recurring seasonal outbreaks of vector-borne and waterborne diseases (such as Dengue, Japanese Encephalitis, Scrub Typhus, Kala-azar, Typhoid, and Cholera) alongside endemic hereditary hemoglobinopathies (such as Sickle Cell Anemia and Beta-Thalassemia in the Western Terai Tharu belt). While global genomic repositories like NCBI GenBank host reference sequences for these pathogens and genes, students, clinicians, and local researchers often lack accessible, zero-setup tools to connect regional epidemiological context with hands-on sequence analysis.
This web application bridges that gap by combining 61 curated epidemiological profiles with real-time NCBI Entrez API retrieval and Biopython analytical workflows.
---
🚀 Key Computational Biology Features
Live NCBI Entrez Genomic Retrieval & Caching: Fetches reference nucleotide sequences directly from NCBI GenBank via `Bio.Entrez` with automated offline fallback resilience.
Central Dogma & Open Reading Frame (ORF) Translator: Computes reverse complements and translates coding nucleotide sequences into single-letter amino acid polypeptides (`Bio.Seq.translate`) with downloadable DNA and Protein FASTA files.
Pairwise SNP & Variant Sequence Aligner: Implements local sequence alignment (`Bio.Align.PairwiseAligner`) to compare user-input patient or field-isolate DNA sequences against NCBI references, quantifying alignment scores, percent identity, and point mutations (SNPs).
In-Silico Diagnostic PCR Primer Evaluator: Validates forward and reverse PCR primers against target loci by computing melting temperature ($T_m$), GC content, 3' GC-clamp stability, binding coordinates, and predicted amplicon size (bp).
Nepal Epidemiological Integration: Contextualizes 61 diseases across 6 categories (Vector-Borne Viral, Vector-Borne Parasitic, Bacterial Vector-Borne, Bacterial Waterborne, Bacterial Respiratory, and Genetic/Hereditary) with district-level public health insights for Nepal.
---
🛠️ Tech Stack
Frontend & Cloud Deployment: Streamlit (`streamlit`)
Bioinformatics Engine: Biopython (`Bio.Entrez`, `Bio.SeqIO`, `Bio.Seq`, `Bio.Align`)
Data Processing: Pandas (`pandas`)
---
💻 Local Installation & Execution
```bash
git clone https://github.com/<your-username>/disease-dna-explorer.git
cd disease-dna-explorer
pip install -r requirements.txt
streamlit run app.py
```
---
⚠️ Educational & Research Disclaimer
This tool is designed strictly for educational, academic, and bioinformatics research purposes. Reference sequences are truncated to representative diagnostic loci (up to 1,500 bp) for low-latency web performance and should not be used for clinical medical diagnosis.
