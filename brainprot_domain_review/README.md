# BrainProt — candidate domain preprocessing (review draft)

Focus: experimental human p53 peptide 1YCR chain B, residues 17–29 (ETFSDLWKLLPEN). The deposited peptide is 15–29, but 15–16 are unresolved.

## Contents
- domain_plan.csv: domain selection, canonical UniProt numbering, literature evidence and former repository range (from prior audit).
- domains/: 16 candidate PDBs from 10 canonical AlphaFold DB v6 models, original residue numbering and atom coordinates retained.
- domain_confidence.csv: mean/min pLDDT, percent >=70, original model URL and SHA256.
- per_residue_confidence.csv: C-alpha pLDDT for each selected residue.
- extract_domains.py: standard-library-only reproducible extraction; run python extract_domains.py, with internet access.

The script independently checked each full-length model against its canonical UniProt sequence and checked continuous residue coverage. All selected ranges are inclusive. No individual low-confidence residues were deleted: the selected domains preserve the original structures, including low-confidence ends. Assess low-confidence regions before mesh generation. These are candidate coordinate inputs, NOT validated binding predictions or proven stable isolated folds.

## Evidence and limitations
- MDM4: 3DAB canonical DBREF 23–111; p53 15–29 construct. https://www.rcsb.org/structure/3DAB
- HMGB1: 2LY4 DBREF maps experimental A-box residues 1–83 to canonical 2–84. TAD2 is preferred; isolated TAD1 binding was not detected. https://www.rcsb.org/structure/2LY4 ; https://pubmed.ncbi.nlm.nih.gov/23063560/
- MUL1: 6K2K DBREF 297–352; binding mainly to p53 39–57. https://www.rcsb.org/structure/6K2K
- RPA70: 1–120 domain interacts with p53 37–57. https://www.rcsb.org/structure/2B29
- S100A4 and S100B: full small EF-hand domains retained; experimental evidence for both p53 TADs, but stronger binding requires both; calcium state and dimerization matter. These single-chain models do not reproduce the native calcium-bound dimer. https://pubmed.ncbi.nlm.nih.gov/19819244/
- TAF9: experimental 1–140 construct bound p53 9–25, including our overlapping motif, not an exact minimal binding-domain boundary. https://pmc.ncbi.nlm.nih.gov/articles/PMC24728/
- TFB1: preserve original project accession P32776 from yeast (not human GTF2H1); canonical PH range 1–115, p53 TAD2 recognition. https://www.rcsb.org/structure/2GS0
- p300: TAZ2 1723–1812 mapped via 2K8F; TAZ1 and KIX use canonical UniProt annotated cores, NCBD/IBiD uses published schematic 2050–2096. The last three ranges are pilot choices, not necessarily the exact binding assay constructs. p53 15–29 binding to these domains is weak; IBiD >200 µM. https://www.rcsb.org/structure/2K8F ; https://www.uniprot.org/uniprotkb/Q09472/entry ; https://pmc.ncbi.nlm.nih.gov/articles/PMC1855428/ ; https://doi.org/10.1038/onc200971
- CBP: mouse CBP experimental constructs 340–439, 586–672, 1764–1855, 2059–2117 mapped to human Q92793 canonical sequence using matching sequence blocks. Human ranges 341–440, 587–673, 1763–1854, 2058–2116. Human NCBD range also reported explicitly elsewhere. AD1-only interaction weaker than AD2; isolated short motifs interact only weakly with KIX. https://pmc.ncbi.nlm.nih.gov/articles/PMC2672497/ ; https://pmc.ncbi.nlm.nih.gov/articles/PMC7762952/ ; https://www.uniprot.org/uniprotkb/Q92793/entry
- Both NCBD models have no residues with pLDDT >=70; DO NOT run them as reliable rigid domain inputs by default. Report as low-confidence/deferred. Other domains also have varying low confidence, check per-residue data.

Suggested first screen: experimental MDM2 positive control and MDM4, followed by TAF9 and p300/CBP TAZ2. Other domains are exploratory. Zinc-dependent domains (TAZ, RING) lack explicitly modeled zinc atoms in these AlphaFold PDBs. S100 calcium/dimer state also needs care. The 1YCR peptide is a bound conformation, not a universal conformation for all targets. MaSIF, surface preparation, docking or CNN inference were not performed here. No remote GitHub changes made.
