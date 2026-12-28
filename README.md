<p align="center">
<img src="https://capsule-render.vercel.app/api?type=rect&color=0:1A2980,100:26D0CE&height=15&section=header&width=2000"/>
</p>

# 🧬 MemVax-Py

### *An Integrative Computational Pipeline for Vaccine Antigen Candidate Prioritization Across Diverse Pathogens*
<br>
<p align="center">

<img src="https://img.shields.io/badge/Python-3.10%2B-blue?style=flat-square&logo=python"/>
<img src="https://img.shields.io/badge/Version-1.0.1-informational?style=flat-square"/>
<img src="https://img.shields.io/badge/Status-Research%20prototype-yellow?style=flat-square"/>
<img src="https://img.shields.io/badge/Domain-Bioinformatics-green?style=flat-square"/>
<img src="https://img.shields.io/badge/Framework-Streamlit-red?style=flat-square"/>
<img src="https://img.shields.io/badge/License-MIT-orange?style=flat-square"/>

</p>

---

# 📑 Table of Contents

- <a href="#project-overview">Project Overview</a>
- <a href="#results-at-a-glance">Results at a Glance</a>
- <a href="#research-question">Research Question</a>
- <a href="#supported-pathogens">Supported Pathogens</a>
- <a href="#candidate-dataset">Candidate Dataset</a>
- <a href="#objectives">Objectives</a>
- <a href="#repository-structure">Repository Structure</a>
- <a href="#installation">Installation</a>
- <a href="#requirements">Requirements</a>
- <a href="#web-app">Web App</a>
- <a href="#reproducing-the-analyses">Reproducing the Analyses</a>
- <a href="#project-workflow">Project Workflow</a>
- <a href="#module-1-antigenicity">Module 1: Antigenicity</a>
- <a href="#module-2-topology--accessibility">Module 2: Topology / Accessibility</a>
- <a href="#module-3-host-similarity">Module 3: Host Similarity</a>
- <a href="#module-4-pathogen-conservation">Module 4: Pathogen Conservation</a>
- <a href="#module-5-usable-protein-region">Module 5: Usable Protein Region</a>
- <a href="#antigen-candidacy-score">Antigen Candidacy Score</a>
- <a href="#validation-and-evaluation">Validation and Evaluation</a>
- <a href="#ablation-analysis">Ablation Analysis</a>
- <a href="#per-pathogen-evaluation">Per-Pathogen Evaluation</a>
- <a href="#iapred-training-overlap-audit">IAPred Training-Overlap Audit</a>
- <a href="#strain-databases">Strain Databases</a>
- <a href="#key-design-features">Key Design Features</a>
- <a href="#limitations">Limitations</a>
- <a href="#future-work">Future Work</a>
- <a href="#changelog">Changelog</a>
- <a href="#citation">Citation</a>
- <a href="#references">References</a>
- <a href="#license">License</a>
- <a href="#author--contact">Author & Contact</a>

---

## <a id="project-overview"></a>📖 Project Overview

MemVax-Py is a Python tool that ranks pathogen protein sequences as possible vaccine antigen candidates. It follows the idea of reverse vaccinology: start from protein sequences, score them with computational criteria, and decide which ones deserve laboratory work first.

Each protein is scored on five criteria:

1. Intrinsic antigenicity
2. Topology / accessibility
3. Host sequence similarity
4. Cross-strain pathogen conservation
5. Usable protein-region feasibility

Each criterion is rescaled to 0–25 and combined with fixed weights into an Antigen Candidacy Score (ACS) from 0 to 100.

> The ACS is a ranking aid. It is not a prediction of vaccine efficacy, protection or safety.

Alongside the tool, I ran a retrospective validation, a leave-one-module-out ablation, a per-pathogen analysis, bootstrap confidence intervals, and an audit of how much my benchmark overlaps with the training data of IApred, the antigenicity model the pipeline relies on. The audit changed how I read the results, so I report it in full below.

---

## <a id="results-at-a-glance"></a>📌 Results at a Glance

- **Benchmark:** 26 experimentally characterized antigens against 130 background proteins from eight pathogens.
- **Full model:** ROC-AUC 0.771 (95% CI 0.661–0.860).
- **Antigenicity alone:** ROC-AUC 0.878 (95% CI 0.773–0.958). It was the only module that clearly separated antigens from background proteins. The other four modules had AUCs between 0.46 and 0.57, and their intervals include or touch 0.5.
- **Full model vs antigenicity alone:** the full model scored lower, but with 26 antigens the difference (+0.107 in favour of antigenicity alone, 95% CI −0.003 to +0.217) cannot be told apart from zero.
- **Important caveat:** 22 of the 26 antigens have an identical or homologous sequence among the proteins IApred was trained on. After excluding the near-identical ones, antigenicity AUC was 0.842 (95% CI 0.645–0.969, 10 antigens) and the full-model AUC was 0.713 (95% CI 0.511–0.886).

The headline numbers are therefore probably optimistic for new antigens, and I do not know how the framework performs on them. This is a retrospective consistency check, not proof that the tool finds new vaccine candidates.

---

## <a id="research-question"></a>🔬 Research Question

Can a transparent, multi-criteria computational framework integrating antigenicity, pathogen conservation, reduced host similarity, and topology-derived accessibility features prioritize pathogen proteins with characteristics associated with experimentally characterized vaccine antigens?

> I answer this with a fixed scoring framework, not a machine-learning model that I trained. The ACS weights are design choices, based on how important I expected each criterion to be. I did not fit them to the validation labels.

---

## <a id="supported-pathogens"></a>🦠 Supported Pathogens

MemVax-Py currently supports eight pathogen groups.

| Pathogen | Code | Conservation Strains / Genotypes |
|----------|------|-----------------------------------|
| SARS-CoV-2 | `sars` | Wuhan, Delta (B.1.617.2) |
| *Neisseria meningitidis* | `neisseria` | MC58, 8013, alpha14 |
| *Bordetella pertussis* | `bordetella` | Tohama, 18323 |
| *Streptococcus pneumoniae* | `streptococcus` | TIGR4, R6, D39 |
| *Mycobacterium tuberculosis* | `mycobacterium` | H37Rv, CDC1551, H37Ra |
| Hepatitis B virus | `hepatitis` | Genotypes B, C, D |
| Respiratory syncytial virus | `rsv` | A2, B1 |
| Human papillomavirus | `hpv` | HPV16, HPV18, HPV31 |

The pathogen-to-strain mappings are defined in `STRAIN_MAP` inside `memvax_core.py`.

---

## <a id="candidate-dataset"></a>📂 Candidate Dataset

The repository contains selected experimentally characterized pathogen proteins used as candidate examples, together with human albumin as a host-similarity reference.

| Organism | Candidate Proteins |
|----------|--------------------|
| *Bordetella pertussis* | brkA (Q45340), cyaA (P0DKX7), fhaB (P12255), prn (P14283), ptxA (P04977) |
| Hepatitis B virus | HBsAg (P03138) |
| Human papillomavirus HPV16 | L1 (P03101), L2 (P03107) |
| Human control | Human albumin |
| *Mycobacterium tuberculosis* | Ag85B (P9WQP1), CFP10 (P9WNK5), ESAT6 (P9WNK7) |
| *Neisseria meningitidis* | fHbp (Q9JXV4), NadA (Q9JXK7), NHBA (Q7DD37), NhhA (Q7DDJ2), TbpA (Q9K0U9) |
| Respiratory syncytial virus | F protein (P03420), G protein (P03423) |
| SARS-CoV-2 | 3a (P0DTC3), E (P0DTC4), M (P0DTC5), N (P0DTC9), S (P0DTC2) |
| *Streptococcus pneumoniae* | Ply (Q7ZAK5), PspA (Q54972), PspC (Q9KK43) |

The pathogen protein set contains 26 selected antigen candidates. Human albumin is kept separately as a host-similarity reference and is not counted as a pathogen antigen.

The retrospective validation dataset described below was built separately from these 26 antigens and 130 background proteins.

---

## <a id="objectives"></a>🎯 Objectives

- Build a transparent multi-criteria framework for protein vaccine antigen candidate prioritization.
- Combine antigenicity, topology-derived accessibility, host similarity, conservation and usable-region features.
- Apply one scoring architecture across eight pathogen groups.
- Produce a reproducible weighted Antigen Candidacy Score.
- Benchmark the framework against experimentally characterized candidates and background proteins, and report where it works and where it does not.
- Provide a Streamlit interface for sequence analysis and ranked result export.

---

## <a id="repository-structure"></a>📁 Repository Structure

```text
memvax-py/
│
├── data/
│   ├── blast_db/
│   │   └── human_refseq/
│   ├── antigens/
│   └── proteomes/
│
├── IAPred/
│   ├── IApred.py
│   └── IApred-training/        (antigens/ and non-antigens/ FASTA files)
│
├── validation/
│   ├── known_antigens/
│   ├── proteomes/
│   ├── control/
│   ├── output/                 (result tables, figures)
│   └── validation.py
│
├── tests/                      (unit tests)
│
├── memvax_core.py              (the five modules and the ACS)
├── app.py                      (Streamlit web app)
├── run_validation.py           (scores the 156 benchmark proteins)
├── run_ablation.py             (leave-one-module-out analysis)
├── run_per_pathogen.py         (per-pathogen AUCs)
├── run_bootstrap.py            (bootstrap confidence intervals)
├── check_iapred_overlap.py     (antigens vs IApred training data)
├── overlap_sensitivity.py      (AUCs with overlapping proteins removed)
├── requirements.txt
├── CITATION.cff
├── README.md
└── LICENSE
```

---

<a id="installation"></a>
## ⚙️ Installation

You need Python 3.10 or newer (the results here were produced with 3.10.11), NCBI BLAST+, and Git LFS.

1. **Install Git LFS, then clone the repository**
```bash
git lfs install
git clone https://github.com/genome-miner/memvax-py.git
cd memvax-py
```

2. **Create a virtual environment**
```bash
python -m venv venv
```

3. **Activate the environment**

Windows:
```bash
venv\Scripts\activate
```

Linux/macOS:
```bash
source venv/bin/activate
```

4. **Install Python dependencies**
```bash
pip install -r requirements.txt
```

5. **Confirm BLAST+**
```bash
blastp -version
```

6. **Run the Streamlit application**
```bash
streamlit run app.py
```

### Data files

The BLAST databases in `data/blast_db/` and `data/proteomes/` are large and are tracked with Git LFS. A ZIP download from GitHub does not include LFS files, so please clone with Git LFS as shown above.

If you want to rebuild a database from a FASTA file, use:
```bash
makeblastdb -in proteins.fasta -dbtype prot -out <database_name>
```
The database names must match the ones used in `memvax_core.py` (for example `human_refseq` in `data/blast_db/`, and `SARS_CoV_2_Delta` in `data/proteomes/`).

IApred is included in the `IAPred/` folder and keeps its own license (see the license file in that folder). If a package is missing when IApred runs, check the requirements file in that folder.

<a id="requirements"></a>
## 📦 Requirements

| Requirement | Version / note | Purpose |
|---|---|---|
| Python | 3.10 or newer (tested with 3.10.11) | Core programming language |
| Streamlit | 1.65.0 | Interactive web interface |
| Pandas | 2.3.3 | Data processing and result tables |
| NumPy | 2.2.6 | Numerical calculations |
| Biopython | 1.86 | FASTA parsing, protein analysis, BLAST XML processing |
| SciPy | 1.15.3 | Statistical testing |
| scikit-learn | 1.7.2 | ROC-AUC calculation |
| Matplotlib | 3.10.9 | Validation and ablation figures |
| NCBI BLAST+ | `blastp`, `makeblastdb` | Human similarity and cross-strain conservation |
| IApred | included in `IAPred/` | Intrinsic antigenicity prediction |
| Git LFS | needed to clone the databases | Large BLAST database files |

The exact Python package versions used for the reported results are pinned in `requirements.txt`.

---

<a id="web-app"></a>
## 🖥️ Web App

`streamlit run app.py` opens a local web interface.

- Upload one or more protein FASTA files. A file can contain several proteins (up to 50 per run, up to 10,000 residues each).
- Choose the source organism. Conservation is measured against the strains of that organism, so a wrong choice gives low conservation scores.
- The app shows a ranked table, a score breakdown for each protein, and a CSV download. A separate tab explains the score and lists the limitations.
- Invalid sequences (for example, letters other than the 20 standard amino acids) are skipped, and the reason is shown.

The app runs locally. It needs BLAST+, IApred and the BLAST databases on the same machine.

To check that the app matches the validation pipeline, I ran three *Bordetella pertussis* proteins through it. The ACS values (prn 91.3, fhaB 86.9, ptxA 78.9) matched the validation run (91.26, 86.93, 78.93).

---

<a id="reproducing-the-analyses"></a>
## 🔁 Reproducing the Analyses

Run these from the project root. Each script reads and writes files in `validation/output/`.

```bash
python run_validation.py          # scores the 156 benchmark proteins (slow: IApred and BLAST for each protein)
python run_ablation.py            # leave-one-module-out analysis and figure
python run_per_pathogen.py        # per-pathogen AUCs
python run_bootstrap.py           # bootstrap 95% confidence intervals and the module summary table
python check_iapred_overlap.py    # which antigens appear in IApred's training data
python overlap_sensitivity.py     # AUCs after removing overlapping proteins
```

`run_validation.py` keeps a backup of the previous results file (`*_OLD.csv`) and prints a comparison, so changes in the pipeline are easy to spot.

Unit tests for the core functions are in `tests/`:
```bash
python tests/test_core.py
```

---

<a id="project-workflow"></a>
## 🔄 Project Workflow

### Application workflow

```mermaid
flowchart TD
    A[Protein FASTA] --> B[Sequence validation]
    B --> C[Antigenicity<br/>IAPred]
    B --> D[Topology / Accessibility<br/>Heuristic]
    B --> E[Host Similarity<br/>Human BLASTp]
    B --> F[Conservation<br/>Cross-strain BLASTp]
    B --> G[Usable Protein<br/>Region]
    C --> H[Weighted ACS Calculation]
    D --> H
    E --> H
    F --> H
    G --> H
    H --> I[Candidate Ranking]
    I --> J[CSV Export]
```

---

<a id="module-1-antigenicity"></a>
## 🧬 Module 1: Antigenicity

Module 1 estimates intrinsic protein antigenicity with the IApred model. IApred gives a raw score in the range used by the implementation:
```text
Raw score: -3 to +3
```

The raw score is rescaled to 0–25:
```text
Normalized Antigenicity = ((Raw Score + 3) / 6) × 25
```

### Role in the framework

Antigenicity is the criterion most directly tied to the goal of finding antigens. In my benchmark it was also the only module that clearly separated antigens from background proteins:

- ROC-AUC = 0.878 (95% CI 0.773–0.958)
- One-sided Mann-Whitney p = 6.19 × 10⁻¹⁰

Please read this together with the [overlap audit](#iapred-training-overlap-audit). 22 of the 26 benchmark antigens have an identical or homologous sequence in IApred's training data. After excluding the near-identical ones, the AUC was 0.842 (95% CI 0.645–0.969, 10 antigens).

---

<a id="module-2-topology--accessibility"></a>
## 🌐 Module 2: Topology / Accessibility

Module 2 uses hydropathy-derived features to estimate topology-related accessibility. It uses:

- Kyte-Doolittle hydropathy
- Sliding-window analysis
- TM-like region detection
- A simple N-terminal signal-peptide heuristic
- Predefined scoring rules

> **Note:** This is a hydropathy heuristic. It does not use a dedicated TMHMM or SignalP model.

### Parameters

| Parameter | Value |
|---|---|
| Hydropathy window | 19 residues |
| Hydrophobicity threshold | 1.6 |
| Region merge gap | 5 residues |
| Signal-peptide search region | First 40 residues |
| Signal-peptide hydropathy window | 7 residues |
| Signal-peptide threshold | 1.6 |

### TM-like region detection

Hydropathy windows above the threshold are converted into residue-coordinate regions. Overlapping or nearby windows are merged using the merge gap.

The result provides:

- TM-like region positions
- TM-like region lengths
- TM-like region count
- Total TM-like length
- TM-like fraction

### Signal peptide prediction

The signal-peptide component is a hydrophobicity-based heuristic. It is **not** equivalent to a dedicated tool such as SignalP. The predicted cleavage position is used by Module 5.

### Surface / accessibility scoring

| TM-like Regions | Signal Peptide | Raw Score |
|---|---|---|
| 0 | Yes | 100 |
| 1 | Yes | 85 |
| 2 | Yes | 70 |
| 3 | Yes | 50 |
| >3 | Yes | 35 |
| 0 | No | 20 |
| ≥1 | No | 5 |

The raw value is rescaled to 0–25:
```text
Topology/Accessibility Score = Raw Score / 4
```

### Validation result

- Known antigens: 17.12 ± 8.28
- Background controls: 14.03 ± 9.20
- ROC-AUC = 0.571 (95% CI 0.460–0.674)
- One-sided Mann-Whitney p = 0.119

The module separated the two groups only weakly. Removing it from the full model raised the AUC from 0.771 to 0.841. That change (+0.070, 95% CI −0.022 to +0.168) is not distinguishable from zero with 26 antigens, but it points in the same direction as the weak module result.

One possible reason is that this module varies much more between proteins (SD about 8–9 points) than antigenicity does (SD about 3–4 points), so it moves the ranking more than its 25% weight suggests. I did not test this.

> This does not mean topology is unimportant for vaccine antigens. It means this simple heuristic did not help in this benchmark and needs better methods.

---

<a id="module-3-host-similarity"></a>
## 🧑‍🔬 Module 3: Host Similarity

Module 3 checks candidate proteins for detectable sequence similarity to human proteins, using BLASTp against a human RefSeq protein database.

### Significant hit threshold

E-value ≤ 0.001

For significant hits, the strongest hit by bit score is used. The implementation calculates:
```text
Identity Fraction = Number of Identical Residues / Alignment Length
Query Coverage    = Alignment Length / Query Protein Length
Similarity Burden = Identity Fraction × Query Coverage
Host Similarity Score = 25 × (1 − Similarity Burden)
```
A higher score means less detectable similarity to human proteins. If there is no significant human hit, the score is 25.

### Interpretation

This is a sequence-based screening criterion. It does **not** establish:

- absence of autoimmune risk
- absence of off-target effects
- immunological safety
- clinical safety

### Validation result

- Known antigens: 24.87 ± 0.55
- Background controls: 23.74 ± 2.92
- ROC-AUC = 0.561 (95% CI 0.499–0.613)
- One-sided Mann-Whitney p = 0.067

The module discriminated weakly. Removing it lowered the full-model AUC by 0.015 (95% CI −0.027 to −0.006), a small but consistent contribution. I treat it as a screening criterion, not as a way to tell antigens from background proteins.

---

<a id="module-4-pathogen-conservation"></a>
## 🧬 Module 4: Pathogen Conservation

Module 4 measures sequence conservation across predefined strains or genotypes of the selected pathogen. BLASTp is run against each pathogen-specific strain database.

### Significant hit threshold

E-value ≤ 0.001

For each strain, the strongest significant hit by bit score is used. The per-strain value is:
```text
Identity Fraction × Query Coverage
```
The overall score is:
```text
Overall Conservation Score = Average Conservation over Successful Strains × 25
```
A protein with no significant hit in a strain contributes zero for that strain.

> Technical BLAST failures are excluded from the average. They are not treated as biological absence.

### Purpose

The module supports a look at cross-strain coverage. It does **not** guarantee:

- broad vaccine protection
- cross-strain immunity
- resistance to mutation
- clinical effectiveness

### Validation result

- Known antigens: 22.94 ± 2.85
- Background controls: 22.30 ± 4.85
- ROC-AUC = 0.464 (95% CI 0.354–0.577)
- One-sided Mann-Whitney p = 0.719

Conservation did not separate antigens from background proteins in this benchmark. Most proteins score close to the maximum, so there is little room to separate them. Removing the module changed the full-model AUC by +0.005 (95% CI −0.020 to +0.032).

---

<a id="module-5-usable-protein-region"></a>
## 🧫 Module 5: Usable Protein Region

Module 5 estimates the largest contiguous protein region that remains after removing the predicted signal peptide and TM-like regions. It reuses the Module 2 results and does not run a second topology prediction.

```text
Usable Fraction = Largest Usable Region Length / Total Protein Length
Usable Region Score = Usable Fraction × 25
```

### Purpose

This is a computational feasibility criterion: does the protein have a relatively large region that is neither signal peptide nor TM-like? It does **not** predict:

- recombinant expression success
- protein folding
- protein stability
- vaccine efficacy
- immunogenicity

### Validation result

- Known antigens: 21.08 ± 5.02
- Background controls: 19.55 ± 6.75
- ROC-AUC = 0.511 (95% CI 0.399–0.619)
- One-sided Mann-Whitney p = 0.431

The module showed no meaningful discrimination in this benchmark. Removing it changed the full-model AUC by −0.002 (95% CI −0.025 to +0.022).

---

<a id="antigen-candidacy-score"></a>
## 🏆 Antigen Candidacy Score

The five module scores are on a common 0–25 scale and combined with these weights:

| Module | Weight |
|---|---|
| Antigenicity | 30% |
| Topology / Accessibility | 25% |
| Conservation | 20% |
| Host Similarity | 15% |
| Usable Protein Region | 10% |

The weights are fixed design choices. I assigned them according to the expected biological importance of each criterion (antigenicity highest, usable region lowest). They were not fitted to or optimized on the validation labels, and the code contains no weight search.

They are also expert-specified rather than empirically derived, and the benchmark suggests they may not be ideal: topology received 25% of the weight but discriminated weakly. I have not changed them, because re-weighting after looking at these results would amount to tuning on the same 156 proteins. Re-weighting should be tested on independent data.

### ACS formula
```text
ACS = (Antigenicity × 0.30 + Topology × 0.25 + Conservation × 0.20 + Host Similarity × 0.15 + Usable Region × 0.10) × 4
```
Because each module is scored from 0 to 25, the ACS ranges from **0 to 100**.

### Interpretation

A higher ACS means a higher computational priority within this framework. Read it as a rank within a batch of proteins. It is not a probability of vaccine success, and the web app does not label scores as "high" or "low", because no cut-off has been validated.

---

<a id="validation-and-evaluation"></a>
## 🧪 Validation and Evaluation

MemVax-Py was evaluated on a retrospective benchmark:

- Total proteins: 156
- Known antigens: 26
- Background controls: 130
- Pathogen groups: 8
- Control ratio: 5:1
- Random seed: 42

The positives are experimentally characterized antigen candidates. The background proteins were sampled from the corresponding pathogen proteomes, and they were not selected using MemVax-Py scores.

Background proteins should be read as:

> proteins without qualifying evidence of being antigens, not proteins confirmed to be non-antigens.

Some of them may in fact be antigens or variants of known antigens (see the [overlap audit](#iapred-training-overlap-audit)).

### How the statistics were done

- ROC-AUC compares antigens with background proteins (1.0 is perfect, 0.5 is chance).
- p-values are one-sided Mann-Whitney U tests (antigens higher than background). They are not corrected for multiple comparisons, so I treat them as descriptive.
- 95% confidence intervals come from a stratified bootstrap (2,000 resamples, seed 42) that resamples antigens and background proteins separately. It treats proteins as independent, although proteins from the same pathogen are not fully independent, so the intervals are probably a little too narrow.
- ± values are sample standard deviations.

### Overall result

- Known antigens: ACS 78.35 ± 10.63
- Background controls: ACS 67.13 ± 10.34
- ROC-AUC: 0.771 (95% CI 0.661–0.860)
- One-sided Mann-Whitney p = 6.55 × 10⁻⁶

The ACS values were higher for the antigen set than for the background set. Given the training-data overlap described below, I would not take this as evidence that the tool works on new antigens.

### Individual module performance

| Module | Antigen Mean ± SD | Control Mean ± SD | ROC-AUC (95% CI) | p (one-sided) |
|---|---|---|---|---|
| Antigenicity | 16.27 ± 3.78 | 11.00 ± 2.60 | 0.878 (0.773–0.958) | 6.19 × 10⁻¹⁰ |
| Topology / Accessibility | 17.12 ± 8.28 | 14.03 ± 9.20 | 0.571 (0.460–0.674) | 0.119 |
| Host Similarity | 24.87 ± 0.55 | 23.74 ± 2.92 | 0.561 (0.499–0.613) | 0.067 |
| Conservation | 22.94 ± 2.85 | 22.30 ± 4.85 | 0.464 (0.354–0.577) | 0.719 |
| Usable Region | 21.08 ± 5.02 | 19.55 ± 6.75 | 0.511 (0.399–0.619) | 0.431 |
| **Full model (ACS)** | 78.35 ± 10.63 | 67.13 ± 10.34 | 0.771 (0.661–0.860) | 6.55 × 10⁻⁶ |

### Main observations

- Antigenicity gave the strongest separation by a wide margin. The other four modules had intervals that include or touch 0.5.
- The full model (0.771) scored lower than antigenicity alone (0.878). The paired difference is +0.107 (95% CI −0.003 to +0.217), so with 26 antigens I cannot say whether the other four modules help, hurt, or do nothing.
- The framework therefore adds biological considerations (accessibility, conservation, host similarity, feasibility), but in this benchmark they did not add measurable discrimination.

---

<a id="ablation-analysis"></a>
## 📊 Ablation Analysis

In the leave-one-module-out analysis, I removed one module at a time and renormalized the remaining weights to sum to 100%. ΔAUC is the AUC of the reduced model minus the AUC of the full model, and the confidence intervals use paired bootstrap resamples.

| Model Condition | ROC-AUC (95% CI) | ΔAUC vs Full Model (95% CI) | p (one-sided) |
|---|---|---|---|
| Full Model (A+T+H+C+U) | 0.771 (0.661–0.860) | n/a | 6.55 × 10⁻⁶ |
| Without Antigenicity (−A) | 0.646 (0.536–0.745) | −0.125 (−0.171 to −0.079) | 0.0094 |
| Without Topology (−T) | 0.841 (0.740–0.923) | +0.070 (−0.022 to +0.168) | 2.06 × 10⁻⁸ |
| Without Host Similarity (−H) | 0.757 (0.642–0.848) | −0.015 (−0.027 to −0.006) | 1.89 × 10⁻⁵ |
| Without Conservation (−C) | 0.776 (0.664–0.867) | +0.005 (−0.020 to +0.032) | 4.62 × 10⁻⁶ |
| Without Usable Region (−U) | 0.769 (0.659–0.860) | −0.002 (−0.025 to +0.022) | 7.62 × 10⁻⁶ |
| Antigenicity alone (for comparison) | 0.878 (0.773–0.958) | +0.107 (−0.003 to +0.217) | 6.19 × 10⁻¹⁰ |

<br>
<div align="center">
  <img src="validation/output/ablation_analysis.png" alt="Ablation analysis" width="700">
</div>

Mean ACS values are not comparable across these rows, because the reduced models use different weights. Compare AUCs only.

### Interpretation

- **Antigenicity:** removing it lowered the AUC the most, and the interval excludes zero. It is the main driver of discrimination here.
- **Topology:** removing it raised the AUC, but the interval includes zero. I read this as "the current heuristic does not clearly help", not as proof that it harms. It does not show that accessibility is unimportant.
- **Host similarity:** a small but consistent contribution (the interval excludes zero).
- **Conservation and usable region:** removing either changed the AUC by 0.005 or less, with intervals centred near zero.

### Key conclusion

The five criteria do not contribute equally. The evidence supports:

- Clear contribution: antigenicity
- Small contribution: host similarity
- No detectable contribution: conservation, usable region
- Needs better methods: topology / accessibility

---

<a id="per-pathogen-evaluation"></a>
## 🦠 Per-Pathogen Evaluation

The ACS was also evaluated within each pathogen group.

| Pathogen | Positives | Controls | Positive Mean ACS | Control Mean ACS | ROC-AUC | p (one-sided) |
|---|---|---|---|---|---|---|
| *Bordetella pertussis* | 5 | 25 | 85.30 | 70.64 | 0.888 | 0.002 |
| Hepatitis B virus | 1 | 5 | 55.42 | 57.48 | 0.800 | 0.333 |
| Human papillomavirus | 2 | 10 | 62.17 | 65.51 | 0.450 | 0.621 |
| *Mycobacterium tuberculosis* | 3 | 15 | 74.83 | 67.49 | 0.756 | 0.102 |
| *Neisseria meningitidis* | 5 | 25 | 88.40 | 63.26 | 0.960 | 1.33 × 10⁻⁴ |
| Respiratory syncytial virus | 2 | 10 | 74.60 | 66.42 | 0.850 | 0.091 |
| SARS-CoV-2 | 5 | 25 | 74.00 | 73.09 | 0.520 | 0.456 |
| *Streptococcus pneumoniae* | 3 | 15 | 81.67 | 62.22 | 0.911 | 0.013 |

### Interpretation

Performance varied between pathogens.

- Highest AUCs: *N. meningitidis* (0.960), *S. pneumoniae* (0.911), *B. pertussis* (0.888).
- In between: RSV (0.850, 2 antigens) and *M. tuberculosis* (0.756).
- Little or no discrimination: SARS-CoV-2 (0.520) and HPV (0.450, 2 antigens).

Hepatitis B (1 antigen), HPV (2) and RSV (2) have too few positives for stable AUCs, so I do not interpret them. No pathogen has more than 5 antigens, so every estimate is uncertain.

The three pathogens with the highest AUCs are also the ones where antigens most often match IApred's training data: 11 of their 13 antigens have an identical or homologous training sequence. I cannot separate how much of the good performance comes from that overlap.

In SARS-CoV-2 and HPV, some background proteins look like variants of the antigens themselves (for example spike-like and L1/L2-like sequences). This could lower the AUC there. I have not examined these proteins one by one.

---

<a id="iapred-training-overlap-audit"></a>
## 🔍 IAPred Training-Overlap Audit

Antigenicity is the strongest module and carries the most weight, and it comes from a machine-learning model (IApred) that was trained on known antigens. If my benchmark antigens were in its training data, the antigenicity result would look better than it should. I checked this after the main analysis.

### Method

I ran BLASTp for all 156 benchmark proteins against the 1,854 antigen and non-antigen sequences in IApred's training folder (`IAPred/IApred-training`), and labelled each protein by its best hit (E-value ≤ 0.001):

- **Near-identical:** ≥ 90% identity and ≥ 80% query coverage
- **Similar (homolog):** ≥ 40% identity and ≥ 60% coverage (and not near-identical)
- **Weak match:** a significant hit below those thresholds
- **No match:** no significant hit

### Results

| Group | Near-identical | Similar | Weak match | No match |
|---|---|---|---|---|
| Antigens (26) | 16 | 6 | 2 | 2 |
| Background (130) | 8 | 14 | 20 | 88 |

All 22 antigens with a near-identical or similar match matched training *antigens*. For the background proteins, the 8 near-identical hits are split between training antigens (5) and training non-antigens (3).

I then recomputed the AUCs on subsets without the overlapping proteins:

| Subset | Antigens | Background | Antigenicity AUC (95% CI) | Full model AUC (95% CI) |
|---|---|---|---|---|
| All proteins | 26 | 130 | 0.878 (0.773–0.958) | 0.771 (0.661–0.860) |
| Excluding near-identical | 10 | 122 | 0.842 (0.645–0.969) | 0.713 (0.511–0.886) |
| Excluding near-identical and similar | 4 | 108 | 0.704 (0.241–0.986) | 0.843 (0.653–0.991) |

### What I take from this

- Most of the benchmark antigens (22 of 26, 85%) have a close relative in IApred's training data, against 17% of the background proteins. The headline AUCs are probably optimistic for new antigens.
- After removing the near-identical matches, antigenicity still separated the groups (AUC 0.842, interval above 0.5), but only 10 antigens remain, so the interval is wide. The full-model interval now reaches down to 0.511.
- The last row has only 4 antigens. It is too small to interpret, and I would not read anything into the full model scoring higher there.
- Five background proteins are near-identical to training antigens, including two SARS-CoV-2 sequences that are about 99% identical to the spike protein. They may be variants of known antigens, which would push the AUC down. I have not checked them individually.
- Three background proteins are near-identical to training non-antigens, which could push the AUC up. That is too few to say more.
- Two of the four antigens without a close match (FhaB and NhhA) have only partial-length weak hits, so I describe them as having no full-length close match in the training data.

The overlap audit is reproducible with `check_iapred_overlap.py` and `overlap_sensitivity.py`. It describes the existing benchmark and does not change any of the scores above.

---

<a id="strain-databases"></a>
## 🧬 Strain Databases

The conservation module uses predefined strain or genotype protein databases.

| Organism | Strains / Genotypes |
|---|---|
| *Bordetella pertussis* | Tohama, 18323 |
| Hepatitis B virus | Genotype B, Genotype C, Genotype D |
| Human papillomavirus | HPV16, HPV18, HPV31 |
| *Mycobacterium tuberculosis* | CDC1551, H37Ra, H37Rv |
| *Neisseria meningitidis* | 8013, alpha14, MC58 |
| Respiratory syncytial virus | A2, B1 |
| SARS-CoV-2 | Wuhan, Delta |
| *Streptococcus pneumoniae* | D39, R6, TIGR4 |

<!-- TODO: add the source of the SARS-CoV-2 Wuhan database (for example the reference accession) -->

The SARS-CoV-2 Delta database contains the 12 proteins of one B.1.617.2 isolate (`Latvian_isolate_6081_2021`, NCBI Virus accessions YEN82280.1 to YEN82291.1). Using all proteins of a single isolate keeps the number of sequences from biasing the comparison. One isolate stands in for the whole lineage, which is a limitation.

The strain mappings are stored in `STRAIN_MAP` in `memvax_core.py`. Conservation scores therefore depend on the databases included in the repository.

---

<a id="key-design-features"></a>
## 🔬 Key Design Features

- Transparent five-module scoring framework on a common 0–25 scale.
- Eight pathogen groups handled by one architecture.
- BLAST scoring that uses both identity and query coverage for host similarity and conservation.
- Retrospective benchmarking, ablation, per-pathogen analysis, bootstrap confidence intervals and a training-overlap audit.
- Input checks: sequences are cleaned and validated, and failures are reported by protein name.
- Streamlit interface with multi-protein FASTA input, a score breakdown and CSV export.

---

<a id="limitations"></a>
## ⚠️ Limitations

- **Training-data overlap.** 22 of the 26 benchmark antigens have an identical or homologous sequence in IApred's training data. Performance on new antigens is unknown, and the headline AUCs are probably optimistic.
- **Background proteins are not confirmed non-antigens.** Some look like variants of known antigens, which could lower the AUC.
- **Small benchmark.** With 26 antigens the confidence intervals are wide, and some pathogens have only one or two antigens. The p-values are one-sided and not corrected for multiple comparisons. The bootstrap treats proteins as independent.
- **Topology is a heuristic.** Signal peptides and TM-like regions come from simple hydropathy rules, not from dedicated predictors such as SignalP or TMHMM.
- **Conservation scores are crowded near the maximum**, so they separate proteins poorly. I have not checked whether the benchmark proteins are themselves included in the strain databases. If they are, each protein has a perfect match in at least one strain, which would compress the scores further. The SARS-CoV-2 Delta reference is a single isolate with 12 proteins.
- **Host similarity is sequence-based only.** It does not establish immunological or clinical safety. Query coverage is calculated from alignment length rather than the aligned span of the query, so gaps can slightly raise it.
- **The weights are hand-specified.** They were not fitted to data and may not be optimal.
- **No experimental validation.** MemVax-Py prioritizes candidates computationally and does not establish antigenicity, immunogenicity, protective efficacy, expression success or vaccine efficacy.
- **Local use.** The web app needs BLAST+, IApred and the databases on the same machine.

---

<a id="future-work"></a>
## 🚀 Future Work

- Build a new benchmark with redundancy removed (for example, clustering proteins at 30–40% identity) and, where possible, antigens that were published after IApred's training data was assembled.
- Compare MemVax-Py with other antigen predictors on the same proteins, and report the result whether or not it is favourable.
- Replace the topology heuristic with dedicated signal-peptide and membrane-topology predictors.
- Test the weights on independent data, including a sensitivity analysis and an equal-weights baseline.
- Check the background set for probable antigens and variants of positives.
- Extend the framework toward epitope-level prioritization and experimental validation.

---

<a id="changelog"></a>
## 📝 Changelog

### v1.0.1 (December 2026)

- **Corrected the SARS-CoV-2 Delta reference database.** The earlier Delta database was wrong. The new one is a B.1.617.2 isolate (see [Strain Databases](#strain-databases)). Conservation scores of 15 SARS-CoV-2 benchmark proteins changed by at most 0.31 points (ACS by at most 0.25). All other pathogens and modules were unchanged.
- **Re-ran validation, ablation and per-pathogen analyses.** Full-model AUC changed from 0.772 to 0.771, conservation AUC from 0.498 to 0.464, and SARS-CoV-2 AUC from 0.544 to 0.520. All numbers in this README are from the re-run.
- Added bootstrap confidence intervals, the IApred training-overlap audit and its sensitivity analysis.
- Hardened the core code: input cleaning and validation, short sequences, no stray IApred output files, shared BLAST helper, clearer errors.
- Rebuilt the web app (multi-protein FASTA, score breakdown, limitations tab, results kept after download).
- Pinned package versions in `requirements.txt` and added unit tests.
- Corrected README errors and removed claims I could not support.

### v1.0.0

- Initial release.

---

<a id="citation"></a>
## 🧾 Citation

If you use MemVax-Py, please cite it as:

> Sial, S. A. (2026). *MemVax-Py: An integrative computational pipeline for vaccine antigen candidate prioritization across diverse pathogens* (v1.0.1) [Software]. https://github.com/genome-miner/memvax-py

<!-- Add the Zenodo DOI here after the v1.0.1 release is archived -->

Citation metadata is also in `CITATION.cff`. Please cite IApred as well, since the antigenicity module depends on it.

---

<a id="references"></a>
## 📚 References

1. Miles, S., Menafra, G., Iriarte, A. and Chabalgoity, J.A., 2025. IApred: A versatile open-source tool for predicting protein antigenicity across diverse pathogens. *ImmunoInformatics*, 20, 100061.
2. Cock, P.J.A., Antao, T., Chang, J.T., Chapman, B.A., Cox, C.J., Dalke, A., Friedberg, I., Hamelryck, T., Kauff, F., Wilczynski, B. and de Hoon, M.J.L., 2009. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
3. Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K. and Madden, T.L., 2009. BLAST+: architecture and applications. *BMC Bioinformatics*, 10, 421.

---

<a id="license"></a>
## 📄 License

MemVax-Py is released under the MIT License (see `[LICENSE](https://github.com/genome-miner/memvax-py/blob/main/LICENSE)`). IApred is included under its own license (see the license file in the `IAPred/` folder).

---

<a id="author--contact"></a>
## 👤 Author & Contact

**Sana Aziz Sial**  
Biotechnologist and Bioinformatician
- 🎓 [University of Veterinary and Animal Sciences](https://www.uvas.edu.pk/)
- 📧 [Email](sanaazizsial@gmail.com)
- 🐙 [GitHub](https://github.com/genome-miner)
- 🔗 [LinkedIn](in/sana-aziz-sial-73b189265)


---

<div align="center">

## ⚠️ Scientific Disclaimer

MemVax-Py is intended for research and educational purposes. The framework provides computational prioritization of protein candidates based on predefined sequence-derived criteria. Its scores do not constitute experimental evidence of antigenicity, immunogenicity, protective efficacy, vaccine safety, or clinical suitability.

> All computationally prioritized candidates require appropriate experimental evaluation before biological or clinical conclusions can be made.
</div>

<p align="center">
<img src="https://capsule-render.vercel.app/api?type=rect&color=0:26D0CE,100:1A2980&height=15&section=footer&width=2000"/>
</p>
