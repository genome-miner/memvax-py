# ============ Import Libraries ==============
import html
import io
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st
from Bio import SeqIO

from memvax_core import (
    STRAIN_MAP,
    analyze_topology,
    antigenicity_normalization,
    antigenicity_score,
    calculate_acs,
    calculate_module5_from_module2,
    clean_sequence,
    conservation_score,
    score_homology,
)

APP_VERSION = "1.0.1"
MAX_PROTEINS = 50     # per run, to keep analysis time reasonable
MAX_LENGTH = 10000    # residues per protein

# Display only. The real scoring is done by calculate_acs() in memvax_core.py.
# (label, column, weight, icon, description)
MODULES = [
    ("Antigenicity", "Antigenicity Score (0-25)", 0.30, "🧬",
     "Intrinsic antigenicity from the IAPred model."),
    ("Topology / Accessibility", "Topology / Accessibility Score", 0.25, "🌐",
     "Hydropathy and signal-peptide features estimate accessibility."),
    ("Conservation", "Conservation Score", 0.20, "🦠",
     "BLASTp identity and coverage across selected strains."),
    ("Host Similarity", "Host Similarity Score", 0.15, "🧑‍🔬",
     "BLASTp screen for similarity to human proteins."),
    ("Usable Protein Region", "Usable Region Score", 0.10, "🧫",
     "Largest region outside signal and TM-like segments."),
]
MODULE_COLUMNS = {label: column for label, column, _w, _i, _d in MODULES}
DISPLAY_WEIGHTS = {label: weight for label, _c, weight, _i, _d in MODULES}

SUPPORTED_ORGANISMS = {
    "SARS-CoV-2": "sars",
    "Neisseria meningitidis": "neisseria",
    "Bordetella pertussis": "bordetella",
    "Streptococcus pneumoniae": "streptococcus",
    "Mycobacterium tuberculosis": "mycobacterium",
    "Hepatitis B virus": "hepatitis",
    "Respiratory syncytial virus": "rsv",
    "Human papillomavirus": "hpv",
}

LIMITATIONS = [
    ("Training-data overlap",
     "22 of the 26 benchmark antigens have an identical (16) or homologous (6) sequence among the "
     "antigens used to train IAPred. Excluding near-identical matches, antigenicity AUC was 0.842 "
     "(95% CI 0.645-0.969, 10 antigens)."),
    ("Novel antigens",
     "Performance on novel antigens is unknown. The 4 antigens without training overlap are too few "
     "to estimate it."),
    ("Heuristic topology",
     "Signal peptides and TM-like regions come from hydropathy rules, not from SignalP or TMHMM."),
    ("Sequence-based screens",
     "Host similarity does not establish immunological or clinical safety. Conservation covers only "
     "the listed strains. The SARS-CoV-2 Delta reference is one isolate with 12 proteins."),
    ("Small benchmark",
     "Confidence intervals are wide. Some pathogens have only one or two benchmark antigens."),
    ("Experimental validation",
     "All predictions need experimental validation."),
]


# ========== Helper functions ===========
def format_regions_for_display(regions):
    """Convert internal TM-region list into a readable string. Does not affect scoring."""
    if regions is None:
        return "Not analyzed"
    if len(regions) == 0:
        return "None detected"
    return "; ".join(f"{start}-{end}" for start, end in regions)


def format_lengths_for_display(lengths):
    """Convert internal TM-length list into a readable string. Does not affect scoring."""
    if lengths is None:
        return "Not analyzed"
    if len(lengths) == 0:
        return "None detected"
    return ", ".join(f"{length} aa" for length in lengths)


def read_fasta_text(text):
    """
    Parse FASTA text. Tolerates blank lines and comment lines
    (starting with '#', ';' or '!') before or between records.
    """
    lines = [line.strip() for line in text.splitlines()]
    lines = [line for line in lines if line and line[0] not in "#;!"]
    start = next((i for i, line in enumerate(lines) if line.startswith(">")), None)
    if start is None:
        return []
    return list(SeqIO.parse(io.StringIO("\n".join(lines[start:])), "fasta"))


def collect_proteins(uploaded_files):
    """
    Read every uploaded FASTA file (all records, not only the first).

    Returns:
        entries: list of (display_name, cleaned_sequence)
        problems: list of text messages about files or records that were skipped
    """
    entries = []
    problems = []
    used_names = set()

    for uploaded_file in uploaded_files:
        text = uploaded_file.getvalue().decode("utf-8", errors="ignore")
        records = read_fasta_text(text)

        if not records:
            problems.append(f"{uploaded_file.name}: no valid FASTA sequence was found.")
            continue

        for record in records:
            if len(records) == 1:
                name = Path(uploaded_file.name).stem.replace("_", " ")
            else:
                name = record.id

            sequence = clean_sequence(record.seq)

            if not sequence:
                problems.append(f"{name}: the sequence is empty.")
                continue

            if len(sequence) > MAX_LENGTH:
                problems.append(
                    f"{name}: {len(sequence)} residues exceed the limit of {MAX_LENGTH}."
                )
                continue

            base_name, counter = name, 2
            while name in used_names:
                name = f"{base_name} ({counter})"
                counter += 1
            used_names.add(name)

            entries.append((name, sequence))

    if len(entries) > MAX_PROTEINS:
        problems.append(
            f"Only the first {MAX_PROTEINS} proteins were analyzed. "
            f"{len(entries) - MAX_PROTEINS} were skipped."
        )
        entries = entries[:MAX_PROTEINS]

    return entries, problems


def analyze_protein(name, sequence, strain_list):
    """
    Run the five modules on one cleaned protein sequence.

    Returns:
        (row_dict, None) on success, or (None, problem_text) if the protein
        could not be analyzed.
    """
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as tmp:
        tmp.write(f">query\n{sequence}\n")
        tmp_path = Path(tmp.name)

    try:
        # MODULE 2 first: it is fast and rejects invalid sequences early
        try:
            topology = analyze_topology(sequence)
        except ValueError as error:
            return None, f"{name}: {error}"

        # MODULE 1: ANTIGENICITY
        score, category = antigenicity_score(tmp_path)
        if score is None:
            return None, f"{name}: IAPred failed (see the terminal for details)."
        antigenic_norm = antigenicity_normalization(score)

        # MODULE 3: HOST SIMILARITY
        homology_score = score_homology(sequence)
        if homology_score is None:
            return None, f"{name}: human BLASTp analysis failed."

        # MODULE 4: PATHOGEN CONSERVATION
        conservation = conservation_score(sequence, strain_list)
        if conservation is None:
            return None, f"{name}: conservation analysis could not be completed."

        # MODULE 5: USABLE PROTEIN REGION (reuses Module 2 output)
        usable_region = calculate_module5_from_module2(sequence, topology)

        # COMPOSITE ANTIGEN CANDIDACY SCORE
        acs = calculate_acs(
            antigenic_norm,
            topology["surface_normalized"],
            homology_score,
            conservation,
            usable_region["usable_region_score"],
        )
        if acs is None:
            return None, f"{name}: a module score is missing."

        row = {
            "Protein": name,
            "Length (aa)": len(sequence),
            "Antigenicity": round(float(score), 3),
            "Antigenicity Category": category,
            "Antigenicity Score (0-25)": antigenic_norm,
            "Signal Peptide": topology["signal_peptide"],
            "Cleavage Index": topology["cleavage_index"],
            "TM-like Count": topology["tm_count"],
            "TM-like Regions": format_regions_for_display(topology["tm_positions"]),
            "TM-like Lengths": format_lengths_for_display(topology["tm_lengths"]),
            "Topology / Accessibility Score": topology["surface_normalized"],
            "Host Similarity Score": homology_score,
            "Conservation Score": conservation,
            "Usable Start": usable_region["usable_start"],
            "Usable End": usable_region["usable_end"],
            "Usable Length": usable_region["usable_length"],
            "Usable Fraction": usable_region["usable_fraction"],
            "Usable Region Score": usable_region["usable_region_score"],
            "ACS": acs,
        }
        return row, None

    except Exception as error:
        return None, f"{name}: unexpected error: {error}"

    finally:
        tmp_path.unlink(missing_ok=True)


def run_batch(entries, problems, organism_name):
    """Analyze all entries, then store the ranked results in session state."""
    strain_list = STRAIN_MAP.get(SUPPORTED_ORGANISMS[organism_name], [])
    rows = []

    if entries:
        progress = st.progress(0.0, text="Starting analysis...")
        for index, (name, sequence) in enumerate(entries, start=1):
            progress.progress(
                (index - 1) / len(entries),
                text=f"Analyzing {name} ({index} of {len(entries)})",
            )
            row, problem = analyze_protein(name, sequence, strain_list)
            if row is not None:
                rows.append(row)
            else:
                problems.append(problem)
        progress.empty()

    if rows:
        df = pd.DataFrame(rows)
        df = df.sort_values("ACS", ascending=False).reset_index(drop=True)
        df.insert(0, "Rank", df.index + 1)
        df["Organism"] = organism_name
        st.session_state["results"] = {
            "df": df,
            "problems": problems,
            "organism": organism_name,
        }
    else:
        st.session_state["results"] = None
        st.error("No valid results.")
        for problem in problems:
            st.warning(problem)


# ========== HTML builders (display only) ===========
def ranking_table_html(df):
    head = (
        "<tr><th>Rank</th><th>Protein</th><th>ACS</th>"
        "<th>Antigenicity</th><th>Topology</th><th>Conservation</th>"
        "<th>Host</th><th>Usable</th></tr>"
    )
    body = []
    for _, row in df.iterrows():
        cells = "".join(
            f"<td>{float(row[column]):.1f}</td>" for _l, column, _w, _i, _d in MODULES
        )
        body.append(
            "<tr>"
            f"<td>{int(row['Rank'])}</td>"
            f"<td class='name'>{html.escape(str(row['Protein']))}</td>"
            f"<td><span class='badge band-neutral'>{float(row['ACS']):.1f}</span></td>"
            f"{cells}"
            "</tr>"
        )
    return f"<div class='table-wrap'><table class='rank'>{head}{''.join(body)}</table></div>"


def module_bars_html(row):
    parts = []
    for label, column, weight, _icon, _desc in MODULES:
        value = float(row[column])
        pct = max(0.0, min(100.0, value / 25 * 100))
        parts.append(
            "<div class='bar-row'>"
            f"<div class='bar-label'>{label}<span>weight {int(round(weight * 100))}%</span></div>"
            f"<div class='bar-track'><div class='bar-fill' style='width:{pct:.1f}%'></div></div>"
            f"<div class='bar-value'>{value:.1f} / 25</div>"
            "</div>"
        )
    return f"<div class='bars'>{''.join(parts)}</div>"


def module_cards_html():
    cards = []
    for label, _column, weight, icon, desc in MODULES:
        cards.append(
            "<div class='card'>"
            f"<div class='card-icon'>{icon}</div>"
            f"<div class='card-title'>{label}</div>"
            f"<div class='card-weight'>Weight {int(round(weight * 100))}%</div>"
            f"<div class='card-text'>{desc}</div>"
            "</div>"
        )
    return f"<div class='grid grid-5'>{''.join(cards)}</div>"


def limitation_cards_html():
    cards = []
    for title, text in LIMITATIONS:
        cards.append(
            "<div class='card limit'>"
            f"<div class='card-title'>{title}</div>"
            f"<div class='card-text'>{text}</div>"
            "</div>"
        )
    return f"<div class='grid grid-3'>{''.join(cards)}</div>"


# ============ Page Setup ==============
st.set_page_config(page_title="MemVax-Py", page_icon="🧬", layout="wide")

st.markdown(
    """
    <style>
    #MainMenu, footer { visibility: hidden; }
    .block-container { padding-top: 1.5rem; max-width: 1250px; }

    .hero {
        border-radius: 16px;
        padding: 2.2rem 2.2rem 1.8rem 2.2rem;
        margin-bottom: 1rem;
        background: linear-gradient(135deg, rgba(46,158,107,0.28), rgba(52,92,168,0.28));
        border: 1px solid rgba(128,128,128,0.25);
    }
    .hero h1 { font-size: 2.6rem; font-weight: 800; margin: 0 0 0.3rem 0; padding: 0; }
    .hero p.tag { font-size: 1.15rem; opacity: 0.92; margin: 0 0 1.1rem 0; max-width: 820px; }
    .chips { display: flex; flex-wrap: wrap; gap: 0.5rem; }
    .chip {
        font-size: 0.85rem; font-weight: 600; padding: 0.3rem 0.8rem;
        border-radius: 999px; background: rgba(128,128,128,0.15);
        border: 1px solid rgba(128,128,128,0.30);
    }

    .grid { display: grid; gap: 0.9rem; margin: 0.8rem 0 1.2rem 0; }
    .grid-5 { grid-template-columns: repeat(5, 1fr); }
    .grid-3 { grid-template-columns: repeat(3, 1fr); }
    @media (max-width: 1000px) {
        .grid-5, .grid-3 { grid-template-columns: repeat(2, 1fr); }
    }
    @media (max-width: 620px) {
        .grid-5, .grid-3 { grid-template-columns: 1fr; }
    }
    .card {
        border-radius: 12px; padding: 1rem 1rem 0.9rem 1rem;
        background: rgba(128,128,128,0.08);
        border: 1px solid rgba(128,128,128,0.25);
    }
    .card-icon { font-size: 1.6rem; margin-bottom: 0.3rem; }
    .card-title { font-weight: 700; font-size: 1.02rem; margin-bottom: 0.15rem; }
    .card-weight { font-size: 0.8rem; font-weight: 600; color: #4A9D7F; margin-bottom: 0.4rem; }
    .card-text { font-size: 0.9rem; opacity: 0.85; line-height: 1.45; }
    .card.limit { border-left: 4px solid #D9A21B; }

    .notice {
        border-radius: 10px; padding: 0.7rem 1rem; margin-bottom: 1rem;
        background: rgba(217,162,27,0.12); border: 1px solid rgba(217,162,27,0.40);
        font-size: 0.95rem;
    }

    .table-wrap { overflow-x: auto; margin-bottom: 0.6rem; }
    table.rank { width: 100%; border-collapse: collapse; font-size: 0.95rem; }
    table.rank th {
        text-align: left; padding: 0.6rem 0.7rem; font-size: 0.8rem;
        text-transform: uppercase; letter-spacing: 0.04em; opacity: 0.75;
        border-bottom: 2px solid rgba(128,128,128,0.35);
    }
    table.rank td { padding: 0.6rem 0.7rem; border-bottom: 1px solid rgba(128,128,128,0.18); }
    table.rank td.name { font-weight: 600; }
    table.rank tr:hover td { background: rgba(128,128,128,0.08); }

    .badge {
        display: inline-block; min-width: 3.4rem; text-align: center;
        padding: 0.2rem 0.6rem; border-radius: 999px; font-weight: 700; color: #FFFFFF;
    }
    .band-neutral { background: #3D7A63; }
    .legend { font-size: 0.85rem; opacity: 0.75; margin-bottom: 1rem; }

    .bars { margin: 0.4rem 0 1rem 0; }
    .bar-row { display: grid; grid-template-columns: 230px 1fr 90px; gap: 0.8rem;
               align-items: center; margin-bottom: 0.6rem; }
    .bar-label { font-weight: 600; font-size: 0.95rem; }
    .bar-label span { display: block; font-size: 0.75rem; font-weight: 500; opacity: 0.65; }
    .bar-track { height: 12px; border-radius: 999px; background: rgba(128,128,128,0.25); overflow: hidden; }
    .bar-fill { height: 100%; border-radius: 999px; background: linear-gradient(90deg, #2E9E6B, #4A9D7F); }
    .bar-value { font-size: 0.9rem; text-align: right; font-variant-numeric: tabular-nums; }
    @media (max-width: 700px) {
        .bar-row { grid-template-columns: 1fr; gap: 0.25rem; }
        .bar-value { text-align: left; }
    }

    button[data-baseweb="tab"] p { font-size: 1.05rem; font-weight: 600; }
    .stButton > button, .stDownloadButton > button {
        border-radius: 10px; font-weight: 600; padding: 0.5rem 1.2rem;
    }

    .slim-footer {
        margin-top: 2.5rem; padding: 1rem 0 0.5rem 0; text-align: center;
        font-size: 0.85rem; opacity: 0.7; border-top: 1px solid rgba(128,128,128,0.30);
    }
    </style>
    """,
    unsafe_allow_html=True,
)

if "results" not in st.session_state:
    st.session_state["results"] = None
if "uploader_key" not in st.session_state:
    st.session_state["uploader_key"] = 0


# ============= SIDEBAR =============
st.sidebar.header("Upload & Settings")
organism = st.sidebar.selectbox("Select organism", list(SUPPORTED_ORGANISMS.keys()))

st.sidebar.caption(
    "Choose the organism of your proteins. A wrong choice gives low conservation scores."
)

uploaded_files = st.sidebar.file_uploader(
    "Upload FASTA file(s)",
    type=["fasta", "fa", "faa"],
    accept_multiple_files=True,
    key=f"uploader_{st.session_state['uploader_key']}",
    help=(
        f"Protein sequences only. A file holds several proteins "
        f"(up to {MAX_PROTEINS} per run, up to {MAX_LENGTH} residues each)."
    ),
)
run_btn = st.sidebar.button("Run Analysis", type="primary", use_container_width=True)
reset_btn = st.sidebar.button("Reset", use_container_width=True)

if reset_btn:
    st.session_state["results"] = None
    st.session_state["uploader_key"] += 1
    st.rerun()


# ============= HERO =============
st.markdown(
    f"""
    <div class="hero">
        <h1>🧬 MemVax-Py</h1>
        <p class="tag">Rank pathogen protein candidates with five transparent computational
        criteria. Built for research prioritization across eight pathogens.</p>
        <div class="chips">
            <span class="chip">Version {APP_VERSION}</span>
            <span class="chip">5 modules</span>
            <span class="chip">8 pathogens</span>
            <span class="chip">26 benchmark antigens</span>
            <span class="chip">Retrospective benchmark</span>
        </div>
    </div>
    """,
    unsafe_allow_html=True,
)


# =============================================================================
# RUN ANALYSIS
# =============================================================================
if run_btn:
    if not uploaded_files:
        st.error("Please upload at least one FASTA file.")
    else:
        entries, problems = collect_proteins(uploaded_files)
        run_batch(entries, problems, organism)


# =============================================================================
# RESULTS AND INFORMATION TABS
# =============================================================================
tab_rank, tab_scores, tab_about = st.tabs(["Ranking", "Module scores", "About & limitations"])
results = st.session_state["results"]

with tab_rank:
    if results is None:
        st.markdown("#### How the score is built")
        st.markdown(module_cards_html(), unsafe_allow_html=True)
        st.markdown(
            "Upload protein FASTA files in the sidebar, select the source organism, and "
            "press Run Analysis."
        )
    else:
        df = results["df"]
        problems = results["problems"]

        st.markdown(
            "<div class='notice'>Ranking tool for research use. Not a prediction of vaccine "
            "success. See the About &amp; limitations tab.</div>",
            unsafe_allow_html=True,
        )

        m1, m2, m3 = st.columns(3)
        m1.metric("Proteins analyzed", len(df))
        m2.metric("Skipped", len(problems))
        top_name = html.escape(str(df.iloc[0]["Protein"]))
        m3.markdown(
            "<div style='font-size:0.85rem;opacity:0.75;'>Top-ranked protein</div>"
            f"<div style='font-size:1.15rem;font-weight:700;line-height:1.3;word-break:break-word;'>{top_name}</div>",
            unsafe_allow_html=True,)
        st.caption(f"Organism: {results['organism']}. Ranks are relative within this batch.")

        st.markdown("### Antigen Candidacy Ranking")
        st.markdown(ranking_table_html(df), unsafe_allow_html=True)
        st.markdown(
            "<div class='legend'>Scores rank proteins within one batch. They are not probabilities. "
            "In the benchmark, antigens averaged 78.4 and background proteins 67.1.</div>",
            unsafe_allow_html=True,
        )

        with st.expander("All details (signal peptide, TM-like regions, usable region)"):
            st.dataframe(df, width="stretch", hide_index=True)

        if problems:
            with st.expander(f"{len(problems)} item(s) skipped"):
                for problem in problems:
                    st.write(f"- {problem}")

        st.download_button(
            "Download results (CSV)",
            data=df.to_csv(index=False),
            file_name="memvax_results.csv",
            mime="text/csv",
        )

with tab_scores:
    if results is None:
        st.info("Run an analysis to see the module scores.")
    else:
        df = results["df"]

        st.markdown("### Score breakdown for one protein")
        chosen = st.selectbox("Protein", df["Protein"].tolist())
        chosen_row = df[df["Protein"] == chosen].iloc[0]
        st.markdown(
            f"<span class='badge band-neutral'>ACS {float(chosen_row['ACS']):.1f}</span>",
            unsafe_allow_html=True,
        )
        st.markdown(module_bars_html(chosen_row), unsafe_allow_html=True)

        st.markdown("### Module scores (each on a 0-25 scale)")
        st.dataframe(
            df[["Protein"] + list(MODULE_COLUMNS.values())],
            width="stretch",
            hide_index=True,
        )

        # Pair each weight with its column by name, not by position
        contributions = pd.DataFrame(
            {label_: df[column] * DISPLAY_WEIGHTS[label_] * 4
             for label_, column in MODULE_COLUMNS.items()}
        )
        contributions.index = df["Protein"]

        # Draw the chart only if it adds up to the real ACS
        gap = (contributions.sum(axis=1) - df["ACS"].to_numpy()).abs().max()
        if gap < 0.1:
            st.markdown("### How each module contributes to the ACS")
            st.bar_chart(contributions, horizontal=True)
            st.caption(
                "Each bar is the weighted contribution of a module (module score × weight × 4). "
                "The stack adds up to the ACS."
            )
        else:
            st.caption("Contribution chart unavailable: module contributions do not add up to the ACS.")

with tab_about:
    st.markdown("### How to read the score")
    st.markdown(
        "The ACS (0-100) combines five criteria on a common 0-25 scale with fixed, "
        "hand-specified weights. The weights are model-design choices. They were not fitted "
        "to the validation labels. The ACS ranks candidates. It is not a probability of vaccine "
        "success, protection, immunogenicity or safety."
    )
    st.markdown(module_cards_html(), unsafe_allow_html=True)

    st.markdown(f"### Retrospective benchmark (v{APP_VERSION})")
    st.markdown(
        "26 experimentally characterized antigens against 130 background proteins from eight pathogens."
    )
    bench = pd.DataFrame(
        {
            "Model": [
                "Full model",
                "Antigenicity alone",
                "Antigenicity alone, excluding near-identical IAPred training matches (10 antigens)",
                "Topology, host similarity, conservation, usable region (each alone)",
            ],
            "ROC-AUC": ["0.771", "0.878", "0.842", "0.46 to 0.57"],
            "95% CI": ["0.661 - 0.860", "0.773 - 0.958", "0.645 - 0.969",
                       "All four intervals include or touch 0.5"],
        }
    )
    st.dataframe(bench, width="stretch", hide_index=True)

    st.markdown("### Limitations")
    st.markdown(limitation_cards_html(), unsafe_allow_html=True)


# =============================================================================
# FOOTER
# =============================================================================
st.markdown(
    f"<div class='slim-footer'>MemVax-Py v{APP_VERSION} · Developed by Sana Aziz Sial · "
    "© 2026 · Computational predictions are for research and need experimental validation.</div>",
    unsafe_allow_html=True,
)