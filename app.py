import os
import re
import shutil
import subprocess
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import yaml


# Flush deep results button
DEEP_RESULT_DIRS = ("results/raw", "results/qc", "results/align", "results/summary")


def flush_deep_results():
    """Deletes Deep Genomic pipeline outputs while leaving results/macro untouched."""
    removed_any = False
    for rel_dir in DEEP_RESULT_DIRS:
        if os.path.exists(rel_dir):
            shutil.rmtree(rel_dir)
            removed_any = True
    return removed_any


# --- NEIGHBOR-JOINING PHYLOGENETIC TREE ENGINE ---
def build_nj_tree(dist_df, root_label=None):
    """
    Builds a rooted phylogenetic tree from a symmetric pairwise distance DataFrame
    using the Saitou & Nei (1987) Neighbor-Joining algorithm.
    """
    labels = list(dist_df.index)
    n = len(labels)
    if n == 0:
        return None
    if n == 1:
        return {"name": labels[0], "length": 0.0, "children": [], "is_leaf": True}

    adj = {i: {} for i in range(n)}
    node_names = {i: labels[i] for i in range(n)}
    active = list(range(n))
    d = {
        (i, j): float(dist_df.iloc[i, j])
        for i in range(n)
        for j in range(n)
    }
    next_node = n
    last_edge = (0, 1, d.get((0, 1), 0.0))

    while len(active) > 2:
        r = len(active)
        row_sums = {i: sum(d[(i, k)] for k in active if k != i) for i in active}

        best_pair = None
        best_q = float("inf")
        for idx_i in range(r):
            i = active[idx_i]
            for idx_j in range(idx_i + 1, r):
                j = active[idx_j]
                q_val = (r - 2) * d[(i, j)] - row_sums[i] - row_sums[j]
                if q_val < best_q:
                    best_q = q_val
                    best_pair = (i, j)

        i, j = best_pair
        dij = d[(i, j)]
        limb_i = 0.5 * dij + (row_sums[i] - row_sums[j]) / (2.0 * (r - 2))
        limb_i = max(0.0, limb_i)
        limb_j = max(0.0, dij - limb_i)

        u = next_node
        next_node += 1
        adj[u] = {}
        node_names[u] = f"Internal_{u}"

        adj[u][i] = limb_i
        adj[i][u] = limb_i
        adj[u][j] = limb_j
        adj[j][u] = limb_j

        for k in active:
            if k not in (i, j):
                duk = max(0.0, 0.5 * (d[(i, k)] + d[(j, k)] - dij))
                d[(u, k)] = duk
                d[(k, u)] = duk
                d[(u, u)] = 0.0

        active.remove(i)
        active.remove(j)
        active.append(u)

    if len(active) == 2:
        u1, u2 = active[0], active[1]
        rem_dist = max(0.0, d.get((u1, u2), 0.0))
        adj[u1][u2] = rem_dist
        adj[u2][u1] = rem_dist
        last_edge = (u1, u2, rem_dist)

    def build_directed(curr, parent, branch_len):
        children = []
        for nbr, w in adj[curr].items():
            if nbr != parent:
                children.append(build_directed(nbr, curr, w))
        children.sort(key=lambda c: (0 if c["is_leaf"] else 1, c["sub_size"], c["name"]))
        sub_size = 1 if not children else sum(c["sub_size"] for c in children)
        return {
            "name": node_names.get(curr, str(curr)),
            "length": float(branch_len),
            "children": children,
            "is_leaf": len(children) == 0,
            "sub_size": sub_size,
        }

    if root_label and root_label in labels:
        root_idx = labels.index(root_label)
        nbr_idx, w = next(iter(adj[root_idx].items()))
        outgroup_node = {
            "name": root_label,
            "length": 0.0,
            "children": [],
            "is_leaf": True,
            "sub_size": 1,
        }
        ingroup_node = build_directed(nbr_idx, root_idx, w)
        return {
            "name": "Root",
            "length": 0.0,
            "children": [outgroup_node, ingroup_node],
            "is_leaf": False,
            "sub_size": n,
        }

    u1, u2, rem_dist = last_edge
    left_sub = build_directed(u1, u2, rem_dist / 2.0)
    right_sub = build_directed(u2, u1, rem_dist / 2.0)
    return {
        "name": "Root",
        "length": 0.0,
        "children": [left_sub, right_sub],
        "is_leaf": False,
        "sub_size": n,
    }


def tree_to_newick(tree_node):
    """Serializes a rooted tree dictionary into standard Newick (.nwk) format."""
    if tree_node is None:
        return ";"

    def _recurse(node):
        if not node["children"]:
            safe = re.sub(r"[:(),;\s]+", "_", str(node["name"]))
            return f"{safe}:{node['length']:.4f}"
        inner = ",".join(_recurse(c) for c in node["children"])
        return f"({inner}):{node['length']:.4f}"

    if not tree_node["children"]:
        safe = re.sub(r"[:(),;\s]+", "_", str(tree_node["name"]))
        return f"({safe}:{tree_node['length']:.4f});"
    return "(" + ",".join(_recurse(c) for c in tree_node["children"]) + ");"


def compute_phylogram_layout(tree_node):
    """Computes rectangular phylogram (x, y) coordinates and leaf order for Plotly."""
    leaf_order = []

    def _assign_coords(node, current_x):
        node["x"] = current_x
        if not node["children"]:
            node["y"] = float(len(leaf_order))
            leaf_order.append(node["name"])
        else:
            for c in node["children"]:
                _assign_coords(c, current_x + c["length"])
            node["y"] = sum(c["y"] for c in node["children"]) / len(node["children"])

    _assign_coords(tree_node, 0.0)

    x_lines, y_lines = [], []
    internal_x, internal_y = [], []
    leaf_nodes = []

    def _collect_segments(node):
        if not node["children"]:
            leaf_nodes.append(node)
            return
        internal_x.append(node["x"])
        internal_y.append(node["y"])
        child_ys = [c["y"] for c in node["children"]]
        x_lines.extend([node["x"], node["x"], None])
        y_lines.extend([min(child_ys), max(child_ys), None])
        for c in node["children"]:
            x_lines.extend([node["x"], c["x"], None])
            y_lines.extend([c["y"], c["y"], None])
            _collect_segments(c)

    _collect_segments(tree_node)
    return leaf_order, x_lines, y_lines, internal_x, internal_y, leaf_nodes


# --- THEME SWITCHER LOGIC ---
def set_theme(mode):
    os.makedirs(".streamlit", exist_ok=True)
    if mode == "Dark":
        theme_str = '[theme]\nbase="dark"\nprimaryColor="#00B4D8"\nbackgroundColor="#0E1117"\nsecondaryBackgroundColor="#262730"\ntextColor="#FAFAFA"\nfont="sans serif"'
    else:
        theme_str = '[theme]\nbase="light"\nprimaryColor="#00B4D8"\nbackgroundColor="#FFFFFF"\nsecondaryBackgroundColor="#F0F2F6"\ntextColor="#31333F"\nfont="sans serif"'

    with open(".streamlit/config.toml", "w") as f:
        f.write(theme_str)
    st.rerun()


current_mode = "Dark"
if os.path.exists(".streamlit/config.toml"):
    with open(".streamlit/config.toml", "r") as f:
        if 'base="light"' in f.read().replace(" ", ""):
            current_mode = "Light"

# Set up the webpage layout
st.set_page_config(page_title="Iostrack Dashboard", layout="wide")

# Place the theme buttons at the very top of the sidebar (visible in all modes)
st.sidebar.markdown("### 🌓 Appearance")
theme_col1, theme_col2 = st.sidebar.columns(2)
if theme_col1.button("🌙 Dark", key="theme_dark_btn", width="stretch"):
    if current_mode != "Dark":
        set_theme("Dark")
if theme_col2.button("☀️ Light", key="theme_light_btn", width="stretch"):
    if current_mode != "Light":
        set_theme("Light")
st.sidebar.markdown("---")

# MACRO DASHBOARD IMPLEMENTATION FOR MODE-SWITCHING
from macro_dashboard import run_macro_mode

app_mode = st.sidebar.radio(
    "🧭 Surveillance Mode",
    [
        "🧬 Deep Genomic Analysis (Full Pipeline)",
        "🌍 Macro-Epidemiological (Metadata-Only)",
    ],
    key="app_mode_radio",
)
if app_mode == "🌍 Macro-Epidemiological (Metadata-Only)":
    run_macro_mode()
    st.stop()

st.sidebar.markdown("---")
st.title("🧬 Iostrack: Pathogen Surveillance Dashboard")

# 1. Read current config to populate the sidebar
with open("config/config.yaml", "r") as f:
    config = yaml.safe_load(f) or {}

# 2. Build the interactive sidebar for config tuning
st.sidebar.header("⚙️ Pipeline Configuration")

data_source = st.sidebar.selectbox(
    "Data Source",
    ["NCBI", "ENA", "BV-BRC"],
    index=["NCBI", "ENA", "BV-BRC"].index(config.get("data_source", "NCBI")),
)
config["data_source"] = data_source


@st.cache_data
def load_pathogen_db(filepath="config/pathogens.csv"):
    curated = pd.DataFrame([
        {"Organism": "Severe acute respiratory syndrome coronavirus 2", "Taxon_ID": 2697049, "Default_Ref": "NC_045512", "Default_Min_Len": 28000, "Aliases": "SARS-CoV-2 COVID-19 Betacoronavirus pandemicum"},
        {"Organism": "Respiratory syncytial virus", "Taxon_ID": 11250, "Default_Ref": "NC_001781", "Default_Min_Len": 14000, "Aliases": "RSV Orthopneumovirus hominis Human orthopneumovirus"},
        {"Organism": "Alphainfluenzavirus influenzae", "Taxon_ID": 11320, "Default_Ref": "GCF_000865725.1", "Default_Min_Len": 800, "Aliases": "Influenza A virus Flu A H1N1 H3N2 H5N1"},
        {"Organism": "Betainfluenzavirus influenzae", "Taxon_ID": 11520, "Default_Ref": "GCF_000820495.2", "Default_Min_Len": 800, "Aliases": "Influenza B virus Flu B"},
        {"Organism": "Orthopoxvirus monkeypox", "Taxon_ID": 10244, "Default_Ref": "NC_063383", "Default_Min_Len": 45000, "Aliases": "Monkeypox virus Mpox MPXV"},
        {"Organism": "Orthoflavivirus zikaense", "Taxon_ID": 64320, "Default_Ref": "NC_012532", "Default_Min_Len": 10000, "Aliases": "Zika virus ZIKV"},
        {"Organism": "Orthoflavivirus denguei", "Taxon_ID": 12637, "Default_Ref": "NC_001477", "Default_Min_Len": 10000, "Aliases": "Dengue virus DENV"},
        {"Organism": "Orthoebolavirus zairense", "Taxon_ID": 186538, "Default_Ref": "NC_002549", "Default_Min_Len": 18000, "Aliases": "Zaire ebolavirus Ebola virus EBOV"},
        {"Organism": "Morbillivirus hominis", "Taxon_ID": 11234, "Default_Ref": "NC_001498", "Default_Min_Len": 15000, "Aliases": "Measles morbillivirus Measles virus"},
        {"Organism": "Human immunodeficiency virus 1", "Taxon_ID": 11676, "Default_Ref": "NC_001802", "Default_Min_Len": 8500, "Aliases": "HIV-1 Lentivirus humimdef1"},
    ])
    if os.path.exists(filepath):
        ext_df = pd.read_csv(filepath)
        for col in ["Default_Ref", "Default_Min_Len", "Aliases"]:
            if col not in ext_df.columns:
                ext_df[col] = ""
        combined = pd.concat([curated, ext_df], ignore_index=True)
        return combined.drop_duplicates(subset=["Organism"], keep="first")
    return curated


pathogen_df = load_pathogen_db()

# Initialize defaults so no variable is ever undefined
new_term = config.get("search_term", "")
ena_query = config.get("ena_query", "tax_tree(11250)")
bvbrc_query = config.get("bvbrc_query", "eq(taxon_id,11250)")
new_email = config.get("ncbi_email", "")
auto_ref = str(config.get("reference_accession") or "").strip() or "NC_001781"
auto_tax = str(config.get("ena_taxon", "11250"))
auto_len = int(config.get("min_length", 10000))

if "_saved_ref_acc" not in st.session_state:
    st.session_state["_saved_ref_acc"] = str(config.get("reference_accession") or "").strip() or auto_ref
if "_ref_widget_ver" not in st.session_state:
    st.session_state["_ref_widget_ver"] = 0

# Universal Search Mode: always default to "By Organism & Keyword" on a fresh page load,
# while preserving the active choice across Deep <-> Macro mode switches in the same session.
mode_options = ["By Organism & Keyword", "By Accession List", "Local FASTA Only"]
if "_saved_search_mode" not in st.session_state:
    st.session_state["_saved_search_mode"] = mode_options[0]

saved_mode = st.session_state["_saved_search_mode"]
search_mode = st.sidebar.radio(
    "Search Mode",
    mode_options,
    index=mode_options.index(saved_mode) if saved_mode in mode_options else 0,
)
st.session_state["_saved_search_mode"] = search_mode
config["search_mode"] = search_mode

if search_mode == "By Organism & Keyword":
    st.sidebar.markdown("### 1. Organism Selection")
    search_query = st.sidebar.text_input(
        "🔍 Search Database",
        value="",
        placeholder="Type name or synonym (e.g., 'SARS', 'severe acute', 'RSV')",
    )

    if search_query.strip():
        q = search_query.strip()
        mask = (
            pathogen_df["Organism"].astype(str).str.contains(q, case=False, na=False)
            | pathogen_df["Aliases"].astype(str).str.contains(q, case=False, na=False)
            | pathogen_df["Taxon_ID"].astype(str).str.contains(q, case=False, na=False)
        )
        filtered_df = pathogen_df[mask]
        organism_options = filtered_df["Organism"].tolist()[:100]

        if not organism_options:
            st.sidebar.warning(f"⚠️ No preset found matching **'{q}'**. Using it as a custom organism query.")
            organism_options = [q]
    else:
        organism_options = pathogen_df["Organism"].head(10).tolist()
        saved_org = config.get("organism", "Respiratory syncytial virus")
        if saved_org and saved_org not in organism_options:
            organism_options = [saved_org] + organism_options

    org_val = st.sidebar.selectbox("Select Organism", options=organism_options) or search_query.strip() or "Respiratory syncytial virus"

    selected_row = pathogen_df[pathogen_df["Organism"] == org_val]
    has_default_ref = False
    if not selected_row.empty:
        raw_ref = selected_row.iloc[0].get("Default_Ref", None)
        if pd.notna(raw_ref) and str(raw_ref).strip():
            auto_ref = str(raw_ref).strip()
            has_default_ref = True
        raw_tax = selected_row.iloc[0].get("Taxon_ID", "11250")
        auto_tax = str(int(float(raw_tax))) if pd.notna(raw_tax) and str(raw_tax).strip() else "11250"
        raw_len = selected_row.iloc[0].get("Default_Min_Len", None)
        auto_len = int(float(raw_len)) if pd.notna(raw_len) and str(raw_len).strip() else auto_len

    if "last_selected_org" not in st.session_state:
        st.session_state["last_selected_org"] = org_val
        if not str(st.session_state.get("_saved_ref_acc", "")).strip() and has_default_ref:
            st.session_state["_saved_ref_acc"] = auto_ref
            st.session_state["_ref_widget_ver"] += 1
    elif st.session_state["last_selected_org"] != org_val:
        st.session_state["last_selected_org"] = org_val
        if has_default_ref:
            st.session_state["_saved_ref_acc"] = auto_ref
            st.session_state["_ref_widget_ver"] += 1

    config["organism"] = org_val
    config["ena_taxon"] = auto_tax

    if data_source == "NCBI":
        type_val = st.sidebar.text_input("Sequence Type (Title Filter)", config.get("genome_type", ""))
        clean_org = str(org_val or "").strip().strip('"')
        clean_type = str(type_val or "").strip().strip('"')

        if clean_type:
            new_term = f'"{clean_org}"[Organism] AND "{clean_type}"[Title]'
        else:
            new_term = f'"{clean_org}"[Organism]'

        config["genome_type"] = type_val
        config["search_term"] = new_term
        st.sidebar.info(f"**NCBI Query:**\n`{new_term}`")

    elif data_source == "ENA":
        taxon_id = st.sidebar.text_input("Taxon ID (auto-filled from Organism)", value=auto_tax)
        ena_query = f"tax_tree({taxon_id.strip()})"
        config["ena_taxon"] = taxon_id.strip()
        config["ena_query"] = ena_query
        st.sidebar.info(f"**ENA Query:**\n`{ena_query}`")

    elif data_source == "BV-BRC":
        taxon_id = st.sidebar.text_input("Taxon ID (auto-filled from Organism)", value=auto_tax)
        bvbrc_query = f"eq(taxon_id,{taxon_id.strip()})"
        config["ena_taxon"] = taxon_id.strip()
        config["bvbrc_query"] = bvbrc_query
        st.sidebar.info(f"**BV-BRC Query:**\n`{bvbrc_query}`")

elif search_mode == "By Accession List":
    st.sidebar.markdown("### 1. Wild Isolate Accessions")
    acc_val = st.sidebar.text_area(
        "Accessions (comma, space, or newline separated)",
        config.get("accession_list", "OR287049, OR287050"),
        help="Enter NCBI/ENA nucleotide accessions (e.g. OR287049, MT291826) or assembly accessions (e.g. GCA_020736045.1).",
    )
    config["accession_list"] = acc_val
    raw_accs = [x.strip() for x in re.split(r"[,\s]+", str(acc_val)) if x.strip()]

    if data_source == "NCBI":
        new_term = " OR ".join([f"{a}[Accession]" for a in raw_accs]) if raw_accs else ""
        config["search_term"] = new_term
        st.sidebar.info(f"**NCBI Accession Query ({len(raw_accs)}):**\n`{new_term}`")
    elif data_source == "ENA":
        ena_accs = [re.sub(r"\.[0-9]+$", "", a) for a in raw_accs]
        ena_query = "(" + " OR ".join([f'accession="{a}"' for a in ena_accs]) + ")" if ena_accs else ""
        config["ena_query"] = ena_query
        st.sidebar.info(f"**ENA Accession Query ({len(ena_accs)}):**\n`{ena_query}`")
    elif data_source == "BV-BRC":
        bvbrc_accs = [re.sub(r"\.[0-9]+$", "", a) for a in raw_accs]
        bvbrc_query = "in(accession,(" + ",".join(bvbrc_accs) + "))" if bvbrc_accs else ""
        config["bvbrc_query"] = bvbrc_query
        st.sidebar.info(f"**BV-BRC Accession Query ({len(bvbrc_accs)}):**\n`{bvbrc_query}`")

else:
    st.sidebar.markdown("### 1. Local FASTA Isolates")
    st.sidebar.info("Upload one or more FASTA files below to align strictly local sequences against the baseline reference.")

if "uploader_key" not in st.session_state:
    st.session_state["uploader_key"] = 0

uploaded_fasta_files = st.sidebar.file_uploader(
    "📂 Upload Local Isolate FASTA(s)",
    type=["fasta", "fa", "fna"],
    accept_multiple_files=True,
    key=f"fasta_uploader_{st.session_state['uploader_key']}",
    help="Upload custom FASTA files (single or multi-FASTA). Works standalone in 'Local FASTA Only' mode or alongside database queries.",
)

# --- BASELINE REFERENCE SECTION ---
st.sidebar.markdown("### 2. Baseline Reference")

if search_mode == "By Organism & Keyword":
    if st.sidebar.button("🔍 Auto-Find Reference for Organism", width="stretch"):
        from Bio import Entrez

        Entrez.email = config.get("ncbi_email") or "test@example.com"
        try:
            with Entrez.esearch(db="assembly", term=f'"{config["organism"]}"[Organism] AND "latest refseq"[Filter]', retmax=5) as h:
                asm_res = Entrez.read(h)
            if asm_res["IdList"]:
                with Entrez.esummary(db="assembly", id=asm_res["IdList"][0]) as sh:
                    asm_sum = Entrez.read(sh)
                found_acc = asm_sum["DocumentSummarySet"]["DocumentSummary"][0]["AssemblyAccession"]
                st.session_state["_saved_ref_acc"] = found_acc
                st.session_state["_ref_widget_ver"] += 1
                st.sidebar.success(f"Found RefSeq Assembly: {found_acc}")
            else:
                with Entrez.esearch(db="nucleotide", term=f'"{config["organism"]}"[Organism] AND refseq[Filter]', retmax=5) as nh:
                    nuc_res = Entrez.read(nh)
                if nuc_res["IdList"]:
                    with Entrez.esummary(db="nucleotide", id=nuc_res["IdList"][0]) as nsh:
                        nuc_sum = Entrez.read(nsh)
                    found_acc = nuc_sum[0].get("Caption") or nuc_sum[0].get("AccessionVersion")
                    st.session_state["_saved_ref_acc"] = found_acc
                    st.session_state["_ref_widget_ver"] += 1
                    st.sidebar.success(f"Found RefSeq Nucleotide: {found_acc}")
                else:
                    st.sidebar.warning("No RefSeq reference found automatically. Please enter an accession manually.")
        except Exception as e:
            st.sidebar.error(f"Lookup failed: {e}")

ref_widget_key = f"ref_acc_input_{st.session_state['_ref_widget_ver']}"
ref_acc = st.sidebar.text_input(
    "Reference Accession",
    value=st.session_state["_saved_ref_acc"],
    key=ref_widget_key,
)
st.session_state["_saved_ref_acc"] = ref_acc
config["reference_accession"] = ref_acc

if data_source == "NCBI" or search_mode == "Local FASTA Only":
    new_email = st.sidebar.text_input("NCBI Email", config.get("ncbi_email", ""))

st.sidebar.markdown("---")
new_max = st.sidebar.slider("Max Sequences to Download", 1, 50, config.get("max_sequences", 15))

SELECTION_STRATEGIES = [
    "Newest First (Deterministic)",
    "Oldest First (Deterministic)",
    "Longest Sequences First",
    "Closest to Reference Length",
    "Newest + Best Alignment (Two-Stage)",
    "Fewest SNPs (Two-Stage)",
    "Random Sample (Reproducible Seed)",
]

saved_strategy = config.get("selection_strategy", SELECTION_STRATEGIES[0])
strategy_idx = SELECTION_STRATEGIES.index(saved_strategy) if saved_strategy in SELECTION_STRATEGIES else 0

selection_strategy = st.sidebar.selectbox(
    "🎯 Sequence Selection Strategy",
    options=SELECTION_STRATEGIES,
    index=strategy_idx,
    help=(
        "Controls how isolates are chosen when more sequences match than Max Sequences. "
        "Two-Stage modes fetch a 2x deterministic candidate pool, align with minimap2, "
        "and keep the top N isolates."
    ),
)

if selection_strategy == "Fewest SNPs (Two-Stage)":
    st.sidebar.caption(
        "⚠️ *Note: Ranking by fewest SNPs biases sampling toward older, reference-like strains "
        "and may exclude newer divergent lineages.*"
    )

random_seed = int(config.get("random_seed", 42))
if selection_strategy == "Random Sample (Reproducible Seed)":
    random_seed = st.sidebar.number_input(
        "🎲 Random Seed",
        min_value=0,
        max_value=999999,
        value=random_seed,
        step=1,
        help="Same seed + same database state produces the exact same random sample.",
    )

# --- ADVANCED PARAMETERS ---
st.sidebar.subheader("🔬 Advanced Parameters")

new_min_len = st.sidebar.number_input(
    "Minimum Length (bp)",
    value=int(config.get("min_length", auto_len)),
)

new_max_n = st.sidebar.slider(
    "Max Ambiguous Bases (N%)",
    0.0,
    10.0,
    float(config.get("max_ambiguous_n_percent", 1.0)),
    0.1,
)

align_options = {
    "Very Strict (<5% divergence)": "asm5",
    "Moderate (<10% divergence)": "asm10",
    "Relaxed (<20% divergence)": "asm20",
    "Highly Divergent / Short Segments (map-ont)": "map-ont",
}
current_preset = config.get("alignment_preset", "asm5")
current_label = [k for k, v in align_options.items() if v == current_preset]
default_idx = list(align_options.keys()).index(current_label[0]) if current_label else 0

align_choice = st.sidebar.selectbox("Alignment Stringency", list(align_options.keys()), index=default_idx)
new_align_preset = align_options[align_choice]

# 3 --- RUN & FLUSH BUTTONS ---
run_col, flush_col = st.sidebar.columns(2)
run_clicked = run_col.button("🚀 Run Pipeline", type="primary", width="stretch")

with flush_col.popover("🗑️ Flush", use_container_width=True):
    st.markdown("Are you sure you want to delete Deep Genomic files in `results/` and clear uploaded FASTA files?")
    if st.button("⚠️ Yes, Delete All", type="primary", width="stretch"):
        if os.path.exists("results"):
            flush_deep_results()  # Changed to prevent deletion of macro results
        if os.path.exists("config/local_upload.fasta"):
            os.remove("config/local_upload.fasta")
        config["local_fasta_path"] = ""
        with open("config/config.yaml", "w") as f:
            yaml.dump(config, f)
        st.session_state["uploader_key"] = st.session_state.get("uploader_key", 0) + 1
        st.rerun()

if "deep_auto_flush" not in st.session_state:
    st.session_state["deep_auto_flush"] = st.session_state.get("_saved_deep_auto_flush", False)

auto_flush_deep = st.sidebar.checkbox(
    "🗑️ Auto-flush previous results on Run",
    key="deep_auto_flush",
    help="Automatically deletes previous Deep Genomic outputs (raw, qc, align, summary) before launching Snakemake.",
)
st.session_state["_saved_deep_auto_flush"] = auto_flush_deep

if auto_flush_deep:
    st.sidebar.warning(
        "⚠️ **Auto-flush enabled:** Previous Deep Genomic outputs (`results/raw`, `qc`, `align`, `summary`) "
        "will be permanently deleted every time you click Run. Download any VCF/CSV/Newick files you need first."
    )

if run_clicked:
    config["reference_accession"] = ref_acc
    config["search_mode"] = search_mode
    config["search_term"] = new_term
    config["ena_query"] = ena_query
    config["bvbrc_query"] = bvbrc_query
    config["ncbi_email"] = new_email
    config["max_sequences"] = new_max
    config["min_length"] = new_min_len
    config["max_ambiguous_n_percent"] = new_max_n
    config["alignment_preset"] = new_align_preset
    config["selection_strategy"] = selection_strategy
    config["random_seed"] = int(random_seed)

    os.makedirs("config", exist_ok=True)
    local_fasta_path = "config/local_upload.fasta"
    if uploaded_fasta_files:
        with open(local_fasta_path, "wb") as out_f:
            for up_file in uploaded_fasta_files:
                content = up_file.getvalue()
                out_f.write(content)
                if not content.endswith(b"\n"):
                    out_f.write(b"\n")
        config["local_fasta_path"] = local_fasta_path
    else:
        if os.path.exists(local_fasta_path):
            os.remove(local_fasta_path)
        config["local_fasta_path"] = ""

    with open("config/config.yaml", "w") as f:
        yaml.safe_dump(config, f)

    if auto_flush_deep:
        flush_deep_results()

    with st.spinner("Running Iostrack Engine..."):
        result = subprocess.run(
            [
                "snakemake",
                "-s",
                "workflow/Snakefile",
                "-c",
                "4",
                "--use-conda",
                "--forceall",
            ],
            capture_output=True,
            text=True,
        )

        if result.returncode == 0:
            st.sidebar.success("✅ Pipeline finished successfully!")
        else:
            st.sidebar.error("❌ Pipeline failed. Check terminal for details.")
            st.sidebar.text(result.stderr)

# 4. The Main Results Dashboard
st.header("📊 Variant & Structural Analysis")

results_file = "results/summary/sample_report.csv"
splits_file = "results/summary/split_alignments.csv"
hotspot_file = "results/summary/snp_coordinates.csv"
genes_file = "results/summary/gene_features.csv"
vcf_file = "results/summary/variants.vcf"

if os.path.exists(results_file):
    df = pd.read_csv(results_file)

    if not df.empty:
        df = df.dropna(subset=["SNPs"])
        df = df.rename(columns={
            "Length_bp_x": "Length (bp)",
            "Length_bp": "Length (bp)",
        })

        snp_full_df = pd.DataFrame()
        if os.path.exists(hotspot_file):
            try:
                snp_full_df = pd.read_csv(hotspot_file)
                if not snp_full_df.empty:
                    snp_full_df["Accession"] = snp_full_df["Accession"].astype(str).str.strip()
            except pd.errors.EmptyDataError:
                snp_full_df = pd.DataFrame()

        genes_df = pd.DataFrame()
        if os.path.exists(genes_file):
            try:
                genes_df = pd.read_csv(genes_file)
            except pd.errors.EmptyDataError:
                genes_df = pd.DataFrame()

        total_ti = df["Transitions"].sum() if "Transitions" in df.columns else 0
        total_tv = df["Transversions"].sum() if "Transversions" in df.columns else 0
        cohort_titv = round(total_ti / total_tv, 2) if total_tv > 0 else float(total_ti)

        total_mis = df["Missense_SNPs"].sum() if "Missense_SNPs" in df.columns else 0
        total_syn = df["Synonymous_SNPs"].sum() if "Synonymous_SNPs" in df.columns else 0
        cohort_dnds = round(total_mis / total_syn, 2) if total_syn > 0 else float(total_mis)

        col1, col2, col3, col4, col5 = st.columns(5)
        col1.metric("Genomes Mapped", len(df))
        col2.metric("Average SNPs", round(df["SNPs"].mean(), 1) if not df.empty else 0)
        col3.metric("Max SNPs in a Sample", int(df["SNPs"].max()) if not df.empty else 0)
        col4.metric(
            "Cohort Ti/Tv Ratio",
            cohort_titv,
            help="Ratio of Transitions (A↔G, C↔T) to Transversions. Viral genomes typically show a strong transition bias (>2.0).",
        )
        col5.metric(
            "Missense / Syn Ratio",
            cohort_dnds,
            help=f"Ratio of amino-acid-altering SNPs ({total_mis}) to silent coding SNPs ({total_syn}) across the cohort.",
        )

        tab1, tab2, tab3 = st.tabs([
            "🧬 Whole Genome Overview",
            "✂️ Structural Segments & Splits",
            "🌳 Clade Clustering & Phylogenomics",
        ])

        local_accs = set()
        if "UpdateDate" in df.columns:
            local_accs = set(df.loc[df["UpdateDate"] == "Local", "Accession"].astype(str))

        current_source = config.get("data_source", "NCBI")

        def make_url(acc):
            if str(acc) in local_accs:
                return f"#local/{acc}"
            if current_source == "ENA":
                return f"https://www.ebi.ac.uk/ena/browser/view/{acc}"
            return f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}"

        with tab1:
            all_accessions = df["Accession"].astype(str).unique().tolist()
            selected_isolates = st.multiselect(
                "🔍 Filter Substitution Spectrum & Highlights by Isolate Accession (leave empty for Entire Cohort):",
                options=all_accessions,
                default=[],
            )

            filtered_snps = (
                snp_full_df[snp_full_df["Accession"].isin(selected_isolates)]
                if (selected_isolates and not snp_full_df.empty)
                else snp_full_df
            )

            chart_col1, chart_col2 = st.columns([3, 2])

            with chart_col1:
                st.subheader("Total Mutational Burden")
                plot_df = df[df["Accession"].isin(selected_isolates)] if selected_isolates else df
                hover_cols = [
                    c
                    for c in [
                        "UpdateDate", "Length (bp)", "Transitions", "Transversions", "Ti_Tv_Ratio",
                        "Missense_SNPs", "Synonymous_SNPs", "Missense_Syn_Ratio",
                        "Insertions", "Deletions", "Frameshift_Indels", "InFrame_Indels",
                    ]
                    if c in plot_df.columns
                ]

                fig = px.bar(
                    plot_df,
                    x="Accession",
                    y="SNPs",
                    color="GC_Percent",
                    hover_data=hover_cols,
                    title="Aggregated SNPs relative to Reference Genome",
                )
                st.plotly_chart(fig, width="stretch")

            with chart_col2:
                st.subheader("Substitution Spectrum (Ti/Tv)")
                if not filtered_snps.empty and "Mutation" in filtered_snps.columns:
                    sel_ti = (filtered_snps["Mut_Class"] == "Transition").sum()
                    sel_tv = (filtered_snps["Mut_Class"] == "Transversion").sum()
                    sel_ratio = round(sel_ti / sel_tv, 2) if sel_tv > 0 else float(sel_ti)
                    scope_label = f"{len(selected_isolates)} Selected Isolate(s)" if selected_isolates else "All Isolates"

                    spec_counts = (
                        filtered_snps.groupby(["Mutation", "Mut_Class"])
                        .size()
                        .reset_index(name="Count")
                        .sort_values("Count", ascending=False)
                    )
                    fig_spec = px.bar(
                        spec_counts,
                        x="Mutation",
                        y="Count",
                        color="Mut_Class",
                        color_discrete_map={"Transition": "#00B4D8", "Transversion": "#F72585"},
                        title=f"{scope_label} | Ti/Tv = {sel_ratio} ({sel_ti} Ti : {sel_tv} Tv)",
                    )
                    fig_spec.update_layout(xaxis_title="Base Substitution (Ref > Alt)", yaxis_title="Total Occurrences")
                    st.plotly_chart(fig_spec, width="stretch")
                else:
                    st.info("Re-run pipeline to populate substitution spectrum.")

            if not filtered_snps.empty and "Consequence" in filtered_snps.columns:
                func_col1, func_col2 = st.columns([2, 3])
                with func_col1:
                    st.subheader("Functional Consequences")
                    conseq_counts = (
                        filtered_snps.groupby(["Gene", "Consequence"])
                        .size()
                        .reset_index(name="SNPs")
                    )
                    fig_conseq = px.bar(
                        conseq_counts,
                        x="Gene",
                        y="SNPs",
                        color="Consequence",
                        color_discrete_map={
                            "Synonymous": "#2EC4B6",
                            "Missense": "#FF9F1C",
                            "Nonsense (Stop)": "#E71D36",
                            "Non-coding": "#8D99AE",
                        },
                        title="Coding vs. Non-Coding Burden by Viral Gene",
                    )
                    fig_conseq.update_layout(xaxis_title="Reference Viral Gene", yaxis_title="SNP Count", height=340)
                    st.plotly_chart(fig_conseq, width="stretch")

                with func_col2:
                    st.subheader("Top Recurrent Amino Acid Substitutions")
                    missense_only = filtered_snps[filtered_snps["Consequence"].isin(["Missense", "Nonsense (Stop)"])]
                    if not missense_only.empty:
                        top_aa = (
                            missense_only.groupby(["AA_Change", "Gene", "Product", "Mutation", "Consequence"])["Accession"]
                            .nunique()
                            .reset_index(name="Isolate_Count")
                            .sort_values("Isolate_Count", ascending=False)
                            .head(15)
                        )
                        top_aa["Cohort_Freq_%"] = ((top_aa["Isolate_Count"] / max(1, len(plot_df))) * 100).round(1)
                        st.dataframe(top_aa, width="stretch", height=300)
                    else:
                        st.info("No missense or nonsense amino acid changes detected in selection.")

            disp_df = plot_df.copy()
            disp_df["Accession"] = disp_df["Accession"].apply(make_url)

            st.dataframe(
                disp_df,
                width="stretch",
                column_config={"Accession": st.column_config.LinkColumn("Accession", display_text=r".*?[=/#]([^=/#]+)$")},
            )

            btn_col1, btn_col2, _ = st.columns([1, 1, 3])
            with btn_col1:
                st.download_button(
                    "⬇️ Download Aggregated CSV",
                    df.to_csv(index=False).encode("utf-8"),
                    "iostrack_aggregated.csv",
                    "text/csv",
                    width="stretch",
                )
            with btn_col2:
                if os.path.exists(vcf_file):
                    with open(vcf_file, "rb") as vf:
                        st.download_button(
                            "⬇️ Download Multi-Sample VCF",
                            vf.read(),
                            "iostrack_variants.vcf",
                            "text/vcf",
                            width="stretch",
                        )

        with tab2:
            if os.path.exists(splits_file):
                splits_df = pd.read_csv(splits_file)
                if not splits_df.empty:
                    splits_df["Accession"] = splits_df["Accession"].astype(str).str.strip()

                if not snp_full_df.empty:
                    snp_df = snp_full_df.copy()
                    st.subheader("🧬 Genomic Hotspot Map")

                    has_contigs = "Target_Contig" in snp_df.columns and "Contig" in genes_df.columns
                    contig_list = sorted(snp_df["Target_Contig"].dropna().unique().tolist()) if has_contigs else []

                    ctrl_col1, ctrl_col2, ctrl_col3 = st.columns([2, 2, 1])
                    with ctrl_col1:
                        view_mode = st.radio(
                            "Visualization Style",
                            ["🔥 2D Heatmap (Best for 10+ genomes)", "📊 Faceted Bar Chart (Detailed per-isolate view)"],
                            horizontal=True,
                        )
                    with ctrl_col2:
                        if len(contig_list) > 1:
                            selected_contig = st.selectbox(
                                "Reference Contig / Segment",
                                ["All Contigs (Concatenated View)"] + contig_list,
                            )
                        else:
                            selected_contig = contig_list[0] if contig_list else "All"
                    with ctrl_col3:
                        show_genes = st.checkbox("🧬 Overlay CDS", value=True)

                    plot_genes_df = genes_df.copy()
                    plot_splits_df = splits_df.copy()

                    if has_contigs and len(contig_list) > 1:
                        if selected_contig != "All Contigs (Concatenated View)":
                            snp_df = snp_df[snp_df["Target_Contig"] == selected_contig].copy()
                            plot_genes_df = plot_genes_df[plot_genes_df["Contig"] == selected_contig].copy()
                            if "Target_Contig" in plot_splits_df.columns:
                                plot_splits_df = plot_splits_df[plot_splits_df["Target_Contig"] == selected_contig].copy()
                            snp_df["Plot_Pos"] = snp_df["Target_Pos"]
                        else:
                            all_ctgs = sorted(
                                set(contig_list)
                                | (set(plot_genes_df["Contig"].dropna().unique()) if not plot_genes_df.empty else set())
                            )
                            ctg_offsets = {}
                            current_offset = 0
                            gap = 150
                            for ctg in all_ctgs:
                                ctg_offsets[ctg] = current_offset
                                max_snp = snp_df[snp_df["Target_Contig"] == ctg]["Target_Pos"].max() if not snp_df[snp_df["Target_Contig"] == ctg].empty else 0
                                max_gene = plot_genes_df[plot_genes_df["Contig"] == ctg]["End"].max() if not plot_genes_df[plot_genes_df["Contig"] == ctg].empty else 0
                                max_split = (
                                    plot_splits_df[plot_splits_df["Target_Contig"] == ctg]["Target_End"].max()
                                    if ("Target_Contig" in plot_splits_df.columns and not plot_splits_df[plot_splits_df["Target_Contig"] == ctg].empty)
                                    else 0
                                )
                                ctg_len = int(max(max_snp + 1, max_gene, max_split, 100))
                                current_offset += ctg_len + gap

                            snp_df["Plot_Pos"] = snp_df.apply(
                                lambda r: int(r["Target_Pos"]) + ctg_offsets.get(r["Target_Contig"], 0), axis=1
                            )
                            if not plot_genes_df.empty:
                                plot_genes_df["Start"] = plot_genes_df.apply(
                                    lambda r: int(r["Start"]) + ctg_offsets.get(r["Contig"], 0), axis=1
                                )
                                plot_genes_df["End"] = plot_genes_df.apply(
                                    lambda r: int(r["End"]) + ctg_offsets.get(r["Contig"], 0), axis=1
                                )
                    else:
                        snp_df["Plot_Pos"] = snp_df["Target_Pos"]

                    max_genome_pos = int(max(
                        snp_df["Plot_Pos"].max() + 1 if not snp_df.empty else 100,
                        plot_genes_df["End"].max() if not plot_genes_df.empty else 0,
                        plot_splits_df["Target_End"].max() if (not plot_splits_df.empty and selected_contig != "All Contigs (Concatenated View)") else 0,
                    ))
                    num_bins = st.slider(
                        "🔍 Heatmap Resolution (Number of Genomic Windows)",
                        min_value=30,
                        max_value=300,
                        value=120,
                        step=30,
                        help="Increase to 180–300 windows to separate small adjacent genes like the 228-bp SARS-CoV-2 E gene.",
                    )
                    bin_edges = [int(i * max_genome_pos / num_bins) for i in range(num_bins + 1)]
                    for i in range(1, len(bin_edges)):
                        if bin_edges[i] <= bin_edges[i - 1]:
                            bin_edges[i] = bin_edges[i - 1] + 1
                    all_window_mids = [int((bin_edges[i] + bin_edges[i + 1]) / 2) for i in range(num_bins)]

                    bins = pd.cut(snp_df["Plot_Pos"], bins=bin_edges, labels=all_window_mids, include_lowest=True)
                    snp_df["Window"] = bins.astype(float).fillna(0).astype(int)

                    binned_df = snp_df.groupby(["Accession", "Window"]).size().reset_index(name="SNPs")
                    num_accessions = max(1, len(binned_df["Accession"].unique()))

                    x_label = (
                        "Concatenated Genome Position Across Segments (bp)"
                        if selected_contig == "All Contigs (Concatenated View)"
                        else f"Reference Position on {selected_contig} (bp)"
                    )

                    if "Heatmap" in view_mode:
                        st.markdown("Each row is an isolate and each column is a genomic window. **Darker red cells** reveal shared mutation hotspots across the cohort.")

                        heatmap_matrix = (
                            binned_df.pivot(index="Accession", columns="Window", values="SNPs")
                            .reindex(columns=all_window_mids, fill_value=0)
                            .fillna(0)
                        )

                        fig_map = px.imshow(
                            heatmap_matrix,
                            labels=dict(x=x_label, y="Isolate Accession", color="SNPs"),
                            color_continuous_scale="Reds",
                            aspect="auto",
                            title="SNP Density & Frequency Across Reference Genome",
                        )
                        fig_map.update_layout(height=max(450, 180 + (num_accessions * 24)))
                        fig_map.update_xaxes(tickformat="d")
                    else:
                        st.markdown("This chart divides the reference genome into windows. **Bar height** and **darker red colors** indicate hyper-mutated genomic regions for each isolate.")

                        safe_spacing = min(0.03, 0.5 / max(1, num_accessions - 1))

                        fig_map = px.bar(
                            binned_df,
                            x="Window",
                            y="SNPs",
                            color="SNPs",
                            facet_row="Accession",
                            facet_row_spacing=safe_spacing,
                            color_continuous_scale="Reds",
                            title="SNP Density & Frequency Across Reference Genome",
                        )
                        fig_map.update_layout(
                            xaxis_title=x_label,
                            height=280 + (num_accessions * 80),
                        )
                        fig_map.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
                        fig_map.update_xaxes(tickformat="d", range=[0, max_genome_pos])

                    if show_genes and not plot_genes_df.empty:
                        group_cols = ["Contig", "Gene"] if "Contig" in plot_genes_df.columns else ["Gene"]
                        raw_genes = (
                            plot_genes_df.groupby(group_cols, as_index=False, sort=False)
                            .agg({"Start": "min", "End": "max", "Product": "first"})
                            .sort_values(["Start", "End"], ascending=[True, False])
                        )

                        merged_intervals = []
                        for _, row in raw_genes.iterrows():
                            s, e, g = int(row["Start"]), int(row["End"]), str(row["Gene"])
                            if not merged_intervals:
                                merged_intervals.append({"Start": s, "End": e, "Genes": [g]})
                            else:
                                prev = merged_intervals[-1]
                                overlap = min(prev["End"], e) - max(prev["Start"], s)
                                shorter_len = max(1, min(prev["End"] - prev["Start"], e - s))

                                if overlap > 0:
                                    if (overlap / shorter_len) >= 0.20:
                                        prev["End"] = max(prev["End"], e)
                                        if g not in prev["Genes"]:
                                            prev["Genes"].append(g)
                                    else:
                                        mid_split = int((max(prev["Start"], s) + min(prev["End"], e)) / 2)
                                        prev["End"] = mid_split
                                        merged_intervals.append({"Start": mid_split + 1, "End": e, "Genes": [g]})
                                else:
                                    merged_intervals.append({"Start": s, "End": e, "Genes": [g]})

                        fill_palette = ["rgba(0, 180, 216, 0.14)", "rgba(247, 37, 133, 0.10)"]
                        line_palette = ["rgba(0, 180, 216, 0.85)", "rgba(247, 37, 133, 0.85)"]
                        badge_palette = ["#0077B6", "#C9184A"]
                        y_shifts = [2, 18, 34]

                        for idx, g_row in enumerate(merged_intervals):
                            g_start = g_row["Start"]
                            g_end = g_row["End"]
                            g_mid = int((g_start + g_end) / 2)
                            label_text = "/".join(g_row["Genes"])

                            fig_map.add_vrect(
                                x0=g_start,
                                x1=g_end,
                                fillcolor=fill_palette[idx % 2],
                                layer="above",
                                line_width=1.5,
                                line_dash="dot",
                                line_color=line_palette[idx % 2],
                            )

                            fig_map.add_annotation(
                                x=g_mid,
                                y=1.0,
                                xref="x",
                                yref="paper",
                                text=f"<b>{label_text}</b>",
                                showarrow=False,
                                yshift=y_shifts[idx % 3],
                                font=dict(size=11, color="#FFFFFF"),
                                bgcolor=badge_palette[idx % 2],
                                borderpad=3,
                                opacity=0.92,
                            )

                        fig_map.update_layout(margin=dict(t=95))

                    st.plotly_chart(fig_map, width="stretch")

                    if show_genes and not genes_df.empty:
                        with st.expander("📖 View Reference Viral Gene (CDS) Coordinates Table"):
                            st.dataframe(genes_df, width="stretch")

                    st.markdown("---")

                    if "Mutation" in snp_full_df.columns and not splits_df.empty:
                        st.subheader("🔬 Segment, Viral Gene & Window Ti/Tv Inspector")
                        st.markdown("Inspect the transition/transversion signature and coding impact inside a specific **viral gene (CDS)**, **aligned segment (chunk)**, or custom **coordinate window**.")

                        insp_col1, insp_col2 = st.columns([1, 2])

                        with insp_col1:
                            filter_modes = ["By Alignment Segment (Chunk)", "By Genomic Coordinate Window (bp)"]
                            if not genes_df.empty:
                                filter_modes.insert(0, "By Viral Gene (CDS)")

                            chunk_mode = st.radio("Filter Mode", filter_modes)

                            if chunk_mode == "By Viral Gene (CDS)":
                                if "Contig" in genes_df.columns:
                                    genes_df["Gene_Label"] = (
                                        genes_df["Contig"].astype(str) + " | " + genes_df["Gene"].astype(str)
                                        + " (" + genes_df["Product"].astype(str) + " | "
                                        + genes_df["Start"].astype(str) + "–" + genes_df["End"].astype(str) + " bp)"
                                    )
                                else:
                                    genes_df["Gene_Label"] = (
                                        genes_df["Gene"].astype(str) + " (" + genes_df["Product"].astype(str)
                                        + " | " + genes_df["Start"].astype(str) + "–" + genes_df["End"].astype(str) + " bp)"
                                    )
                                chosen_gene_label = st.selectbox("Select Reference Viral Gene:", genes_df["Gene_Label"].tolist())
                                gene_row = genes_df[genes_df["Gene_Label"] == chosen_gene_label].iloc[0]

                                gene_isolates = st.multiselect(
                                    "Filter Gene by Isolate (optional):",
                                    options=splits_df["Accession"].unique().tolist(),
                                    default=[],
                                )
                                chunk_snps = snp_full_df[
                                    (snp_full_df["Target_Pos"] + 1 >= int(gene_row["Start"]))
                                    & (snp_full_df["Target_Pos"] + 1 <= int(gene_row["End"]))
                                ]
                                if "Contig" in gene_row and "Target_Contig" in chunk_snps.columns:
                                    chunk_snps = chunk_snps[chunk_snps["Target_Contig"] == gene_row["Contig"]]
                                if gene_isolates:
                                    chunk_snps = chunk_snps[chunk_snps["Accession"].isin(gene_isolates)]
                                chunk_title = f"Gene {gene_row['Gene']} ({gene_row['Start']}–{gene_row['End']} bp)"

                            elif chunk_mode == "By Alignment Segment (Chunk)":
                                contig_prefix = (splits_df["Target_Contig"].astype(str) + " | ") if "Target_Contig" in splits_df.columns else ""
                                splits_df["Segment_Label"] = (
                                    splits_df["Accession"] + " | " + contig_prefix + "Ref: "
                                    + splits_df["Target_Start"].astype(str) + "–"
                                    + splits_df["Target_End"].astype(str) + " bp ("
                                    + splits_df["Strand"].astype(str) + ")"
                                )
                                seg_options = ["All Aligned Segments"] + splits_df["Segment_Label"].tolist()
                                chosen_seg = st.selectbox("Select Alignment Chunk:", seg_options)

                                if chosen_seg == "All Aligned Segments":
                                    chunk_snps = snp_full_df
                                    chunk_title = "All Segments"
                                else:
                                    seg_row = splits_df[splits_df["Segment_Label"] == chosen_seg].iloc[0]
                                    chunk_snps = snp_full_df[
                                        (snp_full_df["Accession"] == seg_row["Accession"])
                                        & (snp_full_df["Target_Pos"] >= seg_row["Target_Start"])
                                        & (snp_full_df["Target_Pos"] <= seg_row["Target_End"])
                                    ]
                                    if "Target_Contig" in seg_row and "Target_Contig" in chunk_snps.columns:
                                        chunk_snps = chunk_snps[chunk_snps["Target_Contig"] == seg_row["Target_Contig"]]
                                    chunk_title = chosen_seg
                            else:
                                min_pos = int(splits_df["Target_Start"].min())
                                max_pos = int(splits_df["Target_End"].max())
                                coord_range = st.slider(
                                    "Reference Coordinate Window (bp):",
                                    min_value=min_pos,
                                    max_value=max(min_pos + 1, max_pos),
                                    value=(min_pos, max_pos),
                                    step=100,
                                )
                                chunk_isolates = st.multiselect(
                                    "Filter Window by Isolate (optional):",
                                    options=splits_df["Accession"].unique().tolist(),
                                    default=[],
                                )
                                chunk_snps = snp_full_df[
                                    (snp_full_df["Target_Pos"] >= coord_range[0])
                                    & (snp_full_df["Target_Pos"] <= coord_range[1])
                                ]
                                if chunk_isolates:
                                    chunk_snps = chunk_snps[chunk_snps["Accession"].isin(chunk_isolates)]
                                chunk_title = f"Window {coord_range[0]:,}–{coord_range[1]:,} bp"

                            c_ti = int((chunk_snps["Mut_Class"] == "Transition").sum()) if not chunk_snps.empty else 0
                            c_tv = int((chunk_snps["Mut_Class"] == "Transversion").sum()) if not chunk_snps.empty else 0
                            c_ratio = round(c_ti / c_tv, 2) if c_tv > 0 else float(c_ti)

                            m_col1, m_col2, m_col3 = st.columns(3)
                            m_col1.metric("Selection Ti/Tv", c_ratio)
                            m_col2.metric("Transitions", c_ti)
                            m_col3.metric("Transversions", c_tv)

                            if "Consequence" in chunk_snps.columns:
                                c_mis = int(chunk_snps["Consequence"].isin(["Missense", "Nonsense (Stop)"]).sum())
                                c_syn = int((chunk_snps["Consequence"] == "Synonymous").sum())
                                c_dnds = round(c_mis / c_syn, 2) if c_syn > 0 else float(c_mis)
                                k_col1, k_col2, k_col3 = st.columns(3)
                                k_col1.metric("Missense/Syn", c_dnds)
                                k_col2.metric("Missense", c_mis)
                                k_col3.metric("Synonymous", c_syn)

                        with insp_col2:
                            if not chunk_snps.empty:
                                chunk_spec = (
                                    chunk_snps.groupby(["Mutation", "Mut_Class"])
                                    .size()
                                    .reset_index(name="Count")
                                    .sort_values("Count", ascending=False)
                                )
                                fig_chunk_spec = px.bar(
                                    chunk_spec,
                                    x="Mutation",
                                    y="Count",
                                    color="Mut_Class",
                                    color_discrete_map={"Transition": "#00B4D8", "Transversion": "#F72585"},
                                    title=f"Substitution Spectrum: {chunk_title}",
                                )
                                fig_chunk_spec.update_layout(
                                    xaxis_title="Base Substitution (Ref > Alt)",
                                    yaxis_title="Occurrences in Selection",
                                    height=340,
                                )
                                st.plotly_chart(fig_chunk_spec, width="stretch")
                            else:
                                st.info("No SNPs found inside the selected gene/chunk/window.")
                        with st.expander("🧬 Single-Nucleotide & Codon-Level Mutation Table (1-Based Coordinates)", expanded=False):
                            if not chunk_snps.empty:
                                single_nt_df = chunk_snps.copy()
                                single_nt_df["Position_1Based"] = single_nt_df["Target_Pos"] + 1
                                nt_cols = [
                                    c
                                    for c in [
                                        "Accession", "Target_Contig", "Position_1Based",
                                        "Mutation", "Mut_Class", "Gene", "Consequence",
                                        "Codon_Change", "AA_Change", "Product",
                                    ]
                                    if c in single_nt_df.columns
                                ]
                                st.dataframe(
                                    single_nt_df[nt_cols].sort_values(["Position_1Based", "Accession"]),
                                    width="stretch",
                                    height=320,
                                )
                            else:
                                st.info("No SNPs in current selection.")
                        st.markdown("---")

                st.subheader("✂️ Alignment Segments & Coordinate Data")
                st.markdown("This table shows the exact Reference `Target` and Isolate `Query` start/end coordinates for every mapped segment. Secondary overlapping alignments have been filtered out.")

                disp_splits = splits_df.copy()
                disp_splits["Accession"] = disp_splits["Accession"].apply(make_url)

                cols_to_show = [
                    c
                    for c in [
                        "Accession", "Target_Contig", "Target_Start", "Target_End",
                        "Query_Start", "Query_End", "Strand",
                        "SNPs", "Transitions", "Transversions", "Ti_Tv_Ratio",
                        "Missense_SNPs", "Synonymous_SNPs", "Noncoding_SNPs",
                        "Insertions", "Deletions", "Frameshift_Indels", "InFrame_Indels",
                    ]
                    if c in disp_splits.columns
                ]
                st.dataframe(
                    disp_splits[cols_to_show],
                    width="stretch",
                    column_config={"Accession": st.column_config.LinkColumn("Accession", display_text=r".*?[=/#]([^=/#]+)$")},
                )
                st.download_button(
                    "⬇️ Download Coordinate CSV",
                    splits_df.drop(columns=["Segment_Label"], errors="ignore").to_csv(index=False).encode("utf-8"),
                    "iostrack_coordinates.csv",
                    "text/csv",
                )

            st.markdown("---")
            st.subheader("🧬 Coding & Noncoding Indel Explorer")
            indel_path = "results/summary/indel_coordinates.csv"
            if os.path.exists(indel_path):
                try:
                    indel_df = pd.read_csv(indel_path)
                except pd.errors.EmptyDataError:
                    indel_df = pd.DataFrame()

                if not indel_df.empty:
                    col_i1, col_i2 = st.columns(2)
                    sel_indel_conseq = col_i1.multiselect(
                        "Filter by Indel Consequence",
                        options=sorted(indel_df["Consequence"].dropna().unique()),
                        default=sorted(indel_df["Consequence"].dropna().unique()),
                    )
                    sel_indel_gene = col_i2.multiselect(
                        "Filter by Gene (Indels)",
                        options=sorted(indel_df["Gene"].dropna().unique()),
                        default=sorted(indel_df["Gene"].dropna().unique()),
                    )
                    filt_indels = indel_df[
                        indel_df["Consequence"].isin(sel_indel_conseq)
                        & indel_df["Gene"].isin(sel_indel_gene)
                    ]
                    st.dataframe(filt_indels, width="stretch")
                else:
                    st.info("No insertions or deletions detected across the aligned isolates.")
            else:
                st.info("Re-run pipeline to generate indel consequence classifications.")

        with tab3:
            st.subheader("🌳 Neighbor-Joining Phylogenetic Tree & Clade Clustering")
            st.markdown(
                "Constructs an evolutionary **Neighbor-Joining (NJ) phylogram** and **pairwise SNP distance matrix** "
                "from exact single-nucleotide differences across the cohort."
            )

            if not snp_full_df.empty and len(df) >= 2:
                clust_col1, clust_col2, clust_col3 = st.columns([1, 1, 1])
                with clust_col1:
                    include_ref = st.checkbox("Root Tree & Matrix with Reference Genome", value=True)
                with clust_col2:
                    tip_color_mode = st.selectbox(
                        "🎨 Color Tree Tips By:",
                        [
                            "Total SNP Burden",
                            "Specific Mutation (Genotype)",
                            "Sample Origin (Local vs. Database)",
                        ],
                    )
                with clust_col3:
                    max_dist_thresh = st.slider(
                        "🔍 Outbreak Link Threshold (Max Pairwise SNPs):",
                        min_value=0,
                        max_value=int(max(50, df["SNPs"].max() * 2)),
                        value=min(25, int(max(10, df["SNPs"].median()))),
                        help="Isolate pairs differing by fewer than this many SNPs are listed in the Linked Pairs table below.",
                    )

                chosen_mut_label = None
                carriers_set = set()
                if tip_color_mode == "Specific Mutation (Genotype)":
                    snp_full_df["Mut_Label"] = (
                        snp_full_df["Gene"].astype(str)
                        + " | "
                        + snp_full_df["AA_Change"].astype(str)
                        + " ("
                        + (snp_full_df["Target_Pos"] + 1).astype(str)
                        + " "
                        + snp_full_df["Mutation"].astype(str)
                        + ")"
                    )
                    mut_freq_order = (
                        snp_full_df["Mut_Label"]
                        .value_counts()
                        .index.tolist()
                    )
                    chosen_mut_label = st.selectbox(
                        "🧬 Select Mutation to Highlight on Phylogenetic Tree:",
                        options=mut_freq_order,
                    )
                    carriers_set = set(
                        snp_full_df.loc[snp_full_df["Mut_Label"] == chosen_mut_label, "Accession"].astype(str)
                    )

                sample_names = df["Accession"].astype(str).tolist()
                if include_ref:
                    ref_label = f"REF ({config.get('reference_accession', 'Ref')})"
                    sample_names = [ref_label] + sample_names
                else:
                    ref_label = None

                snp_sets = {s: set() for s in sample_names}
                for _, s_row in snp_full_df.iterrows():
                    acc = str(s_row["Accession"])
                    ctg = str(s_row.get("Target_Contig", "Ref"))
                    if acc in snp_sets:
                        snp_sets[acc].add(((ctg, int(s_row["Target_Pos"])), str(s_row["Alt_Base"])))

                n_samp = len(sample_names)
                dist_matrix = pd.DataFrame(0, index=sample_names, columns=sample_names)

                for i in range(n_samp):
                    for j in range(i + 1, n_samp):
                        s1, s2 = sample_names[i], sample_names[j]
                        diff_loci = snp_sets[s1].symmetric_difference(snp_sets[s2])
                        pos_count = len({locus for locus, _ in diff_loci})
                        dist_matrix.loc[s1, s2] = pos_count
                        dist_matrix.loc[s2, s1] = pos_count

                # Build Neighbor-Joining tree and extract clade-ordered leaf list
                nj_tree = build_nj_tree(dist_matrix, root_label=ref_label)
                newick_str = tree_to_newick(nj_tree)
                ordered_samples, x_lines, y_lines, int_x, int_y, leaf_nodes = compute_phylogram_layout(nj_tree)

                dist_matrix = dist_matrix.loc[ordered_samples, ordered_samples]

                # Render Interactive Rectangular Neighbor-Joining Phylogram
                snp_lookup = dict(zip(df["Accession"].astype(str), df["SNPs"].astype(int)))
                if ref_label:
                    snp_lookup[ref_label] = 0

                fig_tree = go.Figure()
                fig_tree.add_trace(
                    go.Scatter(
                        x=x_lines,
                        y=y_lines,
                        mode="lines",
                        line=dict(color="#8D99AE", width=2),
                        hoverinfo="skip",
                        showlegend=False,
                    )
                )
                fig_tree.add_trace(
                    go.Scatter(
                        x=int_x,
                        y=int_y,
                        mode="markers",
                        marker=dict(size=5, color="#8D99AE"),
                        hoverinfo="skip",
                        showlegend=False,
                    )
                )

                max_x = max((lf["x"] for lf in leaf_nodes), default=1.0)
                x_pad = max(1.5, max_x * 0.22)

                if tip_color_mode == "Total SNP Burden":
                    tip_x = [lf["x"] for lf in leaf_nodes]
                    tip_y = [lf["y"] for lf in leaf_nodes]
                    tip_names = [lf["name"] for lf in leaf_nodes]
                    tip_snps = [snp_lookup.get(lf["name"], 0) for lf in leaf_nodes]
                    hover_texts = [
                        f"<b>{lf['name']}</b><br>Patristic Dist from Root: {lf['x']:.1f} SNPs<br>Total SNPs vs. Ref: {snp_lookup.get(lf['name'], 0)}"
                        for lf in leaf_nodes
                    ]
                    fig_tree.add_trace(
                        go.Scatter(
                            x=tip_x,
                            y=tip_y,
                            mode="markers+text",
                            text=[f"  {n}" for n in tip_names],
                            textposition="middle right",
                            hovertext=hover_texts,
                            hoverinfo="text",
                            marker=dict(
                                size=11,
                                color=tip_snps,
                                colorscale="Viridis",
                                showscale=True,
                                colorbar=dict(title="SNPs"),
                                line=dict(width=1, color="#FFFFFF"),
                            ),
                            showlegend=False,
                        )
                    )
                else:
                    groups = {}
                    for lf in leaf_nodes:
                        nm = lf["name"]
                        if ref_label and nm == ref_label:
                            grp = "Baseline Reference"
                        elif tip_color_mode == "Specific Mutation (Genotype)":
                            grp = "Carries Mutation" if nm in carriers_set else "Wild-Type (Absent)"
                        else:
                            grp = "Local FASTA Upload" if nm in local_accs else f"{current_source} Database"
                        groups.setdefault(grp, []).append(lf)

                    palette = {
                        "Baseline Reference": "#00B4D8",
                        "Carries Mutation": "#F72585",
                        "Wild-Type (Absent)": "#2EC4B6",
                        "Local FASTA Upload": "#FF9F1C",
                        f"{current_source} Database": "#2EC4B6",
                    }
                    for grp_name, grp_leaves in groups.items():
                        fig_tree.add_trace(
                            go.Scatter(
                                x=[lf["x"] for lf in grp_leaves],
                                y=[lf["y"] for lf in grp_leaves],
                                mode="markers+text",
                                name=grp_name,
                                text=[f"  {lf['name']}" for lf in grp_leaves],
                                textposition="middle right",
                                hovertext=[
                                    f"<b>{lf['name']}</b><br>Group: {grp_name}<br>Patristic Dist: {lf['x']:.1f} SNPs<br>Total SNPs vs. Ref: {snp_lookup.get(lf['name'], 0)}"
                                    for lf in grp_leaves
                                ],
                                hoverinfo="text",
                                marker=dict(
                                    size=11,
                                    color=palette.get(grp_name, "#00B4D8"),
                                    line=dict(width=1, color="#FFFFFF"),
                                ),
                            )
                        )

                fig_tree.update_layout(
                    title="Neighbor-Joining Rectangular Phylogram (Branch Length = Nucleotide Substitutions)",
                    xaxis_title="Evolutionary Distance (Substitutions / SNPs from Root)",
                    yaxis=dict(showticklabels=False, showgrid=False, zeroline=False, autorange="reversed"),
                    xaxis=dict(range=[-max(0.2, max_x * 0.03), max_x + x_pad], zeroline=False),
                    height=max(440, 160 + (n_samp * 28)),
                    margin=dict(l=20, r=40, t=50, b=40),
                    legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1),
                )
                st.plotly_chart(fig_tree, width="stretch")

                st.markdown("---")
                st.subheader("🔥 Clade-Ordered Pairwise SNP Distance Matrix")
                fig_dist = px.imshow(
                    dist_matrix,
                    labels=dict(x="Isolate", y="Isolate", color="Pairwise SNPs"),
                    color_continuous_scale="Viridis",
                    aspect="auto",
                    title="Pairwise SNP Distance Matrix (Ordered by Neighbor-Joining Tree Clades)",
                )
                fig_dist.update_layout(height=max(480, 180 + (n_samp * 22)))
                st.plotly_chart(fig_dist, width="stretch")

                st.markdown("---")
                pair_col1, pair_col2 = st.columns([1, 1])

                with pair_col1:
                    st.subheader(f"🔗 Closely Linked Isolate Pairs (≤ {max_dist_thresh} SNPs)")
                    pairs_list = []
                    for i in range(len(ordered_samples)):
                        for j in range(i + 1, len(ordered_samples)):
                            s1, s2 = ordered_samples[i], ordered_samples[j]
                            if ref_label and (s1 == ref_label or s2 == ref_label):
                                continue
                            d = int(dist_matrix.loc[s1, s2])
                            if d <= max_dist_thresh:
                                shared = len(snp_sets[s1].intersection(snp_sets[s2]))
                                pairs_list.append({
                                    "Isolate_1": s1,
                                    "Isolate_2": s2,
                                    "Pairwise_SNP_Distance": d,
                                    "Shared_SNPs": shared,
                                })
                    pairs_df = pd.DataFrame(pairs_list)
                    if not pairs_df.empty:
                        pairs_df = pairs_df.sort_values("Pairwise_SNP_Distance", ascending=True)
                        st.dataframe(pairs_df, width="stretch", height=300)
                    else:
                        st.info(f"No isolate pairs found within ≤ {max_dist_thresh} SNPs. Increase the threshold slider above.")

                with pair_col2:
                    st.subheader("📌 Clade-Defining / High-Frequency SNPs")
                    loci_cols = [c for c in ["Target_Contig", "Target_Pos", "Mutation", "Gene", "Consequence", "AA_Change"] if c in snp_full_df.columns]
                    core_snps = (
                        snp_full_df.groupby(loci_cols)["Accession"]
                        .nunique()
                        .reset_index(name="Isolates_With_SNP")
                        .sort_values("Isolates_With_SNP", ascending=False)
                        .head(20)
                    )
                    core_snps["Target_Pos"] = core_snps["Target_Pos"] + 1
                    core_snps["Cohort_Freq_%"] = ((core_snps["Isolates_With_SNP"] / len(df)) * 100).round(1)
                    st.dataframe(core_snps, width="stretch", height=300)

                dl_col1, dl_col2, _ = st.columns([1, 1, 2])
                with dl_col1:
                    st.download_button(
                        "⬇️ Download Newick Tree (.nwk)",
                        newick_str.encode("utf-8"),
                        "iostrack_phylogeny.nwk",
                        "text/plain",
                        width="stretch",
                    )
                with dl_col2:
                    st.download_button(
                        "⬇️ Download Pairwise Distance Matrix CSV",
                        dist_matrix.to_csv().encode("utf-8"),
                        "iostrack_pairwise_snp_distance.csv",
                        "text/csv",
                        width="stretch",
                    )
            else:
                st.info("At least 2 mapped genomes with SNP coordinates are required to compute pairwise clustering.")

            st.markdown("---")
            st.subheader("🌍 Spatiotemporal & Geographic Spread")

            spatiotemporal_df = df.copy()
            has_spatiotemporal = (
                "Collection_Date" in spatiotemporal_df.columns
                or "Country" in spatiotemporal_df.columns
            )

            if has_spatiotemporal:
                geo_col1, geo_col2 = st.columns(2)

                with geo_col1:
                    st.markdown("##### 📈 Epidemic Timeline (Collection Dates)")
                    if "Collection_Date" in spatiotemporal_df.columns:
                        spatiotemporal_df["Clean_Date"] = pd.to_datetime(
                            spatiotemporal_df["Collection_Date"], format="mixed", errors="coerce"
                        )
                        valid_dates = spatiotemporal_df.dropna(subset=["Clean_Date"]).sort_values("Clean_Date")
                    else:
                        valid_dates = pd.DataFrame()

                    if not valid_dates.empty:
                        time_view = st.radio(
                            "Timeline Scale",
                            [
                                "Continuous Daily (Show Empty Days)",
                                "Active Days Only (Compact)",
                                "Monthly Bins",
                            ],
                            horizontal=True,
                            key="time_scale_radio",
                        )

                        if time_view == "Monthly Bins":
                            timeline_counts = (
                                valid_dates.groupby(valid_dates["Clean_Date"].dt.to_period("M"))
                                .size()
                                .reset_index(name="Isolate_Count")
                            )
                            timeline_counts["Clean_Date"] = timeline_counts["Clean_Date"].astype(str)
                            x_col, x_title, axis_type = "Clean_Date", "Collection Month", "category"

                        elif time_view == "Active Days Only (Compact)":
                            timeline_counts = (
                                valid_dates["Clean_Date"]
                                .dt.strftime("%Y-%m-%d")
                                .value_counts()
                                .reset_index(name="Isolate_Count")
                            )
                            timeline_counts.columns = ["Clean_Date", "Isolate_Count"]
                            timeline_counts = timeline_counts.sort_values("Clean_Date")
                            x_col, x_title, axis_type = "Clean_Date", "Active Collection Dates", "category"

                        else:
                            daily_series = valid_dates["Clean_Date"].dt.normalize().value_counts().sort_index()
                            min_d, max_d = daily_series.index.min(), daily_series.index.max()
                            if (max_d - min_d).days <= 1825:
                                full_range = pd.date_range(min_d, max_d, freq="D")
                                daily_series = daily_series.reindex(full_range, fill_value=0)
                            timeline_counts = daily_series.reset_index()
                            timeline_counts.columns = ["Clean_Date", "Isolate_Count"]
                            x_col, x_title, axis_type = "Clean_Date", "Calendar Date (Empty Days Preserved)", "date"

                        fig_time = px.bar(
                            timeline_counts,
                            x=x_col,
                            y="Isolate_Count",
                            title="Isolates Collected / Reported Over Time",
                            labels={x_col: x_title, "Isolate_Count": "Number of Isolates"},
                        )
                        fig_time.update_xaxes(type=axis_type)
                        st.plotly_chart(fig_time, width="stretch")
                    else:
                        st.info("No parseable collection dates available for the current cohort.")

                with geo_col2:
                    st.markdown("##### 🗺️ Geographic Distribution (Country)")
                    if "Country" in spatiotemporal_df.columns and not spatiotemporal_df["Country"].dropna().empty:
                        country_counts = (
                            spatiotemporal_df["Country"]
                            .fillna("Unknown")
                            .astype(str)
                            .value_counts()
                            .reset_index(name="Count")
                        )
                        country_counts.columns = ["Country", "Count"]

                        fig_map = px.pie(
                            country_counts,
                            names="Country",
                            values="Count",
                            title="Isolates by Country / Region",
                            hole=0.4,
                        )
                        st.plotly_chart(fig_map, width="stretch")
                    else:
                        st.info("No geographic country tags found in current metadata.")
            else:
                data = config.get("data_source", "NCBI")
                st.info(f"Spatiotemporal metadata fields require re-running the fetch step with {data}.")
    else:
        st.warning("The pipeline ran, but no sequences aligned successfully.")
else:
    st.info("No results found. Adjust parameters and click 'Run Pipeline'.")
