"""
app.py - Streamlit dashboard (Module 5)
=======================================

A small web page that shows the results of Modules 1-4: the dataset,
amino-acid composition, the alignment and conservation, and the tree.

The dashboard is **read-only**. It loads the files the pipeline already saved
and never downloads data, runs MAFFT, rebuilds the tree or writes files. If an
output is missing, it says which command creates it. Every number shown is
read from those files, nothing is typed in by hand.

Run from the project root:

    python -m streamlit run app.py

The helper functions are defined above ``main()`` and the page is only built
when Streamlit runs this file, so the tests can import the helpers directly.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st
from Bio.Align import MultipleSeqAlignment

from src.alignment import load_alignment
from src.fetch_sequences import PROJECT_ROOT
from src.phylogenetics import OUTGROUP, load_tree
from src.sequence_loader import load_dataset
from src.visualization import (
    SERIES,
    plot_composition_heatmap,
    plot_conservation,
    plot_identity_heatmap,
    plot_tree,
)

# Every file the dashboard reads, and the command that creates it.
REQUIRED_FILES = {
    "data/species_manifest.csv": "# restore data/species_manifest.csv: it is part of the project, not generated",
    "data/raw/beta_globin_raw.fasta": "python -m src.fetch_sequences",
    "data/raw/download_metadata.csv": "python -m src.fetch_sequences",
    "results/sequence_lengths.csv": "python -m src.sequence_analysis",
    "results/amino_acid_counts.csv": "python -m src.sequence_analysis",
    "results/amino_acid_percent.csv": "python -m src.sequence_analysis",
    "data/processed/beta_globin_aligned.fasta": "python -m src.alignment",
    "data/processed/alignment_info.json": "python -m src.alignment",
    "results/conservation_by_column.csv": "python -m src.alignment",
    "results/conserved_regions.csv": "python -m src.alignment",
    "results/pairwise_identity.csv": "python -m src.alignment",
    "results/beta_globin_nj_tree.nwk": "python -m src.phylogenetics",
    "results/tree_info.json": "python -m src.phylogenetics",
    "results/expected_groups.csv": "python -m src.phylogenetics",
    "results/robustness_checks.json": "python -m src.phylogenetics",
}
REFERENCE_SPECIES = "Human"
HIGHLIGHTS = {6: "sickle-cell site", 63: "UniProt: distal heme-iron binding residue",
              92: "UniProt: proximal heme-iron binding residue"}


# ---------------------------------------------------------------------------
# Loading (pure Python - tested without Streamlit)
# ---------------------------------------------------------------------------
def missing_outputs(root: Path = PROJECT_ROOT) -> list[tuple[str, str]]:
    """Return ``(file, command that creates it)`` for every required file that is missing."""
    return [(path, command) for path, command in REQUIRED_FILES.items() if not (Path(root) / path).exists()]


def outputs_stamp(root: Path = PROJECT_ROOT) -> tuple[float, ...]:
    """Modification times of all required files.

    Used as the cache key: if the pipeline is re-run while the app is open,
    the times change and the app reloads the new results instead of showing
    stale ones.
    """
    return tuple((Path(root) / path).stat().st_mtime for path in REQUIRED_FILES)


def load_results(root: Path = PROJECT_ROOT) -> dict:
    """Read every saved output into one dictionary."""
    root = Path(root)
    results = root / "results"
    return {
        "dataset": load_dataset(raw_dir=root / "data" / "raw"),
        "lengths": pd.read_csv(results / "sequence_lengths.csv"),
        "counts": pd.read_csv(results / "amino_acid_counts.csv", index_col="species_common"),
        "percent": pd.read_csv(results / "amino_acid_percent.csv", index_col="species_common"),
        "alignment": load_alignment(root / "data" / "processed" / "beta_globin_aligned.fasta"),
        "alignment_info": json.loads((root / "data" / "processed" / "alignment_info.json").read_text()),
        "columns": pd.read_csv(results / "conservation_by_column.csv", dtype={"human_position": "Int64"}),
        "regions": pd.read_csv(results / "conserved_regions.csv"),
        "identity": pd.read_csv(results / "pairwise_identity.csv", index_col=0),
        "tree": load_tree(results / "beta_globin_nj_tree.nwk"),
        "tree_info": json.loads((results / "tree_info.json").read_text()),
        "groups": pd.read_csv(results / "expected_groups.csv"),
        "robustness": json.loads((results / "robustness_checks.json").read_text()),
    }


# ---------------------------------------------------------------------------
# Small helpers that turn tables into what the page shows (tested)
# ---------------------------------------------------------------------------
def uniprot_url(accession: str) -> str:
    """Link to the UniProt entry page for an accession."""
    return f"https://www.uniprot.org/uniprotkb/{accession}/entry"


def dataset_table(dataset: pd.DataFrame) -> pd.DataFrame:
    """The species table shown on the Dataset tab."""
    return pd.DataFrame(
        {
            "Species": dataset["species_common"],
            "Scientific name": dataset["species_scientific"],
            "Class": dataset["taxon_class"],
            "Order": dataset["taxon_order"],
            "UniProt": dataset["accession"].map(uniprot_url),
            "Raw length": dataset["length_raw"],
            "Initiator Met removed": dataset["initiator_met_removed"],
            "Mature length": dataset["mature_length"],
            "Evidence": dataset["protein_existence"],
        }
    )


def overview_numbers(dataset: pd.DataFrame, columns: pd.DataFrame, groups: pd.DataFrame) -> dict:
    """Headline numbers for the Overview tab, all computed from the tables."""
    return {
        "species": len(dataset),
        "distinct_sequences": dataset["mature_sequence"].nunique(),
        "alignment_columns": len(columns),
        "fully_conserved": int(columns["fully_conserved"].sum()),
        "groups_recovered": int(groups["recovered"].sum()),
        "groups_checked": len(groups),
    }


def identical_groups(dataset: pd.DataFrame) -> list[list[str]]:
    """Groups of species whose mature chains are exactly identical (2 or more species each)."""
    groups = dataset.groupby("mature_sequence", sort=False)["species_common"].apply(list)
    return [species for species in groups if len(species) > 1]


def join_names(names: list[str]) -> str:
    """``["a", "b", "c"]`` -> ``"a, b and c"``."""
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def reference_offset(dataset: pd.DataFrame, species: str = REFERENCE_SPECIES) -> int:
    """How much to add to a mature-chain position to get the UniProt position.

    For human the mature chain starts at UniProt position 2, so the offset is 1
    (mature position 6 = UniProt position 7).
    """
    start = dataset.loc[dataset["species_common"] == species, "mature_chain_start"]
    return int(start.iloc[0]) - 1


def position_details(columns: pd.DataFrame, dataset: pd.DataFrame, human_position: int) -> tuple[pd.Series, pd.DataFrame]:
    """Everything about one human position: its column row and each species' residue.

    The lookup uses the ``human_position`` column, not the row number, so it
    stays correct after gaps. Raises ``KeyError`` for a position that does not
    exist.
    """
    match = columns[columns["human_position"] == human_position]
    if match.empty:
        raise KeyError(f"No alignment column for human position {human_position}")
    row = match.iloc[0]
    residues = pd.DataFrame(
        {"Species": dataset["species_common"].to_list(), "Residue": list(row["residues"])}
    )
    residues["Residue"] = residues["Residue"].replace("-", "– (gap)")
    return row, residues


def amino_acid_table(counts: pd.DataFrame, percent: pd.DataFrame, amino_acid: str) -> pd.DataFrame:
    """Count and percentage of one amino acid in every species (dataset order)."""
    return pd.DataFrame(
        {
            "Species": counts.index,
            "Count": counts[amino_acid].to_numpy(),
            "% of chain": percent[amino_acid].to_numpy(),
        }
    )


def alignment_text(
    alignment: MultipleSeqAlignment, names: dict[str, str], conserved: list[bool], width: int = 60
) -> str:
    """The alignment as plain text in blocks of ``width`` columns.

    Each block lists every species, then a line with ``*`` under the fully
    conserved columns. ``conserved`` must come from ``alignment.column_table``
    (one True/False per column), so the stars match the conservation table.
    """
    length = alignment.get_alignment_length()
    if len(conserved) != length:
        raise ValueError("Need one conserved flag per alignment column")
    label_width = max(len(name) for name in names.values()) + 2
    blocks = []
    for start in range(0, length, width):
        end = min(start + width, length)
        lines = [f"{'':{label_width}}columns {start + 1}-{end}"]
        for record in alignment:
            lines.append(f"{names.get(record.id, record.id):{label_width}}{str(record.seq)[start:end]}")
        lines.append(f"{'':{label_width}}" + "".join("*" if flag else " " for flag in conserved[start:end]))
        blocks.append("\n".join(lines))
    return "\n\n".join(blocks)


# ---------------------------------------------------------------------------
# Cached loading for the running app
# ---------------------------------------------------------------------------
@st.cache_resource(show_spinner="Loading results...")
def cached_results(stamp: tuple[float, ...]) -> dict:
    """Load results once per set of file times (see ``outputs_stamp``)."""
    return load_results()


@st.cache_resource(show_spinner="Drawing figures...")
def cached_figures(stamp: tuple[float, ...]) -> dict:
    """Draw the four figures once per set of file times."""
    data = cached_results(stamp)
    return {
        "counts": plot_composition_heatmap(data["counts"]),
        "identity": plot_identity_heatmap(data["identity"]),
        "conservation": plot_conservation(data["columns"], data["regions"]),
        "tree": plot_tree(data["tree"], data["tree_info"]["bootstrap_replicates"]),
    }


# ---------------------------------------------------------------------------
# The page
# ---------------------------------------------------------------------------
def show_overview(data: dict) -> None:
    numbers = overview_numbers(data["dataset"], data["columns"], data["groups"])
    st.subheader("What this project asks")
    st.markdown(
        "1. How do length and amino-acid composition differ between species?\n"
        "2. Which positions are identical in all species, and which vary?\n"
        "3. Does a tree built from beta-globin alone group the species as expected?"
    )
    cols = st.columns(5)
    cols[0].metric("Species", numbers["species"])
    same = identical_groups(data["dataset"])
    cols[1].metric("Distinct sequences", numbers["distinct_sequences"],
                   help="; ".join(f"{join_names(g)} have identical chains." for g in same) or None)
    cols[2].metric("Alignment columns", numbers["alignment_columns"])
    cols[3].metric("Fully conserved", numbers["fully_conserved"],
                   help="Alignment columns with the same amino acid in every species and no gap.")
    cols[4].metric("Groups recovered", f"{numbers['groups_recovered']} of {numbers['groups_checked']}",
                   help="Expected groups of species that the tree recovers (see the Tree tab).")

    columns, dataset = data["columns"], data["dataset"]
    st.subheader("Key observations")
    lines = [
        f"- **{numbers['fully_conserved']} of {numbers['alignment_columns']}** alignment columns are identical "
        f"in all {numbers['species']} sampled sequences."
    ]
    for position, label in HIGHLIGHTS.items():
        row, residues = position_details(columns, dataset, position)
        state = "identical in all species" if row["fully_conserved"] else (
            "varies: " + ", ".join(f"{r} in {(residues['Residue'] == r).sum()}"
                                   for r in residues["Residue"].value_counts().index)
        )
        lines.append(f"- Human position **{position}** ({label}): {state}.")
    recovered = data["groups"][data["groups"]["recovered"]]
    lines.append(
        "- Tree groups recovered: "
        + ", ".join(f"{g} ({s:g}%)" for g, s in zip(recovered["group"], recovered["bootstrap_support"]))
        + ". See the Tree tab for the ones that were not."
    )
    st.markdown("\n".join(lines))
    st.caption(
        f"Descriptive results for {numbers['species']} sequences. "
        "See *Methods & caveats* before drawing conclusions."
    )


def show_dataset(data: dict) -> None:
    dataset = data["dataset"]
    st.markdown(
        "Reviewed UniProtKB/Swiss-Prot entries, downloaded on "
        f"**{dataset['retrieved_on'].iloc[0]}** from release **{dataset['uniprot_release'].iloc[0]}**. "
        "All analyses use the **mature chain** (initiator methionine removed where UniProt says so)."
    )
    st.dataframe(
        dataset_table(dataset),
        hide_index=True,
        column_config={"UniProt": st.column_config.LinkColumn("UniProt", display_text=r"uniprotkb/(\w+)/")},
    )
    raw = PROJECT_ROOT / "data" / "raw" / "beta_globin_raw.fasta"
    st.download_button("Download raw FASTA", raw.read_bytes(), file_name=raw.name, mime="text/plain")


def show_composition(data: dict, figures: dict) -> None:
    st.pyplot(figures["counts"])
    st.subheader("One amino acid across species")
    amino_acid = st.selectbox("Amino acid", list(data["counts"].columns), index=list(data["counts"].columns).index("V"))
    table = amino_acid_table(data["counts"], data["percent"], amino_acid)
    left, right = st.columns([2, 3])
    left.dataframe(table, hide_index=True)
    right.bar_chart(table, x="Species", y="Count", color=SERIES, horizontal=True, sort=False)
    st.caption("One residue is about 0.7 percentage points of a ~146-residue chain, so compare counts.")


def show_alignment(data: dict, figures: dict) -> None:
    columns, dataset = data["columns"], data["dataset"]
    info = data["alignment_info"]
    st.markdown(f"Aligned with **{info['program']} {info['version']}**, method **{info['method']}**.")
    st.pyplot(figures["conservation"])

    st.subheader("Look up a position")
    max_position = int(columns["human_position"].max())
    position = st.number_input(
        f"Human position (mature-chain numbering, 1-{max_position})",
        min_value=1, max_value=max_position, value=6, step=1,
    )
    row, residues = position_details(columns, dataset, int(position))
    offset = reference_offset(dataset)
    st.markdown(
        f"Human position **{int(position)}** = UniProt position **{int(position) + offset}** = "
        f"alignment column **{int(row['column'])}**. "
        f"Fully conserved: **{'yes' if row['fully_conserved'] else 'no'}**. "
        f"Entropy: **{row['entropy_bits']:.2f} bits**. Gaps: **{int(row['n_gaps'])}**."
    )
    st.dataframe(residues.set_index("Species").T, hide_index=True)

    st.subheader("Conserved regions (at least 3 fully conserved columns in a row)")
    st.dataframe(
        data["regions"].rename(columns={
            "start_column": "First column", "end_column": "Last column", "length": "Length",
            "human_start": "First human position", "human_end": "Last human position", "sequence": "Sequence",
        }),
        hide_index=True,
    )

    with st.expander("Show the full alignment"):
        names = dict(zip(dataset["accession"], dataset["species_common"]))
        st.code(alignment_text(data["alignment"], names, columns["fully_conserved"].tolist()), language=None)
        st.caption("`*` marks fully conserved columns; `-` is a gap.")

    st.subheader("Pairwise identity")
    st.pyplot(figures["identity"])


def show_tree(data: dict, figures: dict) -> None:
    info = data["tree_info"]
    st.pyplot(figures["tree"])
    st.subheader("Does the tree recover the expected groups?")
    groups = data["groups"].rename(
        columns={
            "group": "Group", "source": "Source", "members": "Members", "recovered": "Recovered",
            "bootstrap_support": "Bootstrap support (%)", "percent_of_replicates": "% of replicate trees",
            "other_species_in_smallest_clade": "If not: also mixed in",
        }
    )
    st.dataframe(
        groups,
        hide_index=True,
        column_order=["Group", "Recovered", "Bootstrap support (%)", "% of replicate trees",
                      "If not: also mixed in", "Source", "Members"],
    )
    checks = data["robustness"]
    midpoint = (
        "Midpoint rooting would agree with this root."
        if checks["midpoint_root_matches_outgroup_root"]
        else f"Midpoint rooting would instead separate {join_names(checks['midpoint_root_separates'])} "
        "from all other species."
    )
    same = identical_groups(data["dataset"])
    identical = " ".join(
        f"{join_names(g)} have identical sequences, so their grouping is also not evidence." for g in same
    )
    st.info(
        f"**Rooting is an assumption.** The tree is rooted on {OUTGROUP} from known taxonomy, "
        f"so \"all other species\" form a group by construction. {midpoint} {identical}"
    )
    st.markdown(
        "Plain p-distance gives "
        + ("the same tree shape." if checks["p_distance_gives_same_tree_shape"] else "a different tree shape.")
    )
    st.markdown(
        f"Method: {info['distance']} ({info['distance_columns']}), {info['method']}, "
        f"{info['bootstrap_replicates']} bootstrap replicates (seed {info['bootstrap_seed']})."
    )
    tree_file = PROJECT_ROOT / "results" / "beta_globin_nj_tree.nwk"
    st.download_button("Download tree (Newick)", tree_file.read_bytes(), file_name=tree_file.name, mime="text/plain")


def show_methods(data: dict) -> None:
    dataset, info, tree = data["dataset"], data["alignment_info"], data["tree_info"]
    n_mammals = int((dataset["taxon_class"] == "Mammalia").sum())
    st.markdown(
        f"""
**Pipeline**

1. **Data:** {len(dataset)} reviewed UniProtKB/Swiss-Prot beta-globin entries (release
   {dataset['uniprot_release'].iloc[0]}), each checked against a SHA-256 checksum.
2. **Mature chains:** trimmed using UniProt's chain annotation.
3. **Alignment:** {info['program']} {info['version']}, {info['method']}.
4. **Conservation:** Shannon entropy per column (gaps count as a symbol); "fully conserved" = same
   amino acid in every species and no gap.
5. **Tree:** {tree['distance']}, {tree['method']}, rooted on {OUTGROUP} (an assumption from known
   taxonomy), {tree['bootstrap_replicates']} bootstrap replicates (seed {tree['bootstrap_seed']}).

**Cautions**

- This is a **gene tree** from one protein ({len(data['columns'])} alignment columns,
  {dataset['mature_sequence'].nunique()} distinct sequences). It need not match how the species
  are related.
- Mouse, frog and zebrafish have several beta-globin genes; the choice of entry is documented in
  `data/species_manifest.csv` and could change results.
- {n_mammals} of the {len(dataset)} species are mammals, so "conserved in all species" leans towards
  mammals.
- "Identical in all sampled sequences" does not prove a position is essential.
- Bootstrap support measures how consistently this data supports a group, not whether it is true.

**Re-create every result** (from the project folder):
"""
    )
    st.code(
        "python -m src.fetch_sequences --force   # only to re-download\n"
        "python -m src.sequence_loader\n"
        "python -m src.sequence_analysis\n"
        "python -m src.alignment\n"
        "python -m src.phylogenetics\n"
        "python -m src.visualization\n"
        "python -m pytest -v",
        language="bash",
    )


def main() -> None:
    st.set_page_config(page_title="Beta-Globin Comparative Analysis", layout="wide")
    st.title("Beta-Globin Comparative Bioinformatics Analysis")

    missing = missing_outputs()
    if missing:
        st.error("Some results have not been created yet. Run these commands from the project folder:")
        commands = list(dict.fromkeys(command for _, command in missing))
        st.code("\n".join(commands), language="bash")
        st.markdown("Missing files:\n" + "\n".join(f"- `{path}`" for path, _ in missing))
        st.stop()

    stamp = outputs_stamp()
    data = cached_results(stamp)
    figures = cached_figures(stamp)
    dataset = data["dataset"]
    st.caption(
        f"{len(dataset)} species · UniProt release {dataset['uniprot_release'].iloc[0]} · "
        f"{data['alignment_info']['program']} {data['alignment_info']['version']}"
    )

    tabs = st.tabs(["Overview", "Dataset", "Composition", "Alignment & conservation", "Tree", "Methods & caveats"])
    with tabs[0]:
        show_overview(data)
    with tabs[1]:
        show_dataset(data)
    with tabs[2]:
        show_composition(data, figures)
    with tabs[3]:
        show_alignment(data, figures)
    with tabs[4]:
        show_tree(data, figures)
    with tabs[5]:
        show_methods(data)


if __name__ == "__main__":
    main()
