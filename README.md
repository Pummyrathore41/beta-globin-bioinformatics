# Beta-Globin Comparative Bioinformatics Analysis

A small, fully reproducible bioinformatics project comparing the beta-globin
protein across 11 vertebrate species, from zebrafish to humans. It downloads
curated sequences from UniProt, measures length and composition, aligns them
with MAFFT, finds conserved positions, builds a bootstrapped evolutionary tree,
and shows everything in a Streamlit dashboard.

**Built with:** Python · Biopython · pandas · NumPy · Matplotlib · MAFFT · Streamlit · pytest

- 📄 **Scientific report:** [`report/scientific_report.md`](report/scientific_report.md)
- 🔧 **Function-by-function reference:** [`docs/module_reference.md`](docs/module_reference.md)

![Neighbour-joining tree of beta-globin](results/figures/phylogenetic_tree.png)

---

## Key results

All numbers below are computed by the code from the frozen dataset. Full
details, figures and caveats are in the
[scientific report](report/scientific_report.md).

- **Length:** mature beta-globin chains are 145-147 amino acids long in all 11
  species.
- **Conservation:** 40 of 147 alignment columns (27.2%) are identical in all 11
  sequences. They include both histidines that UniProt annotates as the heme
  iron's binding residues (human positions 63 and 92). The sickle-cell
  position (human position 6) is **not** conserved: Glu in 8 species, Ala in
  mouse and zebrafish, His in frog.
- **Similarity to human:** from 100% (chimpanzee, identical) and 94.5%
  (macaque) down to 51.4% (zebrafish) and 45.5% (frog).
- **Tree:** mammals (99.7% bootstrap support), primates (89.0%) and amniotes
  (79.5%) are recovered. The order among the non-primate mammals is weakly
  supported. One expected group, Laurasiatheria (dog + hoofed mammals),
  appears in only 0.4% of bootstrap replicates because this gene puts dog with
  the primates.
- **Caveat:** this is one gene and 10 distinct sequences. The tree is a *gene*
  tree and the results are descriptive.

---

## The biological question

**Hemoglobin** carries oxygen in red blood cells. Adult human hemoglobin is
made of two alpha-globin and two beta-globin chains, each holding an
oxygen-binding heme group. **Beta-globin** (gene *HBB*) is a classic protein
for comparative study:

- **It matters medically.** Replacing glutamate with valine at position 6 of the
  mature chain produces sickle-cell hemoglobin. UniProt records this as variant
  VAR_002865 (E→V at UniProt position 7).
- **It is shared by jawed vertebrates.** The oxygen-transport hemoglobins of
  jawless fishes evolved independently (Hoffmann et al., 2010), and Antarctic
  icefishes have no hemoglobin at all (Ruud, 1954). So this project samples
  jawed vertebrates.
- **It is short and well studied**, so results can be checked by eye and
  against UniProt's annotations.

**Research questions**

1. How do length and amino-acid composition differ between species?
2. Which positions are identical in all species, and which vary?
3. Does a tree built from beta-globin alone group the species as expected?

> **Numbering.** UniProt counts the initiator methionine as position 1, but it
> is removed in the mature human protein. This project uses **mature-chain
> numbering** (sickle-cell site = 6) unless it says otherwise; the UniProt
> number is one higher for human.

---

## Quick start

Requires **Python 3.11** and **MAFFT** (tested with Python 3.11.15 and
MAFFT v7.526).

```bash
cd beta-globin-bioinformatics
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
brew install mafft            # macOS with Homebrew; other systems: see MAFFT's install guide
```

Re-create every result from the frozen raw data:

```bash
python -m src.sequence_loader     # check raw data, trim to mature chains
python -m src.sequence_analysis   # length and composition tables
python -m src.alignment           # MAFFT alignment and conservation tables
python -m src.phylogenetics       # tree with bootstrap support
python -m src.visualization       # figures
```

Open the dashboard and run the tests:

```bash
python -m streamlit run app.py    # opens http://localhost:8501; stop with Ctrl+C
python -m pytest -v
```

> Always run tools as `python -m ...`. This works even when the folder path
> contains spaces, which can break the plain `pytest` or `pip` commands. The
> first time, Streamlit may ask for an email address in the terminal. It is
> optional: press Enter to skip.

To download the data again from UniProt (this overwrites `data/raw/`):
`python -m src.fetch_sequences --force`.

---

## Pipeline

| Step | Command | Reads | Writes |
|---|---|---|---|
| 1. Download | `python -m src.fetch_sequences` | `data/species_manifest.csv`, UniProt | `data/raw/` |
| 2. Load and trim | `python -m src.sequence_loader` | `data/raw/` | `data/processed/beta_globin_mature.fasta` |
| 2. Statistics | `python -m src.sequence_analysis` | `data/raw/` | length and composition tables in `results/` |
| 3. Align | `python -m src.alignment` | mature FASTA | alignment in `data/processed/`, conservation tables in `results/` |
| 4. Tree | `python -m src.phylogenetics` | alignment | tree, distances, group checks, robustness checks in `results/` |
| 4. Figures | `python -m src.visualization` | result tables, tree | `results/figures/*.png` |
| 5. Dashboard | `python -m streamlit run app.py` | everything above (read-only) | nothing |

Only step 1 uses the internet. Every later step reads saved files, so the
analysis can be repeated offline with identical results.

---

## Project structure

```
beta-globin-bioinformatics/
├── data/
│   ├── species_manifest.csv          which species and UniProt entries to use
│   ├── raw/
│   │   ├── beta_globin_raw.fasta     downloaded sequences, never edited
│   │   └── download_metadata.csv     provenance and checksum for each sequence
│   └── processed/
│       ├── beta_globin_mature.fasta  mature chains (input for MAFFT)
│       ├── beta_globin_aligned.fasta MAFFT alignment
│       └── alignment_info.json       MAFFT version and options
├── src/
│   ├── __init__.py
│   ├── fetch_sequences.py            Module 1: download from UniProt
│   ├── sequence_loader.py            Module 2: read, check and trim sequences
│   ├── sequence_analysis.py          Module 2: length and composition
│   ├── alignment.py                  Module 3: MAFFT and conservation
│   ├── phylogenetics.py              Module 4: distance tree and bootstrap
│   └── visualization.py              Module 4: figures
├── app.py                            Module 5: Streamlit dashboard
├── results/
│   ├── sequence_lengths.csv, amino_acid_counts.csv,
│   │   amino_acid_percent.csv, amino_acid_variation.csv
│   ├── conservation_by_column.csv, conserved_regions.csv, pairwise_identity.csv
│   ├── distance_matrix.csv, beta_globin_nj_tree.nwk, tree_info.json,
│   │   expected_groups.csv, robustness_checks.json
│   └── figures/                      four PNG figures
├── report/
│   └── scientific_report.md          the scientific report
├── docs/
│   └── module_reference.md           every function and test, explained
├── notebooks/
│   └── exploratory_analysis.ipynb    scratch space for interactive exploration
├── tests/
│   ├── fixtures/uniprot_annotations_2026_04.tsv
│   ├── test_dataset.py, test_fetch_sequences.py, test_analysis.py,
│   │   test_alignment.py, test_phylogenetics.py, test_visualization.py,
│   │   test_app.py
├── .streamlit/config.toml            dashboard settings
├── pytest.ini                        test settings
├── requirements.txt                  Python packages and versions
├── .gitignore
└── README.md
```

### Role of every file

| File | Role |
|---|---|
| `data/species_manifest.csv` | The single list of species in the study: names, NCBI taxon ID, class, order, UniProt accession, and why that entry was chosen. |
| `data/raw/beta_globin_raw.fasta` | The sequences exactly as UniProt sent them. Never edited by hand. |
| `data/raw/download_metadata.csv` | Per sequence: accession, version, UniProt release, download date, source URL, lengths, mature-chain boundaries and a SHA-256 checksum. |
| `data/processed/` | Mature chains, the MAFFT alignment and the MAFFT settings. Always regenerable from `data/raw/`. |
| `src/fetch_sequences.py` | Downloads sequences and annotations, cross-checks them, writes `data/raw/`. The only module that uses the internet. |
| `src/sequence_loader.py` | Reads the raw FASTA with Biopython, verifies every checksum, trims to the mature chain, writes the mature FASTA. |
| `src/sequence_analysis.py` | Length and amino-acid composition tables. |
| `src/alignment.py` | Runs MAFFT, checks it changed no residue, scores conservation per column, finds conserved regions, computes pairwise identity. |
| `src/phylogenetics.py` | Poisson-corrected distances, neighbour-joining tree, rooting, bootstrap, expected-group checks, robustness checks. |
| `src/visualization.py` | The four figures. Each plot function returns a figure, so the dashboard reuses them. |
| `app.py` | Read-only Streamlit dashboard with six tabs. Every number shown is computed from the saved results. |
| `results/` | All result tables, the tree, method records and figures. |
| `report/scientific_report.md` | Introduction, methods, results, discussion, limitations and references. |
| `docs/module_reference.md` | What every function does and what every test checks. |
| `notebooks/exploratory_analysis.ipynb` | A scratch space for interactive exploration (currently an introduction only). Tested code lives in `src/`. |
| `tests/` | The automated tests (see [Testing](#testing)). `fixtures/` holds one saved UniProt response used to test the download code offline. |
| `.streamlit/config.toml` | Light theme (the figures have light backgrounds), no usage statistics sent to Streamlit, and the dashboard reachable only from this computer. |
| `pytest.ini` | Lets tests import `src`, and registers the optional `network` test marker. |
| `requirements.txt` | Exact package versions; installing from it was tested in a fresh environment. |

---

## Data source

Sequences come from **UniProtKB/Swiss-Prot** (<https://www.uniprot.org>),
retrieved through its REST API:

- **Reviewed.** Every Swiss-Prot entry is checked by a curator. All 11 entries
  used here are reviewed.
- **Versioned.** Each entry has a stable accession (e.g. `P68871`) and a
  sequence version, so changes can be detected.
- **Annotated.** UniProt records whether the initiator methionine is removed
  and where the mature chain starts and ends. This project relies on that
  annotation.
- **Open.** The API needs no account, and the data are licensed CC BY 4.0.

NCBI Protein is a valid alternative. UniProt was preferred because:

- every entry used is manually reviewed and annotated with its mature chain;
- NCBI's E-utilities ask every client to send an email address.

If you fetch the same proteins from NCBI, the checksums in
`data/raw/download_metadata.csv` let you check whether the sequences are
identical.

### The dataset

Downloaded on **2026-11-26** from **UniProt release 2026_04**.

| Species | Scientific name | Group | UniProt | Raw length | Initiator Met removed? | Mature length |
|---|---|---|---|---|---|---|
| Human | *Homo sapiens* | Primates | P68871 | 147 | yes | 146 |
| Chimpanzee | *Pan troglodytes* | Primates | P68873 | 147 | yes | 146 |
| Rhesus macaque | *Macaca mulatta* | Primates | P02026 | 146 | none annotated (chain starts at 1) | 146 |
| Mouse | *Mus musculus* | Rodentia | P02088 | 147 | yes | 146 |
| Dog | *Canis lupus familiaris* | Carnivora | P60524 | 146 | none annotated (chain starts at 1) | 146 |
| Cattle | *Bos taurus* | Artiodactyla | P02070 | 145 | none annotated (chain starts at 1)* | 145 |
| Pig | *Sus scrofa* | Artiodactyla | P02067 | 147 | yes | 146 |
| Horse | *Equus caballus* | Perissodactyla | P02062 | 146 | none annotated (chain starts at 1) | 146 |
| Chicken | *Gallus gallus* | Aves | P02112 | 147 | yes | 146 |
| African clawed frog | *Xenopus laevis* | Amphibia | P02132 | 146 | yes | 145 |
| Zebrafish | *Danio rerio* | Actinopterygii | Q90486 | 148 | yes | 147 |

\* The cattle sequence starts with M, but UniProt annotates that M as part of
the mature chain. So "starts with M" is not a reliable test, and the project
uses UniProt's annotation instead.

**Why mature chains?** Seven records include the initiator methionine, which is
removed in the living protein; four do not. Comparing raw records would mix
biology with how the records were written. So every analysis uses the mature
chain, and `data/raw/` is left untouched.

**Choice of entry.** Mouse, frog and zebrafish have several beta chains. The
entry UniProt calls the "beta-major chain" was used for mouse (`Hbb-b1`) and
frog (`hbb1`), and "Beta-A1-globin" (`ba1`) for zebrafish. UniProt gives no
developmental stage for these chains. The manifest's `selection_note` column
records each choice.

---

## Reproducibility

- **Frozen data.** The raw FASTA and metadata are kept in the repository, so
  results do not change when UniProt publishes new releases.
  `python -m src.fetch_sequences` refuses to overwrite them without `--force`.
- **Checksums.** Every sequence has a SHA-256 checksum that is verified before
  each analysis. An edited letter is detected.
- **Fixed methods.** MAFFT runs single-threaded with recorded options. The
  bootstrap uses a fixed random seed. Method details are saved next to each
  result.
- **Checked end to end:**
  - every generated file (19, including the figures) was deleted and rebuilt
    with the commands above, and each came back byte-for-byte identical;
  - a fresh environment installed from `requirements.txt` passed the full test
    suite;
  - a live re-download from UniProt matched every frozen checksum.

---

## Testing

```bash
python -m pytest -v                               # all offline tests
RUN_NETWORK_TESTS=1 python -m pytest -m network   # optional: real UniProt download
```

On 2026-11-26: **106 passed, 1 skipped** (the opt-in network test, which
passed when run on its own). Line coverage was 93% when measured once with the
`coverage` package (not in `requirements.txt`). Most of the untested lines are
the command-line wrappers, which the end-to-end rebuild exercises.

| Test file | Tests | What it covers |
|---|---|---|
| `test_dataset.py` | 13 | The frozen dataset (checksums, order, valid letters, annotations) and parsing helpers |
| `test_fetch_sequences.py` | 10 | The download code, offline against saved UniProt responses; 1 opt-in live download |
| `test_analysis.py` | 26 | Loading, checksum checks, mature-chain trimming, composition, error handling |
| `test_alignment.py` | 16 | Conservation logic on made-up alignments; the real alignment; re-running MAFFT |
| `test_phylogenetics.py` | 17 | Distances, NJ, rooting, bootstrap counting, group checks, reproducibility |
| `test_visualization.py` | 8 | Each figure's content and that real PNG files are written |
| `test_app.py` | 17 | Dashboard helpers, plus the whole app run headlessly with Streamlit's `AppTest` |

Tests never write into `data/` or `results/`. Test inputs are either the real
saved data or small made-up examples that are clearly labelled as such. No test
requires a particular *scientific* result, such as a group being recovered. See
[`docs/module_reference.md`](docs/module_reference.md) for details.

---

## Limitations

One gene; 10 distinct sequences; 8 of 11 species are mammals; the choice of
paralog for mouse, frog and zebrafish; a gene tree, not a species tree; a
simple distance method; rooting by assumption; gap placement inferred by MAFFT.
Each is discussed in the [scientific report](report/scientific_report.md#5-limitations).

---

## Citation and licence

UniProt data are used under the Creative Commons Attribution 4.0 (CC BY 4.0)
licence. If you use this work, please cite the underlying resources:

- The UniProt Consortium (2025). UniProt: the Universal Protein Knowledgebase
  in 2025. *Nucleic Acids Research* 53(D1), D609-D617.
  https://doi.org/10.1093/nar/gkae1010
- Katoh, K. & Standley, D. M. (2013). MAFFT multiple sequence alignment
  software version 7. *Molecular Biology and Evolution* 30(4), 772-780.
  https://doi.org/10.1093/molbev/mst010
- Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for
  computational molecular biology and bioinformatics. *Bioinformatics* 25(11),
  1422-1423. https://doi.org/10.1093/bioinformatics/btp163

The full reference list is in the
[scientific report](report/scientific_report.md#references).
