# uniprot-substrate-finder

A clean, modular, human-readable R pipeline that assigns **substrate classes** (`SmallMol`, `Macro`, `NonMetabolic`, `non_catalytic`), **chemical/macromolecular subtypes**, **confidence tiers**, and **exact Rhea–ChEBI substrate molecules** to eukaryotic reference enzymes and non-enzymes extracted by [`uniprot-enzyme-finder`](https://github.com/benjamin-elusers/uniprot-enzyme-finder).

---

## Highlights

- **Zero CLI boilerplate**: All paths, release versions, and biological thresholds live in one file ([`config.R`](config.R)).
- **Ontology-first, minimal regex**: Replaces brittle reaction-text regexes with official **Rhea RDF SPARQL** compound subclasses & `isTransport` flags, GO Consortium **`ec2go`**, Bioconductor **`GO.db`**, and small human-inspectable lookup tables in [`data_tables/`](data_tables/).
- **Verified accuracy**:
  - **0.00% catalytic leakage** (`all_ec`, `rhea_ids`, GO MF catalysis) across **5,961,337** characterized HQ eukaryotic non-enzymes.
  - **95.0% overall agreement** (**95.6% Gold**, **98.8% `SmallMol`**, **87.4% coverage**, only **38 conflicts**) against Rosario's manually curated yeast benchmark (`n = 1,816`).
  - **99.7%–100.0% exact non-currency ChEBI coverage** on `SmallMol` enzymes with currency/cofactor molecules cleanly separated.
- **Compact, 1-row-per-accession deliverables**: Master table is only **49 MB** (`12.38M × 10 cols`).

---

## Repository Structure

```text
uniprot-substrate-finder/
├── config.R                          # Single configuration file (paths & thresholds)
├── GEMINI.md                         # Project & AI assistant guidelines (style, boundaries, invariants)
├── workflow.Rmd                      # Sequential RMarkdown notebook for Steps 00–06 & benchmarks
├── R/
│   ├── helpers_io.R                  # Generic logging, deduplication, TSV.GZ/Parquet export
│   ├── helpers_go.R                  # Generic UniProt GO parser & GO.db DAG descendants
│   └── helpers_substrates.R          # Rhea RDF/ec2go/UniPathway engine & substrate classifier
├── data_tables/                      # Small curated lookup tables (committed to Git)
│   ├── unipathway_categories.tsv     # All 79 UniProt top-level cc_pathway mappings
│   ├── ec_substrate_rules.tsv        # Explicit IUBMB EC subclass rules (Macro / NonMetabolic)
│   ├── rhea_ntp_hydrolysis.tsv       # Generic energy-coupling NTP hydrolysis Rhea IDs
│   ├── rhea_smallmol_polymers.tsv    # Variable-chain small molecules tagged rh:Polymer
│   ├── rhea_protein_carriers.tsv     # Redox/acyl carrier protein partners in small-mol reactions
│   ├── currency_chebi.tsv            # Ubiquitous currency/cofactor/ion ChEBI IDs
│   └── go_subtype_rules.tsv          # GO BP sub-branches -> 7 SmallMol chemical subtypes
├── external_data/                    # Pinned open reference dumps (2.0 MB total + SHA256)
│   ├── MANIFEST.tsv
│   ├── ec2go
│   ├── rhea_master_table.tsv.gz
│   └── rhea_sparql_flags.tsv.gz
├── scripts/                          # Core sequential pipeline (no CLI arguments)
│   ├── 00_extract_euk_reference.R    # Extract euk_enz + euk_non (human reviewed-only)
│   ├── 01_define_enzyme_classes.R    # Assign 5-level enz_class + UNIPROT_EUK_FLAGS
│   ├── 02_extract_substrate_evidence.R # Extract GO DAG, EC, Rhea RDF, and UniPathway evidence
│   ├── 03_classify_euk_substrates.R  # Assign sub_class, sub_type, sub_tier, sub_sources
│   ├── 04_extract_exact_substrates.R # Exact Rhea–ChEBI substrates (currency separated)
│   ├── 05_build_master_datasets.R    # Master TSV.GZ, FULL Parquet & Taxonomy lookup
│   ├── 06_plot_euk_summary.R         # Publication-ready summary figures
│   └── util_map_taxonomy.R           # Standalone helper demo attaching lineage via organism_id
└── benchmarks/                       # Standalone validation (not required to run pipeline)
    ├── 01_nonenzyme_leakage/         # FPR leakage audit on 5.96M HQ non-enzymes
    ├── 02_yeast_rosario/             # enz_class + substrate benchmark vs. Rosario curation
    └── 03_uncharacterized/           # Redundancy (Jaccard) & 3-axis uncharacterized audit
```

---

## External Datasets & Versions

| Dataset | Version / Date | Source URL | Pinned Local File / SHA256 |
| :--- | :--- | :--- | :--- |
| **UniProtKB (Swiss-Prot + TrEMBL)** | `2026_01` | <https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2026_01/> | Pre-extracted by `uniprot-enzyme-finder` v30 |
| **GO `ec2go`** | `releases/2026-07-26` | <https://current.geneontology.org/ontology/external2go/ec2go> | `external_data/ec2go` (`1df1674cdc55...`) |
| **Rhea Master Table (REST API)** | Dec 2026 snapshot | <https://www.rhea-db.org/rhea/> | `external_data/rhea_master_table.tsv.gz` (`b1f9ebccfcd5...`) |
| **Rhea RDF Ontology (SPARQL)** | Dec 2026 snapshot | <https://sparql.rhea-db.org/sparql> | `external_data/rhea_sparql_flags.tsv.gz` (`8f23d04c70ae...`) |
| **Rhea TSV cross-refs** | July 2026 | <https://ftp.expasy.org/databases/rhea/tsv/> | `rhea-directions.tsv`, `rhea2go.tsv`, `rhea2ec.tsv` |
| **Bioconductor `GO.db`** | Installed version | <https://bioconductor.org/packages/GO.db/> | Used at runtime for exact GO DAG descendants |
| **Yeast benchmarks (optional)** | — | Rosario curation *(unpublished — held back in `.gitignore` until manuscript submission)*; Cohen 2022 (`10.1016/j.jmb.2022.167478`); Rocha 2023 (`10.1371/journal.pbio.3002222`) | Referenced in `config.R` under `YEAST_*_PATH` |

Full checksums and download metadata are recorded in [`external_data/MANIFEST.tsv`](external_data/MANIFEST.tsv).

---

## Quickstart

1. Install required R packages:
   ```r
   install.packages(c("arrow", "data.table", "dplyr", "stringr", "ggplot2", "patchwork", "rmarkdown", "knitr"))
   BiocManager::install(c("GO.db", "AnnotationDbi"))
   ```
2. Update upstream input paths in [`config.R`](config.R) (no CLI flags required).
3. Run the core pipeline sequentially (or knit [`workflow.Rmd`](workflow.Rmd) with `params: run_pipeline: true`):
   ```bash
   Rscript scripts/00_extract_euk_reference.R
   Rscript scripts/01_define_enzyme_classes.R
   Rscript scripts/02_extract_substrate_evidence.R
   Rscript scripts/03_classify_euk_substrates.R
   Rscript scripts/04_extract_exact_substrates.R
   Rscript scripts/05_build_master_datasets.R
   Rscript scripts/06_plot_euk_summary.R
   ```
4. *(Optional)* Run any standalone benchmark under `benchmarks/`:
   ```bash
   Rscript benchmarks/01_nonenzyme_leakage/run_nonenzyme_leakage.R
   Rscript benchmarks/01_nonenzyme_leakage/plot_nonenzyme_leakage.R
   Rscript benchmarks/02_yeast_rosario/run_yeast_rosario.R
   Rscript benchmarks/02_yeast_rosario/plot_yeast_rosario.R
   Rscript benchmarks/03_uncharacterized/run_unchar_benchmark.R
   Rscript benchmarks/03_uncharacterized/plot_unchar_benchmark.R
   ```

---

## Output Schemas (1 Row per Unique `accession`)

| Output File | Rows × Cols | Size | Description |
| :--- | ---: | ---: | :--- |
| `output/05_master/UNIPROT_EUK_SUBSTRATE_MASTER.tsv.gz` | 12,384,661 × 10 | 48.8 MB | Human-readable master (`accession`, `organism_id`, `enz_class`, `enz_score`, `sub_class`, `sub_type`, `sub_tier`, `sub_sources`, `train_enzyme`, `train_substrate`) |
| `output/05_master/UNIPROT_EUK_TAXONOMY.tsv` | 2,889 × 10 | 0.6 MB | Compact 1:1 organism lookup keyed by `organism_id` (`organism_name`, `kingdom`, `lineage`, `is_primate`, `is_saccharomyces`, `is_saccharomycetales`, `n_total`, `n_train_enz`, `n_train_sub`) |
| `output/05_master/UNIPROT_EUK_SUBSTRATE_FULL.parquet` | 12,384,661 × 24 | 181.4 MB | Extended table adding `organism_name`, `kingdom`, `lineage`, `protein_name`, `is_reviewed`, `exclude_train`, `all_ec`, `rhea_ids`, `n_mf`, `n_mf_cat`, and per-source calls (`go_call`, `ec_call`, `rhea_call`, `path_call`) |
| `output/01_enzyme_classes/UNIPROT_EUK_FLAGS.tsv.gz` | 12,384,661 × 19 | 84.3 MB | Subset, clade-holdout & filter flags (`accession`, `organism_id`, `is_reviewed`, `is_pe12`, `is_ref_proteome`, `is_yeast`, `is_human`, `is_primate`, `is_saccharomyces`, `is_saccharomycetales`, `is_fungi`, `is_metazoa`, `is_unchar_go`, `is_unchar_name`, `is_pseudo`, `is_putative_name`, `is_enzyme_name`, `has_catalytic_go`, `exclude_train`) |
| `output/04_exact_substrates/UNIPROT_EUK_EXACT_SUBSTRATES.tsv.gz` | 2,038,494 × 8 | 73.4 MB | Companion exact substrate molecules (`accession`, `sub_class`, `sub_evidence`, `rhea_ids`, `main_sub_name`, `main_sub_chebi`, `cofactor_name`, `cofactor_chebi`) |

### Controlled Vocabularies

- **`enz_class`**: `consensus` | `inferred` | `putative` | `nonenzyme` | `uncharacterized`
- **`train_enzyme`**: `enzyme` (HQ `consensus` + `inferred`) | `non_enzyme` (HQ characterized `nonenzyme`) | `exclude`
- **`train_substrate`**: `SmallMol` (Gold) | `Macro` (Gold) | `NonMetabolic` (Gold) | `None` (HQ `nonenzyme`) | `exclude`
- **`sub_class`**: `SmallMol` | `Macro` | `NonMetabolic` | `Conflict` | `Unclassified` | `non_catalytic`
- **`sub_type`**:
  - Under `SmallMol` (7 balanced classes): `Lipid`, `AminoAcid`, `Carbohydrate`, `Cofactor_Vit`, `Nucleotide`, `OrganicAcid`, `SmallMol_Other`
  - Under `Macro` (4 main + 2 multi-macro): `Protein`, `RNA`, `DNA`, `Macro_Other` (polysaccharides/glycans), `Prot_NA`, `DNA_RNA`
  - Under `NonMetabolic`: `Currency_Only` (transport & generic NTP hydrolysis without direct macro catalysis)
  - Other: `Conflict`, `Unclassified`, `none`
- **`sub_tier`**: `Gold` (≥2 concordant sources) | `Silver` (1 source) | `Excluded` | `Unclassified` | `none`
- **`sub_evidence`**: `Exp` (`STRICT_EXP`) | `Curated` (`CURATED` or Swiss-Prot reviewed) | `Automated` (TrEMBL rule-propagated)

---

## Quickstart for ML Training (Python)

```python
import pandas as pd

master = pd.read_csv(
    "output/05_master/UNIPROT_EUK_SUBSTRATE_MASTER.tsv.gz",
    sep="\t",
    keep_default_na=False,  # IMPORTANT: prevents pandas from turning "None" into NaN
    dtype={"organism_id": str},
    usecols=["accession", "organism_id", "train_enzyme", "train_substrate", "sub_type"],
)
flags = pd.read_csv(
    "output/01_enzyme_classes/UNIPROT_EUK_FLAGS.tsv.gz",
    sep="\t",
    dtype={"organism_id": str},
    usecols=[
        "accession", "organism_id", "is_yeast", "is_human", "is_reviewed",
        "is_primate", "is_saccharomycetales",
    ],
)
tax = pd.read_csv(
    "output/05_master/UNIPROT_EUK_TAXONOMY.tsv",
    sep="\t",
    dtype={"organism_id": str},
    usecols=["organism_id", "organism_name", "kingdom", "lineage"],
)
df = (
    master
    .merge(flags, on=["accession", "organism_id"], how="left")
    .merge(tax, on="organism_id", how="left")
)

# Hold out Primates & Saccharomycetales (or only Yeast & Human) from training pool
train_pool = df[~(df["is_primate"] | df["is_saccharomycetales"])]
val_yeast  = df[df["is_yeast"] & df["is_reviewed"]]
test_human = df[df["is_human"] & df["is_reviewed"]]  # LOCKED single-use final test set

# 1. Binary enzyme classifier (enzyme vs. non_enzyme)
df_enz = train_pool[train_pool["train_enzyme"].isin(["enzyme", "non_enzyme"])].copy()
df_enz["y"] = (df_enz["train_enzyme"] == "enzyme").astype(int)

# 2. Substrate classifier (Gold-only enzymes + characterized non-enzymes)
#    Recommended: keep NonMetabolic as a separate class (or fold into NonSmallMol)
#    so uncharacterized ATPases/GTPases/translocases are not forced into SmallMol.
df_sub = train_pool[train_pool["train_substrate"] != "exclude"].copy()
df_sub["y_metabolic"] = (df_sub["train_substrate"] == "SmallMol").astype(int)
```
