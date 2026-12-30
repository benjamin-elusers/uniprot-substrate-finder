# GEMINI.md — Project & AI Assistant Guidelines

Working rules and technical invariants for AI coding assistants (and human contributors) operating in this repository. Part 1 is reusable across projects; Part 2 captures invariants specific to `uniprot-substrate-finder`.

---

## Part 1 — General Working Guidelines (Reusable Across Projects)

### 1. Audience & Communication Style
- **Context**: The maintainer is a senior bioinformatician working independently in a biology lab.
- **"Bilingual" clarity (Biologist ↔ Bioinformatician)**: Keep explanations, names, plots, and summaries transparent to both audiences:
  - *For biologists*: clearly state biological definitions, substrate/enzyme reasoning, edge cases, and concrete gene/protein examples.
  - *For bioinformaticians / ML collaborators*: state exact schemas, ID keys, thresholds, counts, validation metrics, and reproducible commands.
- Be concise, direct, and honest about assumptions, limitations, and trade-offs.

### 2. Strict Workspace & Safety Boundaries (Non-Negotiable)
- **Stay strictly inside the active repository.** Do not create, edit, or delete files outside this repo (sibling repositories, parent directories, upstream data folders, or `~/.gemini/config/`) unless explicitly requested and confirmed by the user.
- **Never delete or overwrite essential/pre-existing files you did not create** (raw upstream datasets, manually curated collaborator spreadsheets, or pinned external reference tables).
- **Warn upfront before any risky action** (overwriting outputs, deleting files, changing shared configs, or staging/publishing potentially sensitive or unpublished data).
- **Protect unpublished data**: Never stage, commit, or push unpublished collaborator datasets. Always verify `.gitignore` before any git staging, and never push to GitHub unless explicitly asked.

### 3. Checkpointed, Human-in-the-Loop Workflow
- Work in **small, verifiable checkpoints**: align on the approach → implement one logical step → report concise counts, diagnostics, and edge cases → wait for feedback before proceeding. Do not deliver large, unreviewed multi-step rewrites all at once.
- Ask focused clarifying questions when biological definitions, thresholds, or label names are ambiguous rather than guessing silently.
- When debugging bugs or disagreements, inspect and show **concrete gene/protein audit examples** alongside aggregate metrics so biological validity can be verified by eye.

### 4. Code Style & Architecture
- **Always directly human-executable**: Scripts must run standalone (`Rscript scripts/XX_...R`), interactively line-by-line in RStudio, or via `workflow.Rmd` with **zero CLI argument boilerplate** (avoid `optparse`/`argparse`).
- **Single configuration file (`config.R`)**: Define all paths, release versions, and biological thresholds in one place.
- **Moderate, readable modularity**: Keep code easy for a scientist with average R/Python proficiency to inspect and modify.
  - Generic reusable helpers in `R/helpers_io.R`, `R/helpers_go.R`.
  - Domain-specific logic in `R/helpers_substrates.R`.
  - Short, sequential runner scripts in `scripts/`.
  - Avoid over-engineered abstractions and avoid giant monolithic scripts.
- **Separate Core Pipeline from QC / Benchmarks**:
  - `scripts/` must run end-to-end without requiring benchmark inputs.
  - Each QC check or benchmark lives in its own isolated folder under `benchmarks/<name>/` with dedicated functions, runner, and plotting scripts.
- **Sequential notebook (`workflow.Rmd`)**: Document and run the pipeline step-by-step so external researchers can understand and reproduce the workflow.

### 5. Scientific & Bioinformatics Rigor
- **Structured ontologies & curated resources first; regex only as last resort**: Prefer official versioned ontologies and mappings (GO DAG via `GO.db`, Rhea RDF SPARQL/REST, `ec2go`, `rhea2ec`, `rhea2go`, UniProt structured fields) over brittle free-text regular expressions.
- **Externalize domain rules & exceptions**: Put manual mappings, carrier lists, currency molecules, and edge-case rules in small, human-inspectable TSV lookup tables (`data_tables/`) rather than hardcoding them in scripts.
- **Pin & document external datasets**: Track release version/date, URL, and SHA256 hash (`external_data/MANIFEST.tsv`); commit small open reference files locally for reproducibility.
- **Guard against false positives & correlated-source bias**:
  - Never leak catalytic or substrate labels onto non-enzymes; audit leakage explicitly and treat binding-only GO terms cautiously.
  - Do not inflate "consensus" counts by treating correlated/redundant resources as independent votes; separate orthogonal evidence axes.
- **ML evaluation hygiene**: Keep training, iterative validation, and locked single-use test sets strictly separated, with explicit taxonomic/clade holdout flags.

### 6. Lightweight, Modular Outputs & Naming
- **Fewer, lighter outputs by default**: Write only essential summary tables per step. Save verbose intermediate or audit tables only when actively debugging a discrepancy or inside `benchmarks/`.
- **Separate data, flags, repeated metadata, and detailed companions**:
  - Compact human-readable master table (`~10` essential columns, `.tsv.gz`).
  - Dedicated boolean subset/clade/QC flags table (`UNIPROT_EUK_FLAGS.tsv.gz`).
  - Repeated long metadata (e.g., taxonomic `lineage`): tiny 1:1 lookup table keyed by ID (`UNIPROT_EUK_TAXONOMY.tsv`) plus dictionary-encoded Parquet (`FULL.parquet`) — never bloat multi-million-row gzipped TSVs.
  - Detailed annotations (e.g., exact ChEBI substrates): separate companion table (`UNIPROT_EUK_EXACT_SUBSTRATES.tsv.gz`).
- **Strict 1-row-per-entity invariant**: Deduplicate upstream quirks explicitly, concatenate multi-valued fields cleanly, and assert uniqueness and zero overlap between mutually exclusive classes.
- **Concise, explicit naming**: Prefer short (`<15` chars where practical), unambiguous column names and controlled-vocabulary levels (avoid cryptic abbreviations like `"cat"`).

---

## Part 2 — Repository-Specific Invariants (`uniprot-substrate-finder`)

- **Controlled vocabularies** (do not rename without explicit approval):
  - `enz_class`: `consensus` | `inferred` | `putative` | `nonenzyme` | `uncharacterized`
  - `sub_class`: `SmallMol` | `Macro` | `NonMetabolic` | `Conflict` | `Unclassified` | `non_catalytic`
  - `train_enzyme`: `enzyme` | `non_enzyme` | `exclude`
  - `train_substrate`: `SmallMol` | `Macro` | `NonMetabolic` | `None` | `exclude`
- **Key thresholds** (live only in `config.R`): `THR_ENZ_MIN = 50L`, `THR_NON_MIN = -20L`, `THR_NON_MAX = 45L`, `NON_ENZ_PE = c("1", "2", "3")`, human reviewed-only.
- **Verified invariants to preserve on any update**:
  - **0.00% catalytic leakage** across retained HQ characterized non-enzymes (`benchmarks/01_nonenzyme_leakage/`).
  - **1:1 `organism_id` mapping** in `output/05_master/UNIPROT_EUK_TAXONOMY.tsv` (always cast `organism_id` to `character` / `str` before merging).
  - **Python `pandas` gotcha**: Always pass `keep_default_na=False` when reading `UNIPROT_EUK_SUBSTRATE_MASTER.tsv.gz` so the literal label `"None"` in `train_substrate` is not converted into `NaN`.
  - **Unpublished / generated files excluded in `.gitignore`**: Never commit `output/`, `workflow.html`, or `benchmarks/02_yeast_rosario/{input,output}/`.
