# Amyloid Processor

A Python package that takes amyloid fibril structures from the
[RCSB PDB](https://www.rcsb.org/), detects the fibril core and its helical
symmetry, and rebuilds every structure to a uniform number of layers (8 by
default) with a consistent rise and twist. Structures that do not fit the
simple "one helix, one axis" model are handled by dedicated strategies or
flagged for manual review in an HTML report.

## What the pipeline does

1. Downloads `.cif` files from RCSB (the asymmetric unit first, the biological
   assembly only if there are too few real layers).
2. Detects layers, the fibril core, the number of protofilaments `P`, and the
   helical rise/twist between layers.
3. Builds the missing layers by applying the averaged screw transformation and
   validates the result (rise, twist, RMSD between neighbouring layers).
4. When the basic pass reports a known problem, tries an alternative strategy
   and keeps it only if it improves the result:

   | Problem category | Strategy |
   |---|---|
   | `single_layer`, `core_not_found`, `core_too_short` | `MergeSplitChainsProcessor` - joins chains that a deposit split in two because of a gap in residue numbering |
   | `ambiguous_matching` | `PermutationRMSDProcessor` (global chain permutation search), then `ClusterSplitProcessor` (star-shaped multi-arm topologies), then `SplitFibrilProcessor` (independent sub-fibrils) |
   | `extrapolation_risk` | `BidirectionalAmyloidProcessor` - extends both ends instead of one |

5. Optionally estimates the stability (Gibbs free energy, kcal/mol) of the
   fibril core with [FoldX](https://foldxsuite.crg.eu/) - see
   [Stability (FoldX)](#stability-foldx).
6. Writes the processed structures and an HTML review report that groups
   structures by problem category and separates critical from informational
   warnings.

## Project structure

```text
amyloid-processor/
|-- data/
|   `-- 7SP1_full_structure.cif
|-- results/
|-- src/amyloid_processor/
|   |-- processor.py            # UniversalAmyloidProcessor (main pass)
|   |-- orchestrator.py         # AmyloidOrchestratorV2 (strategy selection)
|   |-- bidirectional.py
|   |-- cluster_split.py
|   |-- merge_split_chains.py
|   |-- permutation_rmsd.py
|   |-- split.py
|   |-- downloader.py           # RCSB download
|   |-- report.py               # HTML review report
|   |-- foldx.py                # Delta G of the fibril core via FoldX
|   `-- cli.py
|-- tests/
|-- .github/workflows/tests.yml
|-- LICENSE
`-- pyproject.toml
```

## Quick start

Python 3.11 or newer is required.

```bash
python -m venv .venv
```

Activate the environment on Windows:

```powershell
.\.venv\Scripts\Activate.ps1
```

Install the project:

```bash
python -m pip install -e ".[dev]"
```

Process the included example structure and also export PDB files:

```bash
amyloid-processor process --files data/7SP1_full_structure.cif --output results --pdb
```

Download structures from RCSB and process them:

```bash
amyloid-processor process --ids 9JSU 8EC7 6NZN --output results --pdb
```

Only download:

```bash
amyloid-processor fetch 9JSU 8EC7 --output downloaded_structures
```

Use `--layers N` to change the target number of layers and `--assembly` with
`fetch` to download biological assembly 1 instead of the asymmetric unit.

## Stability (FoldX)

`amyloid-processor stability` estimates the free energy (Delta G, kcal/mol)
of the fibril core. FoldX cannot score a subset of residues, so it runs
`SequenceDetail` on the full processed structure (all layers present, so the
neighbours are correct) and sums the per-residue energies of the chosen layers
only. The same idea is used in the published thermodynamic analysis of
amyloids (van der Kant et al., Structure 2022, StAmP-DB).

FoldX is **not** included (it has its own license): download it from the
FoldX site and pass the path to the executable and to `rotabase.txt`.

```bash
# 1. build structures and save PDB files + reports.json
amyloid-processor process --ids 9JSU 8EC7 --output results --pdb

# 2a. Delta G of layers 2-7 for every structure
amyloid-processor stability --pdb-dir results/pdb --foldx C:/FoldX/foldx.exe \
    --rotabase C:/FoldX/rotabase.txt --range 2 7 --output results/stability.csv

# 2b. or choose the core range per structure from reports.json, using only
#     real (not extrapolated) layers, plus the central real layer
amyloid-processor stability --pdb-dir results/pdb --foldx C:/FoldX/foldx.exe \
    --rotabase C:/FoldX/rotabase.txt --reports results/reports.json
```

Notes:

- `--work-dir` (default `foldx_work`) must be a path without spaces or
  Cyrillic characters, otherwise FoldX fails.
- Add `--repair` to run `RepairPDB` before the calculation (slower).
- A fixed range such as 2-7 silently includes extrapolated layers whenever
  fewer than 7 real layers exist; `--reports` avoids that.
- The layer-to-chain map assumes the processed structure has the same number
  of chains in every layer; structures with extra chains (for example
  extended nucleic acids) are reported as errors in the CSV.

## Solvation energy pipeline (`solvation_energy/`)

The `solvation_energy/` folder holds the latest standalone version of the
pipeline, which compares two independent energy estimates for the same list of
PDB IDs:

- **Solvation (Sawaya, Amyloid Illustrator)** - computed on the deposited
  structure without extending layers. It is run in WSL through the wrapper
  `amyloid_illustrator_batch.py` (the Fortran programs live only there; the
  wrapper is not included in this repository). Gives Delta G per layer, per
  residue and per chain, plus polarimap/energymap figures.
- **FoldX** - the structure is first extended to 8 layers by the orchestrator,
  then Delta G of layers 2-7 is summed from `SequenceDetail` and divided by 6.
  Optionally also the full Delta G(1-8)/8 and a single central layer.

Layout:

```text
solvation_energy/
|-- scripts/                      # flat modules; entry point is amyloid_energy_pipeline.py
|-- notebooks/energy_analysis.ipynb
|-- Pipfile, Pipfile.lock
`-- results/                      # generated, ignored by Git
```

Usage from the notebook (or any Python session started from `scripts/`):

```python
from pathlib import Path
from amyloid_energy_pipeline import run_energy_pipeline

run_energy_pipeline(["6NZN", "8ONS"], out_dir=Path("results/energy_run1"))
```

Output: `energy_summary.csv` (FoldX dG(2-7)/6, solvation per layer and per
residue) and the detailed `energy_combined.csv`. The constants at the top of
`amyloid_energy_pipeline.py` (FoldX executable, path to the Sawaya wrapper in
WSL) are machine-specific and must be edited. `out_dir` must be an ASCII path
without spaces, otherwise FoldX fails. Unlike the packaged `src/` version, the
modules here use flat imports and are not installed as a package.

## Python API

```python
from pathlib import Path
from amyloid_processor import UniversalAmyloidProcessor

processor = UniversalAmyloidProcessor(target_layers=8)
report = processor.process_structure(
    Path("data/7SP1_full_structure.cif"), Path("results/7SP1_processed.cif"))
print(report["status"], report["initial_layers"], "->", report["final_layers"])
```

`AmyloidOrchestratorV2` runs the full strategy selection on PDB IDs
(`process_batch_from_ids`) or local files (`process_batch`).

## Output

For every input the pipeline creates:

- `<ID>_processed.cif` - the rebuilt structure (and `.pdb` plus a zip archive
  with `--pdb`)
- `reports.json` - the raw per-structure reports (input for `stability --reports`)
- `review_report.html` - a summary with the key numbers (core range, layers
  before/after, rise, twist, RMSD) for every structure, grouped by problem
  category

Each structure gets a status: `ok`, `needs_review`, or `skipped`. A warning
means "worth checking", not "the structure is wrong": always inspect flagged
structures visually before trusting them.

**Example output** from a batch run (`review_report.html` groups these by
category; here are three representative rows):

| structure_id | status | layers (real / target) | rise (Å) | twist (deg) | max RMSD (Å) |
|---|---|---|---|---|---|
| 8TER | ok | 10 real (8 used, no extrapolation) | 4.77 | 1.94 | 0.0003 |
| 8EC7 | needs_review | 5 real, 3 extrapolated | 15.55 ± 11.11 | 29.70 ± 29.01 | 23.90 |
| 2NRM | skipped | 0 (HEM cofactor - likely not an amyloid) | - | - | - |

Generated result files are ignored by Git because they can be recreated.

## Validation

Two of the diagnosed edge cases (structures 8EC7 and 9JSU) were caught during
development because the automatic diagnosis initially looked plausible but
did not match the fibril architecture described in the corresponding
published structure. Both were investigated, traced to specific assumptions
in the layer/core detection step, and corrected; the fix was re-checked
against the published data before being folded into the general pipeline
rather than special-cased for those two IDs. This is also why every flagged
structure is reported for manual review instead of being silently accepted -
the automatic diagnosis is a strong prior, not a guarantee.

## Tests

```bash
ruff check .
pytest
```

Tests use the bundled example structure and do not access the network or
require FoldX.

## Limitations

- The basic model assumes all protofilaments are related by one screw
  transformation. Structures with a different architecture (for example
  antiparallel steric zippers) can only be flagged or split, not fixed
  exactly.
- The number of protofilaments `P` is detected automatically; when a twist is
  close to 180 degrees the result is ambiguous and `P` may need to be set
  externally (`process_structure(..., force_P=...)`), as for 7SP1.
- Nucleic acid chains are extended along the fibril axis with a simple
  translation model.
- Console messages and code comments are in Russian.

## AI assistance

This project was developed with the help of a large language model
(Claude, via Claude Code). The author reviewed and tested the code; scientific
results should still be verified independently.

## License

MIT
