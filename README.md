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

5. Writes the processed structures and an HTML review report that groups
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
- `review_report.html` - a summary with the key numbers (core range, layers
  before/after, rise, twist, RMSD) for every structure, grouped by problem
  category

Each structure gets a status: `ok`, `needs_review`, or `skipped`. A warning
means "worth checking", not "the structure is wrong": always inspect flagged
structures visually before trusting them.

Generated result files are ignored by Git because they can be recreated.

## Tests

```bash
ruff check .
pytest
```

Tests use the bundled example structure and do not access the network.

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
