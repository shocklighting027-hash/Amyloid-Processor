from pathlib import Path

import gemmi

from amyloid_processor import AmyloidOrchestratorV2, UniversalAmyloidProcessor

EXAMPLE = Path(__file__).resolve().parent.parent / "data" / "7SP1_full_structure.cif"


def test_example_structure_is_extended_to_target_layers(tmp_path):
    output = tmp_path / "7SP1_processed.cif"
    report = UniversalAmyloidProcessor(target_layers=8).process_structure(EXAMPLE, output)

    assert report["status"] != "skipped"
    assert output.exists()
    assert report["final_layers"] == 8
    assert report["initial_layers"] < report["final_layers"]
    assert len(gemmi.read_structure(str(output))[0]) > 0


def test_orchestrator_writes_result_for_local_file(tmp_path):
    reports = AmyloidOrchestratorV2(target_layers=8).process_batch(
        tmp_path, tmp_path, cif_files=[EXAMPLE])

    assert len(reports) == 1
    assert (tmp_path / "7SP1_processed.cif").exists()
