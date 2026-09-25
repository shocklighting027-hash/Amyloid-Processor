import pytest

from amyloid_processor.foldx import (
    SD_COLUMNS,
    LayerRangeCalculator,
    get_layer_chain_map,
    layer_range_from_report,
    parse_sequence_detail,
)


def _write_pdb(path, chain_ids):
    lines = [f"ATOM  {i:5d}  CA  ALA {c}   1       0.000   0.000   0.000  1.00  0.00           C"
             for i, c in enumerate(chain_ids, start=1)]
    path.write_text("\n".join(lines) + "\n")


def test_layer_chain_map_groups_chains_in_order(tmp_path):
    pdb = tmp_path / "x.pdb"
    _write_pdb(pdb, list("ABCDEFGH") * 1)

    assert get_layer_chain_map(pdb, n_layers=4) == [["A", "B"], ["C", "D"], ["E", "F"], ["G", "H"]]


def test_layer_chain_map_rejects_indivisible_chain_count(tmp_path):
    pdb = tmp_path / "x.pdb"
    _write_pdb(pdb, list("ABCDE"))

    with pytest.raises(ValueError):
        get_layer_chain_map(pdb, n_layers=4)


def test_core_range_excludes_built_layers_and_structure_ends():
    result = layer_range_from_report({"n_built_before": 2, "n_built_after": 2}, n_layers=8)

    assert result["real_range"] == (3, 6)
    assert result["core_range"] == (3, 6)
    assert result["central_layer"] in (4, 5)


def test_core_range_for_one_sided_extension():
    result = layer_range_from_report({"n_built_before": 0, "n_built_after": 2}, n_layers=8)

    assert result["real_range"] == (1, 6)
    assert result["core_range"] == (2, 6)


def test_core_range_missing_when_all_real_layers_are_ends():
    result = layer_range_from_report({"n_built_before": 0, "n_built_after": 7}, n_layers=8)

    assert result["core_range"] is None and result["central_layer"] is None


def test_report_without_built_counts_is_rejected():
    with pytest.raises(ValueError):
        layer_range_from_report({"file": "x.cif", "status": "ok_cluster_split"})


def test_parse_sequence_detail_reads_chain_and_total(tmp_path):
    row = ["x_Repair", "ALA", "A", "1"] + ["0"] * (len(SD_COLUMNS) - 4)
    row[SD_COLUMNS.index("total")] = "-1.25"
    (tmp_path / "SD_x.fxout").write_text("\t".join(row) + "\n")

    rows = parse_sequence_detail(tmp_path, "x")

    assert rows[0]["chain"] == "A" and rows[0]["total"] == -1.25


def test_calculator_requires_foldx_executable(tmp_path):
    with pytest.raises(FileNotFoundError):
        LayerRangeCalculator(foldx_executable=str(tmp_path / "no_such_foldx.exe"),
                             work_dir=tmp_path)
