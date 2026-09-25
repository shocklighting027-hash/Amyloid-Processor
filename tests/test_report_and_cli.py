from pathlib import Path

from amyloid_processor import downloader
from amyloid_processor.cli import build_parser, main
from amyloid_processor.report import generate_review_report


def test_report_for_empty_batch_is_written(tmp_path):
    path = generate_review_report([], tmp_path / "report.html", batch_name="empty")

    assert path.exists()
    assert "</html>" in path.read_text(encoding="utf-8")


def test_download_urls():
    assert downloader.BASE_URL_TEMPLATE.format(pdb_id="9JSU").endswith("/9JSU.cif")
    assert downloader.ASSEMBLY_URL_TEMPLATE.format(pdb_id="9JSU").endswith("/9JSU-assembly1.cif")


def test_failed_downloads_are_reported(tmp_path, monkeypatch):
    monkeypatch.setattr(downloader, "_download_one", lambda url, dest: False)

    downloaded, failed = downloader.download_structures_detailed(["9JSU"], tmp_path)

    assert downloaded == []
    assert failed == ["9JSU"]


def test_process_requires_ids_or_files():
    parser = build_parser()
    args = parser.parse_args(["process", "--ids", "9JSU", "8EC7", "--layers", "6"])
    assert args.ids == ["9JSU", "8EC7"] and args.layers == 6


def test_cli_process_local_file(tmp_path):
    example = Path(__file__).resolve().parent.parent / "data" / "7SP1_full_structure.cif"

    code = main(["process", "--files", str(example), "--output", str(tmp_path), "--pdb"])

    assert code == 0
    assert (tmp_path / "7SP1_processed.cif").exists()
    assert (tmp_path / "pdb" / "7SP1_processed.pdb").exists()
    assert (tmp_path / "review_report.html").exists()
