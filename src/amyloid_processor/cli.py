"""Командная строка: amyloid-processor {fetch,process}."""

import argparse
import sys
from pathlib import Path

from .downloader import download_structures_detailed
from .orchestrator import AmyloidOrchestratorV2
from .processor import convert_cif_to_pdb, zip_pdb_output
from .report import generate_review_report


def _cmd_fetch(args) -> int:
    downloaded, failed = download_structures_detailed(
        args.ids, Path(args.output), assembly=args.assembly)
    print(f"Скачано файлов: {len(downloaded)} из {len(args.ids)}")
    if failed:
        print(f"Не удалось скачать ({len(failed)}): {failed}")
    return 1 if failed else 0


def _finish(reports, output: Path, stems_ok: list, report_name: str, pdb: bool) -> None:
    if pdb:
        cifs = [output / f"{s}_processed.cif" for s in stems_ok
                if (output / f"{s}_processed.cif").exists()]
        pdb_paths = convert_cif_to_pdb(output, output / "pdb", cif_files=cifs)
        zip_pdb_output(output / "pdb", str(output / "pdb_output.zip"), pdb_files=pdb_paths)
    report_path = generate_review_report(reports, output / report_name)
    print(f"\nСводный отчёт сохранён: {report_path.resolve()}")


def _cmd_process(args) -> int:
    output = Path(args.output)
    orchestrator = AmyloidOrchestratorV2(target_layers=args.layers)
    if args.ids:
        reports = orchestrator.process_batch_from_ids(
            args.ids, Path(args.download_dir), output)
    else:
        files = [Path(p) for p in args.files]
        reports = orchestrator.process_batch(Path("."), output, cif_files=files)
    stems_ok = [Path(r["file"]).stem.replace("_full_structure", "")
                for r in reports if r.get("status") != "skipped"]
    _finish(reports, output, stems_ok, "review_report.html", args.pdb)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="amyloid-processor",
        description="Достройка амилоидных фибрилл до единого числа слоёв.")
    sub = parser.add_subparsers(dest="command", required=True)

    fetch = sub.add_parser("fetch", help="скачать структуры из RCSB PDB")
    fetch.add_argument("ids", nargs="+", help="PDB ID, например 9JSU 8EC7")
    fetch.add_argument("--output", default="downloaded_structures")
    fetch.add_argument("--assembly", action="store_true",
                       help="скачивать biological assembly 1 вместо asymmetric unit")
    fetch.set_defaults(func=_cmd_fetch)

    proc = sub.add_parser("process", help="обработать структуры (PDB ID или локальные .cif)")
    group = proc.add_mutually_exclusive_group(required=True)
    group.add_argument("--ids", nargs="+", help="PDB ID: скачать из RCSB и обработать")
    group.add_argument("--files", nargs="+", help="локальные mmCIF-файлы")
    proc.add_argument("--layers", type=int, default=8, help="целевое число слоёв (по умолчанию 8)")
    proc.add_argument("--output", default="results", help="папка для результатов")
    proc.add_argument("--download-dir", default="downloaded_structures")
    proc.add_argument("--pdb", action="store_true",
                      help="дополнительно сконвертировать результат в PDB и упаковать в zip")
    proc.set_defaults(func=_cmd_process)
    return parser


def main(argv=None) -> int:
    # Сообщения содержат кириллицу и спецсимволы (×, ⚠); консоль Windows по
    # умолчанию использует cp1251 и падает на них.
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
