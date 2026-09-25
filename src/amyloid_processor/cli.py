"""Командная строка: amyloid-processor {fetch,process}."""

import argparse
import json
import sys
from pathlib import Path

from .downloader import download_structures_detailed
from .foldx import LayerRangeBatchProcessor, LayerRangeCalculator, run_auto_layer_ranges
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
    output.mkdir(parents=True, exist_ok=True)
    (output / "reports.json").write_text(
        json.dumps(reports, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    stems_ok = [Path(r["file"]).stem.replace("_full_structure", "")
                for r in reports if r.get("status") != "skipped"]
    _finish(reports, output, stems_ok, "review_report.html", args.pdb)
    return 0


def _cmd_stability(args) -> int:
    calculator = LayerRangeCalculator(
        foldx_executable=args.foldx, work_dir=Path(args.work_dir),
        rotabase_path=args.rotabase, use_repair=args.repair, n_layers=args.n_layers,
        layer_start=args.range[0], layer_end=args.range[1])
    csv_path = Path(args.output)
    if args.reports:
        reports = json.loads(Path(args.reports).read_text(encoding="utf-8"))
        by_code = {Path(r["file"]).stem.split("_full_structure")[0].split("_")[0]: r
                   for r in reports if "file" in r}
        run_auto_layer_ranges(calculator, Path(args.pdb_dir), by_code, csv_path)
    else:
        LayerRangeBatchProcessor(calculator).process_folder(Path(args.pdb_dir), csv_path)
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

    stab = sub.add_parser(
        "stability", help="посчитать ΔG ядра фибриллы через FoldX (нужен установленный FoldX)")
    stab.add_argument("--pdb-dir", default="results/pdb",
                      help="папка с *_processed.pdb (получается через process --pdb)")
    stab.add_argument("--foldx", default="foldx", help="путь к исполняемому файлу FoldX")
    stab.add_argument("--rotabase", help="путь к rotabase.txt из дистрибутива FoldX")
    stab.add_argument("--work-dir", default="foldx_work",
                      help="рабочая папка FoldX (путь без пробелов и кириллицы)")
    stab.add_argument("--range", nargs=2, type=int, default=[2, 7], metavar=("FIRST", "LAST"),
                      help="диапазон слоёв для суммирования ΔG (1-индексация, по умолчанию 2 7)")
    stab.add_argument("--reports",
                      help="reports.json от process: диапазон ядра подбирается для каждой "
                           "структуры отдельно, только по настоящим (не достроенным) слоям")
    stab.add_argument("--n-layers", type=int, default=8)
    stab.add_argument("--repair", action="store_true", help="выполнить RepairPDB перед расчётом")
    stab.add_argument("--output", default="results/stability.csv")
    stab.set_defaults(func=_cmd_stability)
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
