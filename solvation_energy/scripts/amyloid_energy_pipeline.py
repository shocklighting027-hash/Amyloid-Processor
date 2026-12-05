# Единая точка входа: две НЕЗАВИСИМЫЕ оценки энергетики амилоидной фибриллы
# по одному списку PDB ID + общая сводная таблица.
#
#   Ветка 1 — SOLVATION (Sawaya, Amyloid Illustrator / Amyloid Atlas):
#       исходная депонированная структура с RCSB, БЕЗ достройки слоёв
#       (метод сам выбирает самый закопанный слой и нуждается лишь в >= 3
#       настоящих слоях). Считается в WSL обёрткой amyloid_illustrator_batch.py
#       (Fortran-программы Sawaya живут только там). Даёт ΔG сольватации
#       per layer / per residue / per chain + рисунки polarimap/energymap.
#
#   Ветка 2 — FOLDX: структура достраивается до 8 слоёв оркестратором v2
#       (AmyloidOrchestratorV2), затем через ваши уже проверенные классы:
#         * LayerRangeCalculator 2..7    -> dG(2-7) -> /6   («старая методика», всегда)
#         * (опционально) FoldXCLIStabilityCalculator -> dG(1-8)/8
#         * (опционально) центральный слой 4
#
# На выходе (в out_dir):
#   energy_summary.csv  — ID | FoldX dG(2-7)/6 | solvation на слой | solvation на остаток
#   energy_combined.csv — всё подробно (статусы, достройка, ΔG по цепям, ошибки)
#       Код расчёта FoldX НЕ дублируется и не меняется — импортируется из
#       Stability_calculator.py и foldx_common.py.
#
# Запускать из Windows (pipenv-окружение пайплайна, как раньше). Ветку
# solvation этот скрипт сам вызывает через wsl.exe.
#
# Должен лежать в одной папке с файлами пайплайна (orchestrator_v2,
# amyloid_processor_v4, foldx_common, Stability_calculator, ...).
#
# Из Jupyter:
#     from amyloid_energy_pipeline import run_energy_pipeline
#     rows = run_energy_pipeline(["9JSU", "7SP1"], out_dir=Path("./energy_run1"))

from __future__ import annotations

import csv
import subprocess
import time
from pathlib import Path, PureWindowsPath


# ============================================================================
# Настройки по умолчанию (переопределяются аргументами run_energy_pipeline)
# ============================================================================
FOLDX_EXECUTABLE = r"C:\Users\iliam\Desktop\FoldX\foldx_20261231.exe"
ROTABASE_PATH = None

# WSL: где лежит обёртка Sawaya (путь ВНУТРИ Ubuntu) и имя дистрибутива
WSL_ILLUSTRATOR_SCRIPT = "/home/ilya/amyloid_illustrator/amyloid_illustrator_batch.py"
WSL_DISTRO = None          # None = дистрибутив по умолчанию; иначе, например, "Ubuntu"

N_LAYERS = 8
CORE_RANGE = (2, 7)        # dG(2-7)/6 — фиксированный диапазон (решение после обсуждения с коллегой)
CENTRAL_LAYER = 4          # используется только при foldx_central=True


# ============================================================================
# Вспомогательное
# ============================================================================
def to_wsl_path(p: Path) -> str:
    """C:\\Users\\iliam\\x -> /mnt/c/Users/iliam/x (для передачи пути в WSL)."""
    p = Path(p).resolve()
    w = PureWindowsPath(str(p))
    if not w.drive or not w.drive.endswith(":"):
        return str(p).replace("\\", "/")          # уже POSIX (например, запуск из самой WSL)
    rest = "/".join(w.parts[1:])
    return f"/mnt/{w.drive[0].lower()}/{rest}"


def with_retries(fn, *args, retries: int = 2, retry_delay: float = 10.0, **kwargs):
    last_error = None
    for attempt in range(1, retries + 2):
        try:
            return fn(*args, **kwargs)
        except Exception as e:  # noqa: BLE001
            last_error = e
            if attempt <= retries:
                print(f"    попытка {attempt} не удалась ({e}), повтор через {retry_delay:.0f} с...")
                time.sleep(retry_delay)
    raise last_error


def code_from_report(report: dict) -> str:
    return Path(report.get("file", "")).name.split("_full_structure")[0].upper()


def code_from_pdb(path: Path) -> str:
    return path.stem.split("_processed")[0].split("_")[0].upper()


def r3(x):
    return None if x is None else round(x, 3)


# ============================================================================
# Ветка 1 — solvation (Sawaya) через WSL
# ============================================================================
def run_solvation_branch(ids: list[str], out_dir: Path, png: bool = True,
                         params_csv: Path | None = None, distro: str | None = WSL_DISTRO,
                         drop_incomplete: bool = False,
                         wsl_script: str = WSL_ILLUSTRATOR_SCRIPT,
                         timeout_per_structure: int = 600) -> dict[str, dict]:
    """Запускает amyloid_illustrator_batch.py в WSL, возвращает {ID: строка summary.csv}."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    cmd = ["wsl.exe"] + (["-d", distro] if distro else []) + [
        "-e", "python3", "-u", wsl_script,
        "--ids", *ids,
        "--out", to_wsl_path(out_dir),
        "--title-prefix-id",
        "--timeout", str(timeout_per_structure),
    ]
    if png:
        cmd.append("--png")
    if params_csv:
        cmd += ["--params", to_wsl_path(params_csv)]
    if drop_incomplete:
        cmd.append("--drop-incomplete")

    print("\n" + "=" * 60)
    print(f"SOLVATION (Sawaya) — {len(ids)} структур, исходные файлы RCSB без достройки")
    print("=" * 60)
    # вывод WSL — UTF-8; печатаем построчно, чтобы в Jupyter был виден прогресс
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, encoding="utf-8", errors="replace")
    for line in proc.stdout:
        print("  [wsl] " + line.rstrip())
    proc.wait()
    if proc.returncode != 0:
        print(f"  ВНИМАНИЕ: обёртка Sawaya завершилась с кодом {proc.returncode} "
              f"(частичные результаты, если есть, всё равно будут прочитаны).")

    summary = out_dir / "summary.csv"
    if not summary.exists():
        print(f"  summary.csv не найден в {out_dir} — ветка solvation не дала результатов.")
        return {}
    with open(summary, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = {row["name"].upper(): row for row in reader}
        if "dG_per_layer_kcal" not in (reader.fieldnames or []):
            print("\n  !!! В summary.csv нет столбцов ΔG — в WSL лежит СТАРАЯ версия "
                  f"amyloid_illustrator_batch.py ({wsl_script}). Замените её на версию с извлечением ΔG "
                  "и перезапустите с foldx=False (FoldX пересчитывать не нужно).\n")
    return rows


# ============================================================================
# Ветка 2 — FoldX на 8-слойных моделях
# ============================================================================
def build_8_layer_models(ids: list[str], work_root: Path, target_layers: int = N_LAYERS
                         ) -> tuple[dict[str, dict], dict[str, Path]]:
    """Оркестратор v2 -> processed CIF -> PDB. Возвращает ({ID: report}, {ID: путь к pdb})."""
    from amyloid_processor_orchestrator_v2 import AmyloidOrchestratorV2
    from amyloid_processor_v4 import convert_cif_to_pdb

    download_dir = work_root / "downloaded_structures"
    processed_dir = work_root / "processed_cif"
    pdb_dir = work_root / "processed_pdb"

    print("\n" + "=" * 60)
    print(f"FOLDX, шаг 1 — достройка до {target_layers} слоёв (оркестратор v2)")
    print("=" * 60)
    orchestrator = AmyloidOrchestratorV2(target_layers=target_layers)
    reports = orchestrator.process_batch_from_ids(ids, download_dir, processed_dir)

    cif_files = []
    for r in reports:
        if r.get("status") == "skipped":
            continue
        stem = Path(r["file"]).stem.replace("_full_structure", "")
        cand = processed_dir / f"{stem}_processed.cif"
        if cand.exists():
            cif_files.append(cand)
    pdb_paths = convert_cif_to_pdb(processed_dir, pdb_dir, cif_files=cif_files) if cif_files else []

    try:
        from amyloid_review_report import generate_review_report
        rep = generate_review_report(reports, work_root / "review_report.html")
        print(f"\nHTML-отчёт по достройке: {Path(rep).resolve()}")
    except Exception as e:  # noqa: BLE001 — отчёт не должен ронять расчёт
        print(f"  (HTML-отчёт не построен: {e})")

    return ({code_from_report(r): r for r in reports},
            {code_from_pdb(Path(p)): Path(p) for p in pdb_paths})


def find_rotabase(foldx_executable: str, rotabase_path=None) -> Path | None:
    """rotabase.txt нужен FoldX 4, когда в структуре есть неполные остатки (их боковые цепи
    достраиваются). Если путь не задан — ищем рядом с foldx.exe."""
    if rotabase_path:
        return Path(rotabase_path)
    cand = Path(foldx_executable).parent / "rotabase.txt"
    return cand if cand.exists() else None


def run_foldx_branch(pdb_by_code: dict[str, Path], work_root: Path,
                     foldx_executable: str = FOLDX_EXECUTABLE, rotabase_path=ROTABASE_PATH,
                     use_repair: bool = False, n_layers: int = N_LAYERS,
                     core_range: tuple[int, int] = CORE_RANGE,
                     central: bool = False, central_layer: int = CENTRAL_LAYER,
                     total: bool = False,
                     delay_between_files: float = 3.0, retries: int = 2,
                     retry_delay: float = 10.0) -> dict[str, dict]:
    """Ваши калькуляторы FoldX на готовых 8-слойных PDB. Возвращает {ID: результаты}."""
    from Stability_calculator import FoldXCLIStabilityCalculator
    from foldx_common import LayerRangeCalculator

    rotabase_path = find_rotabase(foldx_executable, rotabase_path)
    if rotabase_path:
        print(f"rotabase.txt: {rotabase_path}")
    else:
        print("ВНИМАНИЕ: rotabase.txt не найден рядом с FoldX и не задан (ROTABASE_PATH) — "
              "структуры с неполными остатками упадут с \"Error, can't open rotabase.txt\".")

    # ВАЖНО (из истории отладки): рабочая папка FoldX — ASCII, без пробелов и кириллицы
    foldx_work = work_root / ("foldx_work_repair" if use_repair else "foldx_work")
    stab = FoldXCLIStabilityCalculator(foldx_executable=foldx_executable, work_dir=foldx_work,
                                      rotabase_path=rotabase_path, use_repair=use_repair)
    layer_calc = LayerRangeCalculator(foldx_executable=foldx_executable, work_dir=foldx_work,
                                      rotabase_path=rotabase_path, use_repair=use_repair,
                                      n_layers=n_layers, layer_start=core_range[0],
                                      layer_end=core_range[1])
    cs, ce = core_range
    n_core = ce - cs + 1

    print("\n" + "=" * 60)
    print(f"FOLDX, шаг 2 — расчёт ΔG: dG({cs}-{ce})/{n_core}"
          + (f", dG(1-{n_layers})/{n_layers}" if total else "")
          + (f", центральный слой {central_layer}" if central else "") + f"; repair={use_repair}")
    print("=" * 60)

    out: dict[str, dict] = {}
    for i, (code, pdb) in enumerate(sorted(pdb_by_code.items())):
        if i and delay_between_files:
            time.sleep(delay_between_files)
        print(f"{code} ({pdb.name})")
        row = {"foldx_repair": use_repair, "foldx_status": "ok", "foldx_error": ""}
        errors = []

        if total:
            try:
                dg = with_retries(stab.calculate_stability, pdb, retries=retries, retry_delay=retry_delay)
                row["foldx_dG_total_1to8"] = r3(dg)
                row["foldx_dG_per_layer_1to8"] = r3(dg / n_layers)
                print(f"  dG(1-{n_layers}) = {dg:.3f}  -> на слой {dg / n_layers:.3f} kcal/mol")
            except Exception as e:  # noqa: BLE001
                errors.append(f"Stability: {e}")
                print(f"  ОШИБКА Stability: {e}")

        try:
            core = with_retries(layer_calc.calculate_layer_range_dG, pdb,
                                retries=retries, retry_delay=retry_delay)
            row["foldx_dG_core"] = r3(core["dG"])
            row["foldx_dG_per_layer_core"] = r3(core["dG"] / n_core)
            row["foldx_core_n_residues"] = core["n_residues"]
            print(f"  dG({cs}-{ce}) = {core['dG']:.3f}  -> на слой {core['dG'] / n_core:.3f} kcal/mol "
                  f"({core['n_residues']} ост.)")
        except Exception as e:  # noqa: BLE001
            errors.append(f"core {cs}-{ce}: {e}")
            print(f"  ОШИБКА dG({cs}-{ce}): {e}")

        if central:
            try:
                c = with_retries(layer_calc.calculate_layer_range_dG, pdb,
                                 layer_start=central_layer, layer_end=central_layer,
                                 retries=retries, retry_delay=retry_delay)
                row["foldx_dG_central_layer"] = r3(c["dG"])
                print(f"  слой {central_layer}: {c['dG']:.3f} kcal/mol")
            except Exception as e:  # noqa: BLE001
                errors.append(f"central {central_layer}: {e}")
                print(f"  ОШИБКА слой {central_layer}: {e}")

        if errors:
            row["foldx_status"] = "partial" if len(errors) < 1 + int(total) + int(central) else "error"
            row["foldx_error"] = " | ".join(str(x)[:300] for x in errors)
        out[code] = row
    return out


# ============================================================================
# Сводная таблица
# ============================================================================
COLUMNS = [
    "pdb_id", "title", "resolution_A",
    # solvation (Sawaya) — исходная структура
    "solv_status", "solv_dG_per_layer", "solv_dG_per_residue", "solv_n_chains_in_layer",
    "solv_dG_per_chain", "solv_incomplete_residues", "solv_incomplete_dropped", "solv_message",
    # FoldX — 8-слойная модель
    "build_status", "build_method", "build_download_source", "build_severity",
    "build_categories", "initial_layers", "n_built_before", "n_built_after",
    "foldx_repair", "foldx_dG_total_1to8", "foldx_dG_per_layer_1to8",
    "foldx_dG_core", "foldx_dG_per_layer_core", "foldx_core_n_residues",
    "foldx_dG_central_layer", "foldx_status", "foldx_error",
]


def merge_rows(ids: list[str], solv: dict, reports: dict, foldx: dict) -> list[dict]:
    rows = []
    for code in ids:
        s, r, fx = solv.get(code, {}), reports.get(code, {}), foldx.get(code, {})
        row = {
            "pdb_id": code,
            "title": s.get("title", ""),
            "resolution_A": s.get("reso", ""),
            "solv_status": s.get("status", "not_run" if not solv else "missing"),
            "solv_dG_per_layer": s.get("dG_per_layer_kcal", ""),
            "solv_dG_per_residue": s.get("dG_per_residue_kcal", ""),
            "solv_n_chains_in_layer": s.get("n_chains_in_layer", ""),
            "solv_dG_per_chain": s.get("dG_per_chain_kcal", ""),
            "solv_incomplete_residues": s.get("incomplete_residues", ""),
            "solv_incomplete_dropped": s.get("incomplete_dropped", ""),
            "solv_message": s.get("message", ""),
            "build_status": r.get("status", "not_run" if not reports else "missing"),
            "build_method": r.get("method", ""),
            "build_download_source": r.get("download_source", ""),
            "build_severity": r.get("severity", ""),
            "build_categories": ",".join(r.get("review_categories", []) or []),
            "initial_layers": r.get("initial_layers", ""),
            "n_built_before": r.get("n_built_before", ""),
            "n_built_after": r.get("n_built_after", ""),
        }
        row.update(fx)
        if not fx and reports and r.get("status") != "skipped":
            row["foldx_status"] = "no_pdb"
        rows.append(row)
    return rows


# Короткая итоговая таблица: ID | старая методика (FoldX, слои 2-7, на слой) | solvation на слой | solvation на остаток
SUMMARY_COLUMNS = {
    "pdb_id": "PDB ID",
    "foldx_dG_per_layer_core": "FoldX dG(2-7)/6, kcal/mol per layer",
    "solv_dG_per_layer": "Solvation dG, kcal/mol per layer",
    "solv_dG_per_residue": "Solvation dG, kcal/mol per residue",
}


def write_combined(rows: list[dict], path: Path) -> None:
    """Пишет подробную таблицу (path) и короткую energy_summary.csv рядом с ней."""
    # utf-8-sig — чтобы Excel сразу открыл кириллицу правильно
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow(row)

    summary = Path(path).with_name("energy_summary.csv")
    with open(summary, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(SUMMARY_COLUMNS.values())
        for row in rows:
            w.writerow([row.get(k, "") if row.get(k) is not None else "" for k in SUMMARY_COLUMNS])

    print(f"\nИтоговая таблица:   {summary.resolve()}")
    print(f"Подробная таблица:  {Path(path).resolve()}")


# ============================================================================
# Главная функция
# ============================================================================
def run_energy_pipeline(ids: list[str], out_dir: Path,
                        solvation: bool = True, foldx: bool = True,
                        use_repair: bool = False, foldx_central: bool = False,
                        foldx_total: bool = False,
                        existing_pdb_dir: Path | None = None,
                        solvation_png: bool = True, solvation_params: Path | None = None,
                        solvation_drop_incomplete: bool = False,
                        foldx_executable: str = FOLDX_EXECUTABLE, rotabase_path=ROTABASE_PATH,
                        wsl_distro: str | None = WSL_DISTRO,
                        wsl_script: str = WSL_ILLUSTRATOR_SCRIPT) -> list[dict]:
    """
    ids               — список PDB ID.
    out_dir           — общая папка запуска. ДОЛЖНА быть ASCII-путём без пробелов
                        и кириллицы (иначе FoldX ломается — см. историю отладки).
    existing_pdb_dir  — папка с уже готовыми *_processed.pdb: тогда достройка
                        пропускается и FoldX считается сразу по ним (полей
                        n_built_* в таблице при этом не будет).
    """
    ids = list(dict.fromkeys(x.strip().upper() for x in ids if x.strip()))
    out_dir = Path(out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    if not str(out_dir).isascii() or " " in str(out_dir):
        raise ValueError(f"out_dir должен быть ASCII-путём без пробелов (FoldX): {out_dir}")
    combined = out_dir / "energy_combined.csv"

    # результаты прошлого запуска в этой же папке: ветку, которую сейчас НЕ запускаем,
    # берём оттуда (например, перезапуск только solvation не стирает уже посчитанный FoldX)
    previous: dict[str, dict] = {}
    if combined.exists():
        with open(combined, newline="", encoding="utf-8-sig") as f:
            previous = {r["pdb_id"].upper(): r for r in csv.DictReader(f)}
    keep_prefixes = tuple(
        ([] if solvation else ["solv_", "title", "resolution_A"]) +
        ([] if foldx else ["build_", "foldx_", "initial_layers", "n_built_"]))

    def with_previous(rows: list[dict]) -> list[dict]:
        if keep_prefixes:
            for row in rows:
                old = previous.get(row["pdb_id"], {})
                for k, v in old.items():
                    if k.startswith(keep_prefixes):
                        row[k] = v
        # структуры из прошлых запусков, которых нет в текущем списке, сохраняются как были
        # (дозапуск 2 структур в ту же папку не стирает остальные строки)
        done = {r["pdb_id"] for r in rows}
        new_by_id = {r["pdb_id"]: r for r in rows}
        merged = [new_by_id.get(code, old) for code, old in previous.items()]
        merged += [r for r in rows if r["pdb_id"] not in previous]
        return merged if previous else rows

    solv, reports, fx = {}, {}, {}

    if solvation:
        solv = run_solvation_branch(ids, out_dir / "solvation_sawaya", png=solvation_png,
                                    params_csv=solvation_params, distro=wsl_distro,
                                    drop_incomplete=solvation_drop_incomplete,
                                    wsl_script=wsl_script)
        write_combined(with_previous(merge_rows(ids, solv, reports, fx)), combined)   # промежуточно

    if foldx:
        foldx_root = out_dir / "foldx_8layers"
        foldx_root.mkdir(parents=True, exist_ok=True)
        if existing_pdb_dir:
            pdbs = {code_from_pdb(p): p for p in sorted(Path(existing_pdb_dir).glob("*_processed.pdb"))}
            pdbs = {c: p for c, p in pdbs.items() if c in ids}
            missing = [c for c in ids if c not in pdbs]
            if missing:
                print(f"  нет готовых *_processed.pdb для: {missing}")
        else:
            reports, pdbs = build_8_layer_models(ids, foldx_root)
        fx = run_foldx_branch(pdbs, foldx_root, foldx_executable=foldx_executable,
                              rotabase_path=rotabase_path, use_repair=use_repair,
                              central=foldx_central, total=foldx_total)

    rows = with_previous(merge_rows(ids, solv, reports, fx))
    write_combined(rows, combined)

    print("\n" + "=" * 60)
    print(f"{'ID':6} {'FoldX 2-7/6':>12} {'solv/layer':>11} {'solv/res':>9}")
    for r in rows:
        print(f"{r['pdb_id']:6} {str(r.get('foldx_dG_per_layer_core') or '—'):>12} "
              f"{str(r.get('solv_dG_per_layer') or '—'):>11} "
              f"{str(r.get('solv_dG_per_residue') or '—'):>9}")
    return rows


if __name__ == "__main__":
    IDS = [
        "9JSU", "9JST", "9JSW", "8EC7", "7F29", "7SP1", "8YAC", "6NZN",
    ]
    OUT_DIR = Path("./energy_run")   # ASCII, без пробелов

    run_energy_pipeline(
        IDS, OUT_DIR,
        solvation=True,          # ветка Sawaya (WSL), исходная структура
        foldx=True,              # ветка FoldX, 8-слойная модель
        use_repair=False,        # RepairPDB перед FoldX
        foldx_central=False,     # дополнительно центральный слой 4
        foldx_total=False,       # дополнительно dG(1-8)/8 (FoldX Stability) — +1 прогон FoldX на структуру
        solvation_drop_incomplete=False,  # удалять остатки с недостающими атомами (иначе Sawaya на них падает)
        existing_pdb_dir=None,   # Path("./pdb_output_orchestrated_v2") — пропустить достройку
    )
