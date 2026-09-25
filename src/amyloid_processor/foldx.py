# Общая инфраструктура для скриптов расчёта стабильности через FoldX:
# запуск FoldX по CLI (Stability, RepairPDB, SequenceDetail), парсинг
# вывода SequenceDetail, определение соответствия "цепь -> слой" в
# 8-слойных структурах, выпущенных amyloid_processor, и общий калькулятор
# для СУММЫ по-остаточной энергии произвольного диапазона слоёв (нужен
# и для "слои 2-7", и для "самый внутренний слой" — это буквально один и
# тот же механизм с разными границами диапазона).
#
# ВАЖНО — подтверждено вручную на реальной установке (FoldX 4, Windows):
#   1. --pdb-dir / --output-dir ломают вызов с ошибкой "the argument (...)
#      for option '--pdb-dir' is invalid" — рабочий вариант: НЕ передавать
#      эти флаги вообще, полагаясь на cwd процесса (см. run_foldx ниже).
#   2. *_ST.fxout (Stability) — без заголовка, данные сразу с первой
#      строки. Формат SD_*.fxout (SequenceDetail) той же природы (по
#      документации FoldX — фиксированный порядок колонок), парсится
#      так же, без ожидания заголовка — но с печатью первых строк для
#      визуальной проверки перед батчем (см. parse_sequence_detail).
#   3. RepairPDB даёт файл "<stem>_Repair.pdb" — но ищем по маске, а не
#      жёстко по одному имени, на случай различий между версиями FoldX.

from pathlib import Path
import subprocess
import shutil
import csv
import time


class FoldXError(RuntimeError):
    pass


# --- Низкоуровневые операции с FoldX ---------------------------------

def check_executable(foldx_executable: str):
    if shutil.which(foldx_executable) is None and not Path(foldx_executable).exists():
        raise FileNotFoundError(
            f"Не найден исполняемый файл FoldX '{foldx_executable}'. "
            f"Укажите полный путь через foldx_executable=, либо добавьте FoldX в PATH.")


def prepare_run_dir(work_dir: Path, pdb_path: Path, rotabase_path: Path = None) -> tuple:
    """Копирует pdb (и rotabase.txt, если указан) в отдельную подпапку
    work_dir/<имя_файла_без_расширения>. work_dir ДОЛЖЕН быть ASCII-путём
    без пробелов и кириллицы (см. историю отладки) — здесь не проверяется
    повторно, предполагается, что вызывающий код это уже обеспечил."""
    run_dir = work_dir / pdb_path.stem
    run_dir.mkdir(parents=True, exist_ok=True)
    local_pdb = run_dir / pdb_path.name
    shutil.copy(pdb_path, local_pdb)
    if rotabase_path is not None:
        rotabase_dest = run_dir / "rotabase.txt"
        # Всегда перезаписываем при несовпадении размера — см. пояснение
        # в истории разработки (битая частичная копия иначе остаётся
        # навсегда и стабильно ломает каждый повтор).
        src_size = rotabase_path.stat().st_size
        if not rotabase_dest.exists() or rotabase_dest.stat().st_size != src_size:
            shutil.copy(rotabase_path, rotabase_dest)
    return run_dir, local_pdb


def run_foldx(foldx_executable: str, command: str, pdb_name: str, run_dir: Path,
              timeout: int = 900):
    """
    Запускает FoldX внутри run_dir. НЕ передаёт --pdb-dir/--output-dir —
    на реальной установке (FoldX 4) эти флаги ломают вызов с "invalid
    argument"; cwd=run_dir и так указывает FoldX'у туда же (подтверждено
    ручным прогоном в PowerShell).
    """
    run_dir_abs = run_dir.resolve()
    cmd = [foldx_executable, f"--command={command}", f"--pdb={pdb_name}"]
    result = subprocess.run(cmd, cwd=run_dir_abs, capture_output=True, text=True,
                            timeout=timeout)
    if result.returncode != 0:
        raise FoldXError(
            f"FoldX (--command={command}) завершился с ошибкой для {pdb_name} "
            f"(код {result.returncode}).\n"
            f"stdout (конец): ...{result.stdout[-1500:]}\n"
            f"stderr (конец): ...{result.stderr[-1500:]}")
    return result


def repair_structure(foldx_executable: str, run_dir: Path, pdb_name: str,
                     timeout: int = 900) -> Path:
    """
    Запускает RepairPDB на pdb_name (уже лежащем в run_dir) и возвращает
    путь к отрепарированному файлу. Стандартное имя выхода RepairPDB —
    "<stem>_Repair.pdb", но ищем по маске (та же защита, что и в парсинге
    *_ST.fxout) — на случай различий между версиями FoldX.
    """
    run_foldx(foldx_executable, "RepairPDB", pdb_name, run_dir, timeout=timeout)
    stem = Path(pdb_name).stem
    candidates = (sorted(run_dir.glob(f"{stem}*_Repair.pdb")) or
                 sorted(run_dir.glob("*_Repair.pdb")))
    if not candidates:
        raise FoldXError(
            f"RepairPDB отработал без ошибки, но файл '*_Repair.pdb' не найден в "
            f"{run_dir} — проверьте вручную, как называется выходной файл на вашей "
            f"версии FoldX, и поправьте маску поиска в repair_structure().")
    return candidates[0]


# --- Парсинг SequenceDetail (по-остаточное разложение энергии) -------

# Порядок колонок SD_*.fxout — из документации FoldX
# (https://foldxsuite.crg.eu/command/SequenceDetail), в том же порядке,
# в каком они там перечислены.
SD_COLUMNS = [
    "pdb", "three_letter", "chain", "pdb_seq_num", "omega", "phi", "psi",
    "sec_struct", "total", "backHbond", "sideHbond", "energy_VdW", "electro",
    "energy_SolvP", "energy_SolvH", "energy_vdwclash", "entrop_sc",
    "entrop_mc", "sloop_entropy", "mloop_entropy", "cis_bond",
    "energy_torsion", "backbone_vdwclash", "energy_dipole", "water",
    "disulfide", "energy_kon", "partcov", "energyIonisation",
    "hetero_backbone_hbond", "entr_complex", "hetero_sidechain_hbond",
    "sidechain_accessibility", "mainchain_accessibility",
    "sidechain_contact_ratio", "mainchain_contact_ratio", "ab_index",
]
_CHAIN_COL = SD_COLUMNS.index("chain")
_RESNUM_COL = SD_COLUMNS.index("pdb_seq_num")
_TOTAL_COL = SD_COLUMNS.index("total")
_THREE_LETTER_COL = SD_COLUMNS.index("three_letter")


def parse_sequence_detail(run_dir: Path, pdb_stem: str, verbose: bool = False) -> list:
    """
    Разбирает вывод уже отработавшей SequenceDetail (SD_*.fxout /
    *_SD.fxout) в список словарей {chain, pdb_seq_num, total, three_letter,
    ...остальные числовые колонки SD_COLUMNS (backHbond, sideHbond,
    energy_VdW, energy_SolvP, energy_SolvH и т.д.) — под собственными
    именами}. Формат — без заголовка, колонки в фиксированном порядке (см.
    SD_COLUMNS) — по аналогии с уже подтверждённым форматом *_ST.fxout на
    этой установке. Строки, которые не разбираются как ожидалось (мало
    колонок, нечисловой номер остатка), тихо пропускаются, а не роняют
    весь разбор — это, скорее всего, заголовок/комментарий, если он вдруг
    есть на вашей версии.

    verbose=True печатает первые 3 распознанные строки — сверьте вручную
    на ОДНОМ файле перед батчем, как и с исходным Stability-калькулятором.
    """
    candidates = (sorted(run_dir.glob(f"{pdb_stem}*_SD.fxout")) or
                 sorted(run_dir.glob("SD_*.fxout")) or
                 sorted(run_dir.glob("*_SD.fxout")))
    if not candidates:
        raise FoldXError(
            f"Не найден выходной файл FoldX (*_SD.fxout / SD_*.fxout) в {run_dir} — "
            f"команда SequenceDetail, похоже, не отработала.")
    output_file = candidates[0]

    with open(output_file) as f:
        lines = [line.rstrip("\n") for line in f if line.strip()]
    if not lines:
        raise ValueError(f"Файл {output_file} пуст.")

    non_numeric = {"pdb", "three_letter", "chain", "sec_struct"}
    numeric_cols = [c for c in SD_COLUMNS if c not in non_numeric]

    rows = []
    for line in lines:
        parts = line.split("\t")
        if len(parts) < len(SD_COLUMNS):
            parts = line.split()
        if len(parts) <= _TOTAL_COL:
            continue
        try:
            resnum = int(float(parts[_RESNUM_COL]))
            total = float(parts[_TOTAL_COL])
        except ValueError:
            continue
        row = {
            "chain": parts[_CHAIN_COL].strip(),
            "pdb_seq_num": resnum,
            "total": total,
            "three_letter": parts[_THREE_LETTER_COL].strip() if len(parts) > _THREE_LETTER_COL else "",
        }
        for col in numeric_cols:
            if col in row:  # total/pdb_seq_num уже выставлены выше
                continue
            idx = SD_COLUMNS.index(col)
            if idx < len(parts):
                try:
                    row[col] = float(parts[idx])
                except ValueError:
                    row[col] = None
            else:
                row[col] = None
        rows.append(row)

    if verbose:
        print(f"    [проверка формата SequenceDetail] первые строки {output_file.name}:")
        for r in rows[:3]:
            print(f"      chain={r['chain']!r} resnum={r['pdb_seq_num']} "
                  f"res={r['three_letter']!r} total={r['total']}")
        print(f"      ... всего распознано строк: {len(rows)}")

    if not rows:
        raise ValueError(
            f"Не удалось разобрать ни одной строки в {output_file} — сверьте формат "
            f"вручную (ожидались колонки через таб/пробел, chain=позиция "
            f"{_CHAIN_COL + 1}, total=позиция {_TOTAL_COL + 1} из {len(SD_COLUMNS)}).")
    return rows


# --- Определение "какая цепь к какому слою относится" ----------------

def get_layer_chain_map(pdb_path: Path, n_layers: int = 8) -> list:
    """
    Определяет соответствие "цепь -> слой" просто по порядку появления
    chain ID в PDB-файле, без обращения к отдельному манифесту.
    Основано на том, как amyloid_processor_v4.py пишет итоговую структуру
    (_assemble_and_write): сначала все цепи слоя 0, потом слоя 1, ...,
    слоя (n_layers-1), поровну по P цепей на слой — так что порядок
    появления chain ID в файле в точности соответствует порядку слоёв.

    Возвращает список длины n_layers: layer_chains[i] — список chain ID
    (0-индексация; слой 0 — один из концевых, слой n_layers-1 — другой).

    Бросает ValueError, если число цепей не делится на n_layers нацело —
    сигнал, что перед вами не совсем такой файл, каким его ожидает этот
    скрипт (лучше остановиться, чем угадывать).

    Работает на однобуквенных chain ID (стандартный legacy PDB) — этого
    достаточно для файлов, которые вообще смогли сконвертироваться в PDB
    (amyloid_processor уже предупреждает отдельно, если структура требует
    многобуквенных ID и легаси PDB её не потянет).
    """
    seen = []
    seen_set = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                chain_id = line[21].strip()
                if chain_id and chain_id not in seen_set:
                    seen.append(chain_id)
                    seen_set.add(chain_id)

    total_chains = len(seen)
    if total_chains == 0:
        raise ValueError(f"В {pdb_path} не найдено ни одной цепи (ATOM/HETATM).")
    if total_chains % n_layers != 0:
        raise ValueError(
            f"{pdb_path}: {total_chains} цепей не делится нацело на {n_layers} "
            f"слоёв (протофиламентов на слой должно быть целое число) — "
            f"проверьте файл вручную, автоматическое определение слоёв "
            f"здесь ненадёжно.")
    p = total_chains // n_layers
    return [seen[i * p:(i + 1) * p] for i in range(n_layers)]


# --- Общий калькулятор для диапазона слоёв (скрипты 2 и 3) -----------

class LayerRangeCalculator:
    """
    Считает суммарный вклад в ΔG (kcal/mol) остатков слоёв [layer_start,
    layer_end] (1-индексация, включительно) в n_layers-слойной структуре,
    при полном физическом присутствии ВСЕХ слоёв (в т.ч. вне диапазона).

    Это один и тот же механизм что для "слои 2-7" (layer_start=2,
    layer_end=7), что для "самый внутренний слой" (layer_start=layer_end=4)
    — разница только в границах диапазона, поэтому вынесено сюда одним
    классом, а не дублируется в двух скриптах.

    Метод: FoldX не умеет считать подмножество остатков напрямую (см.
    обсуждение) — SequenceDetail считает по-остаточное разложение на
    ПОЛНОЙ структуре (все слои физически присутствуют — правильное
    окружение для соседей), а мы сами суммируем total только по остаткам
    нужного диапазона слоёв, игнорируя вклад остальных. Так же считают
    и в опубликованных работах по термодинамике амилоидов (van der Kant/
    Louros/Rousseau/Schymkowitz, Structure 2022, StAmP-DB).
    """

    def __init__(self, foldx_executable: str = "foldx", work_dir: Path = None,
                 rotabase_path: str = None, timeout: int = 900,
                 use_repair: bool = False, n_layers: int = 8,
                 layer_start: int = 2, layer_end: int = 7,
                 verbose_first_file: bool = True):
        self.foldx_executable = foldx_executable
        self.work_dir = Path(work_dir) if work_dir else Path("./foldx_work")
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.rotabase_path = Path(rotabase_path) if rotabase_path else None
        self.timeout = timeout
        self.use_repair = use_repair
        self.n_layers = n_layers
        if not (1 <= layer_start <= layer_end <= n_layers):
            raise ValueError(
                f"layer_start={layer_start}, layer_end={layer_end} не укладываются "
                f"в диапазон 1..{n_layers}.")
        self.layer_start = layer_start   # 1-индексация — для человекочитаемых сообщений
        self.layer_end = layer_end
        self._layer_start_idx = layer_start - 1   # 0-индексация — для среза списка слоёв
        self._layer_end_idx = layer_end - 1
        self._first_run = True
        self.verbose_first_file = verbose_first_file
        check_executable(self.foldx_executable)

    def calculate_layer_range_dG(self, pdb_path: Path, layer_start: int = None,
                                 layer_end: int = None) -> dict:
        """
        layer_start/layer_end здесь — необязательный ПЕРЕОПРЕДЕЛЯЮЩИЙ диапазон
        для ЭТОГО конкретного файла (1-индексация, включительно). Если не
        заданы — используется диапазон, зафиксированный при создании
        калькулятора (self.layer_start/self.layer_end), как и раньше. Нужно
        для авто-диапазонов на структуру (см. layer_range_from_report) —
        у разных структур датасета настоящие/достроенные слои стоят в разных
        позициях, единый на весь батч диапазон (например, всегда "2-7") для
        части структур незаметно захватывает достроенные слои — см. разбор
        PMEL-тройки (9JST/9JSU/9JSW) и историю обсуждения.
        """
        if layer_start is None:
            layer_start = self.layer_start
        if layer_end is None:
            layer_end = self.layer_end
        if not (1 <= layer_start <= layer_end <= self.n_layers):
            raise ValueError(
                f"{pdb_path}: layer_start={layer_start}, layer_end={layer_end} не "
                f"укладываются в диапазон 1..{self.n_layers}.")
        layer_start_idx = layer_start - 1
        layer_end_idx = layer_end - 1

        pdb_path = Path(pdb_path)
        run_dir, local_pdb = prepare_run_dir(self.work_dir, pdb_path, self.rotabase_path)
        pdb_name = local_pdb.name
        working_pdb = local_pdb

        if self.use_repair:
            repaired = repair_structure(self.foldx_executable, run_dir, pdb_name,
                                        timeout=self.timeout)
            pdb_name = repaired.name
            working_pdb = repaired

        # Карту "слой -> цепи" строим по файлу, который РЕАЛЬНО пойдёт в
        # SequenceDetail (после Repair порядок/имена цепей не меняются,
        # но берём с фактически анализируемого файла для надёжности).
        layer_chains = get_layer_chain_map(working_pdb, n_layers=self.n_layers)
        target_chains = set()
        for i in range(layer_start_idx, layer_end_idx + 1):
            target_chains.update(layer_chains[i])

        run_foldx(self.foldx_executable, "SequenceDetail", pdb_name, run_dir,
                  timeout=self.timeout)
        verbose = self.verbose_first_file and self._first_run
        rows = parse_sequence_detail(run_dir, Path(pdb_name).stem, verbose=verbose)
        self._first_run = False

        target_rows = [r for r in rows if r["chain"] in target_chains]
        if not target_rows:
            raise ValueError(
                f"{pdb_path.name}: ни один остаток из ожидаемых цепей "
                f"({sorted(target_chains)}) не нашёлся в выводе SequenceDetail "
                f"(там встречаются цепи {sorted(set(r['chain'] for r in rows))}) "
                f"— похоже, карта слоёв определена неверно, проверьте вручную.")

        return {
            "dG": sum(r["total"] for r in target_rows),
            "n_residues": len(target_rows),
            "target_chains": sorted(target_chains),
            "layer_start": layer_start,
            "layer_end": layer_end,
        }


class LayerRangeBatchProcessor:
    def __init__(self, calculator: LayerRangeCalculator,
                 delay_between_files: float = 3.0, retries: int = 2,
                 retry_delay: float = 10.0):
        self.calculator = calculator
        self.delay_between_files = delay_between_files
        self.retries = retries
        self.retry_delay = retry_delay

    @staticmethod
    def _extract_pdb_code(filename: str) -> str:
        stem = Path(filename).stem
        return stem.split("_processed")[0].split("_")[0]

    def _calculate_with_retries(self, pdb_file: Path) -> dict:
        last_error = None
        for attempt in range(1, self.retries + 2):
            try:
                return self.calculator.calculate_layer_range_dG(pdb_file)
            except Exception as e:
                last_error = e
                if attempt <= self.retries:
                    print(f"  Попытка {attempt} не удалась ({e}), повтор через "
                          f"{self.retry_delay:.0f} сек...")
                    time.sleep(self.retry_delay)
        raise last_error

    def process_folder(self, pdb_dir: Path, csv_output_path: Path,
                       pattern: str = "*_processed.pdb") -> list:
        pdb_dir = Path(pdb_dir)
        files = sorted(pdb_dir.glob(pattern))
        if not files:
            print(f"В папке {pdb_dir} не найдено файлов по шаблону '{pattern}'.")
            return []

        c = self.calculator
        label = (f"слой {c.layer_start}" if c.layer_start == c.layer_end
                 else f"слои {c.layer_start}-{c.layer_end}")

        results = []
        for i, pdb_file in enumerate(files):
            if i > 0 and self.delay_between_files > 0:
                time.sleep(self.delay_between_files)
            code = self._extract_pdb_code(pdb_file.name)
            print(f"Обработка {pdb_file.name} (код: {code}, "
                  f"{label}, repair={c.use_repair})...")
            try:
                res = self._calculate_with_retries(pdb_file)
                print(f"  {res['n_residues']} остатков, суммарная ΔG = "
                      f"{res['dG']:.3f} kcal/mol (цепи: {', '.join(res['target_chains'])})")
                results.append({
                    "pdb_code": code, "file": pdb_file.name, "repair": c.use_repair,
                    "layers": label, "target chains": ",".join(res["target_chains"]),
                    "n residues": res["n_residues"],
                    "dG (kcal/mol)": round(res["dG"], 3),
                    "status": "ok",
                })
            except Exception as e:
                print(f"  ОШИБКА (после {self.retries + 1} попыток): {e}")
                results.append({
                    "pdb_code": code, "file": pdb_file.name, "repair": c.use_repair,
                    "layers": label, "target chains": None, "n residues": None,
                    "dG (kcal/mol)": None, "status": f"error: {e}",
                })

        self._write_csv(results, csv_output_path)
        return results

    @staticmethod
    def _write_csv(results: list, csv_output_path: Path):
        csv_output_path = Path(csv_output_path)
        fieldnames = ["pdb_code", "file", "repair", "layers", "target chains",
                      "n residues", "dG (kcal/mol)", "status"]
        with open(csv_output_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for row in results:
                writer.writerow(row)
        print(f"\nРезультаты сохранены в {csv_output_path}")


# --- Авто-диапазон "ядра" по фактической разметке настоящих/достроенных слоёв ---

def layer_range_from_report(report: dict, n_layers: int = 8) -> dict:
    """
    По отчёту amyloid_processor (report dict с полями n_built_before/
    n_built_after — их пишут main/bidirectional стратегии; для cluster_split
    этих полей нет, см. ValueError ниже) вычисляет ФАКТИЧЕСКИЙ диапазон
    настоящих (не достроенных) слоёв, и из него — диапазон "ядра" (настоящие
    слои, за вычетом обоих КОНЦОВ всей 8-слойной структуры — слоя 1 и слоя
    n_layers — независимо от того, настоящие они или достроенные), и
    "центральный" настоящий слой, ближайший к геометрическому центру.

    Раньше layer_start=2/layer_end=7 было зашито как константа на весь
    батч — это допущение неявно предполагает, что слои 1 и n_layers всегда
    настоящие, а между ними — сплошное настоящее ядро. Оно верно только
    когда n_built_before=0 и n_built_after<=1. При двусторонней достройке
    (bidirectional) — например, у всей PMEL-тройки (9JST/9JSU/9JSW,
    n_built_before=2, n_built_after=2) — реальными оказываются слои 3-6, а
    позиции 2 и 7 частично достроены; фиксированный диапазон "2-7" тогда
    незаметно включает в "ядро" энергию ДОСТРОЕННЫХ (не экспериментальных)
    координат. Важно: это не только проблема PMEL-тройки — то же самое
    происходит и при ОДНОНАПРАВЛЕННОЙ достройке, если настоящих слоёв
    меньше 7 (например, "6 настоящих + 2 достроено в конец" — тогда позиция
    7 из фиксированного диапазона "2-7" тоже достроена, просто с одного
    края, а не с двух) — такое встречается у большинства структур датасета,
    не только у тройки с коротким ядром.

    core_range = real_range ∩ [2, n_layers-1] — единая формула, которая
    одновременно (а) исключает оба конца структуры (эффект края, см. разбор
    9JST/9JSU/9JSW) и (б) исключает достроенные слои, в какую бы позицию
    они ни попали, при любой стратегии достройки.

    Возвращает:
      {
        "real_range": (first, last),        # 1-индексация, включительно
        "core_range": (start, end) | None,   # real_range ∩ [2, n_layers-1]
        "central_layer": int | None,         # элемент core_range, ближайший к центру
        "n_real": int,
      }
    core_range/central_layer — None, если валидного диапазона не существует
    (например, все настоящие слои сами являются концами структуры — тогда
    и "ядро", и "центральный слой" в смысле этого расчёта попросту не
    определены для этой структуры, это не баг, а честный признак того, что
    метода "2-7"/"центральный слой" для неё не хватает данных).
    """
    n_built_before = report.get("n_built_before")
    n_built_after = report.get("n_built_after")
    if n_built_before is None or n_built_after is None:
        raise ValueError(
            f"{report.get('file', '?')}: в отчёте нет полей n_built_before/"
            f"n_built_after — похоже, это результат cluster_split (другая схема "
            f"отчёта, там нет единой оси слоёв на всю структуру) или структура, "
            f"которую не удалось обработать (status={report.get('status')}). "
            f"Авто-диапазон здесь не применим, посчитайте вручную или пропустите.")

    n_real = n_layers - n_built_before - n_built_after
    if n_real <= 0:
        raise ValueError(
            f"{report.get('file', '?')}: n_built_before={n_built_before} + "
            f"n_built_after={n_built_after} >= n_layers={n_layers} — некорректные "
            f"данные отчёта (настоящих слоёв не остаётся).")

    first_real = n_built_before + 1          # 1-индексация
    last_real = n_layers - n_built_after
    real_range = (first_real, last_real)

    core_start = max(first_real, 2)
    core_end = min(last_real, n_layers - 1)
    if core_start > core_end:
        core_range = None
        central_layer = None
    else:
        core_range = (core_start, core_end)
        center = (n_layers + 1) / 2   # геометрический центр всей структуры (4.5 для 8 слоёв)
        central_layer = min(range(core_start, core_end + 1), key=lambda i: abs(i - center))

    return {
        "real_range": real_range,
        "core_range": core_range,
        "central_layer": central_layer,
        "n_real": n_real,
    }


def run_auto_layer_ranges(calculator: "LayerRangeCalculator", pdb_dir: Path,
                          reports_by_code: dict, csv_output_path: Path,
                          pattern: str = "*_processed.pdb",
                          delay_between_files: float = 3.0, retries: int = 2,
                          retry_delay: float = 10.0) -> list:
    """
    Как LayerRangeBatchProcessor, но диапазон "ядра" (и центральный слой)
    вычисляется ОТДЕЛЬНО ДЛЯ КАЖДОГО файла через layer_range_from_report —
    а не берётся фиксированным на весь батч из calculator.layer_start/
    layer_end (значения, с которыми создан calculator, здесь игнорируются
    для core/central — используются только его остальные настройки: FoldX,
    work_dir, rotabase, use_repair, n_layers).

    reports_by_code — словарь {pdb_code: report_dict}, например
    {r["file"].split("_full_structure")[0]: r for r in reports} из уже
    имеющихся в ноутбуке отчётов amyloid_processor (см. cell с
    orchestrator.process_batch_from_ids) — code сопоставляется с именем
    файла *_processed.pdb по тому же принципу, что и в
    LayerRangeBatchProcessor._extract_pdb_code.

    Пишет ОДИН CSV с обоими расчётами (core и central) сразу, плюс сами
    вычисленные диапазоны — для полной прослеживаемости, какой именно
    диапазон применён к какой структуре и почему.
    """
    pdb_dir = Path(pdb_dir)
    files = sorted(pdb_dir.glob(pattern))
    if not files:
        print(f"В папке {pdb_dir} не найдено файлов по шаблону '{pattern}'.")
        return []

    def extract_code(filename):
        stem = Path(filename).stem
        return stem.split("_processed")[0].split("_")[0]

    def with_retries(fn, *args, **kwargs):
        last_error = None
        for attempt in range(1, retries + 2):
            try:
                return fn(*args, **kwargs)
            except Exception as e:
                last_error = e
                if attempt <= retries:
                    print(f"  Попытка {attempt} не удалась ({e}), повтор через "
                          f"{retry_delay:.0f} сек...")
                    time.sleep(retry_delay)
        raise last_error

    results = []
    for i, pdb_file in enumerate(files):
        if i > 0 and delay_between_files > 0:
            time.sleep(delay_between_files)

        code = extract_code(pdb_file.name)
        print(f"Обработка {pdb_file.name} (код: {code}, repair={calculator.use_repair})...")

        report = reports_by_code.get(code)
        if report is None:
            print(f"  ПРОПУЩЕНО: нет отчёта amyloid_processor для кода '{code}' "
                  f"в reports_by_code.")
            results.append({"pdb_code": code, "file": pdb_file.name,
                            "repair": calculator.use_repair, "status": "no_report"})
            continue

        try:
            ranges = layer_range_from_report(report, n_layers=calculator.n_layers)
        except ValueError as e:
            print(f"  ПРОПУЩЕНО: {e}")
            results.append({"pdb_code": code, "file": pdb_file.name,
                            "repair": calculator.use_repair, "status": f"no_range: {e}"})
            continue

        row = {"pdb_code": code, "file": pdb_file.name, "repair": calculator.use_repair,
              "real_range": f"{ranges['real_range'][0]}-{ranges['real_range'][1]}",
              "n_real": ranges["n_real"]}

        if ranges["core_range"] is None:
            print(f"  core_range не определён (настоящие слои {ranges['real_range']} "
                  f"целиком на концах структуры) — пропускаю core/central.")
            row.update({"core_range": None, "core_n_layers": None, "core_dG": None,
                       "core_dG_per_layer": None, "core_n_residues": None,
                       "central_layer": None, "central_dG": None,
                       "central_n_residues": None, "status": "no_core_range"})
            results.append(row)
            continue

        cs, ce = ranges["core_range"]
        cl = ranges["central_layer"]
        n_core_layers = ce - cs + 1   # НЕ всегда 6 — например, 4 у PMEL-тройки
        try:
            core_res = with_retries(calculator.calculate_layer_range_dG, pdb_file,
                                    layer_start=cs, layer_end=ce)
            central_res = with_retries(calculator.calculate_layer_range_dG, pdb_file,
                                       layer_start=cl, layer_end=cl)
            print(f"  ядро (слои {cs}-{ce}, {n_core_layers} слоёв, {core_res['n_residues']} ост.): "
                  f"ΔG = {core_res['dG']:.3f} kcal/mol "
                  f"({core_res['dG'] / n_core_layers:.3f} на слой)")
            print(f"  центральный настоящий слой ({cl}, {central_res['n_residues']} ост.): "
                  f"ΔG = {central_res['dG']:.3f} kcal/mol")
            row.update({
                "core_range": f"{cs}-{ce}", "core_n_layers": n_core_layers,
                "core_dG": round(core_res["dG"], 3),
                "core_dG_per_layer": round(core_res["dG"] / n_core_layers, 3),
                "core_n_residues": core_res["n_residues"],
                "central_layer": cl, "central_dG": round(central_res["dG"], 3),
                "central_n_residues": central_res["n_residues"], "status": "ok",
            })
        except Exception as e:
            print(f"  ОШИБКА (после {retries + 1} попыток): {e}")
            row.update({"core_range": f"{cs}-{ce}", "core_n_layers": n_core_layers,
                       "core_dG": None, "core_dG_per_layer": None,
                       "core_n_residues": None, "central_layer": cl,
                       "central_dG": None, "central_n_residues": None,
                       "status": f"error: {e}"})
        results.append(row)

    csv_output_path = Path(csv_output_path)
    fieldnames = ["pdb_code", "file", "repair", "real_range", "n_real",
                 "core_range", "core_n_layers", "core_dG", "core_dG_per_layer",
                 "core_n_residues", "central_layer", "central_dG",
                 "central_n_residues", "status"]
    with open(csv_output_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in results:
            writer.writerow(r)
    print(f"\nРезультаты сохранены в {csv_output_path}")
    return results
