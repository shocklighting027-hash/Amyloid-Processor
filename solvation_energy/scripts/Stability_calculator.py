# Расчёт стабильности (ΔG, kcal/mol) для каждой обработанной 8-слойной
# структуры через FoldX (команда Stability), с делением на число слоёв
# и записью результата в CSV.
#
# Это развитие Stability_calculator_no_repair.py — можно использовать
# как прямую замену (при USE_REPAIR=False поведение идентично исходному,
# с учётом фикса про --pdb-dir, см. ниже). Отличия:
#   1. Переключатель USE_REPAIR — можно прогнать батч дважды (с RepairPDB
#      перед Stability и без) и сравнить результаты в двух CSV.
#   2. Исправлен вызов FoldX: убраны --pdb-dir/--output-dir — на реальной
#      установке (FoldX 4) они ломались с ошибкой "the argument (...) for
#      option '--pdb-dir' is invalid" (см. историю отладки; подтверждено
#      ручным прогоном в PowerShell).
#   3. В CSV добавлена колонка "repair", чтобы результаты с repair и без
#      нельзя было перепутать, даже если случайно свести два CSV в один.
#
# Низкоуровневая работа с FoldX (запуск, RepairPDB) — в foldx_common.py,
# он должен лежать рядом с этим файлом (или быть на sys.path).

from pathlib import Path
from abc import ABC, abstractmethod
import csv
import time

from foldx_common import check_executable, prepare_run_dir, run_foldx, repair_structure


class StabilityCalculator(ABC):
    """
    Абстракция над инструментом расчёта стабильности одной структуры —
    позволяет подменить бэкенд, не трогая StabilityBatchProcessor.
    """

    @abstractmethod
    def calculate_stability(self, pdb_path: Path) -> float:
        """Возвращает суммарную ΔG (total energy) в kcal/mol. Должен
        бросать исключение при ошибке — StabilityBatchProcessor сам
        решает, как её обработать."""
        raise NotImplementedError


class FoldXCLIStabilityCalculator(StabilityCalculator):
    """
    Запускает FoldX напрямую через командную строку (команда Stability).
    Если use_repair=True — перед Stability запускается RepairPDB, и
    Stability считается уже на отрепарированном файле.
    """

    def __init__(self, foldx_executable: str = "foldx", work_dir: Path = None,
                 rotabase_path: str = None, timeout: int = 900,
                 use_repair: bool = False):
        self.foldx_executable = foldx_executable
        self.work_dir = Path(work_dir) if work_dir else Path("./foldx_work")
        self.work_dir.mkdir(parents=True, exist_ok=True)
        self.rotabase_path = Path(rotabase_path) if rotabase_path else None
        self.timeout = timeout
        self.use_repair = use_repair
        check_executable(self.foldx_executable)

    def calculate_stability(self, pdb_path: Path) -> float:
        pdb_path = Path(pdb_path)
        run_dir, local_pdb = prepare_run_dir(self.work_dir, pdb_path, self.rotabase_path)
        pdb_name = local_pdb.name

        if self.use_repair:
            repaired = repair_structure(self.foldx_executable, run_dir, pdb_name,
                                        timeout=self.timeout)
            pdb_name = repaired.name   # дальше Stability считается уже на отрепарированном файле

        run_foldx(self.foldx_executable, "Stability", pdb_name, run_dir, timeout=self.timeout)
        return self._parse_stability_output(run_dir, Path(pdb_name).stem)

    @staticmethod
    def _parse_stability_output(run_dir: Path, pdb_stem: str) -> float:
        candidates = sorted(run_dir.glob(f"{pdb_stem}*_ST.fxout"))
        if not candidates:
            candidates = sorted(run_dir.glob("*_ST.fxout"))
        if not candidates:
            raise FileNotFoundError(
                f"Не найден выходной файл FoldX (*_ST.fxout) в {run_dir} — команда "
                f"Stability, похоже, не отработала. Проверьте лог выше и наличие "
                f"rotabase.txt в рабочей директории.")
        output_file = candidates[0]

        with open(output_file) as f:
            lines = [line.strip() for line in f if line.strip()]
        if not lines:
            raise ValueError(f"Файл {output_file} пуст.")

        last_line = lines[-1]
        parts = last_line.split("\t")
        if len(parts) < 2:
            parts = last_line.split()
        if len(parts) < 2:
            raise ValueError(
                f"Не удалось разобрать строку результата FoldX: '{last_line}' "
                f"в файле {output_file} (ожидались колонки через таб/пробел, "
                f"вторая колонка — total energy).")

        try:
            total_dG = float(parts[1])
        except ValueError as e:
            raise ValueError(
                f"Вторая колонка ('{parts[1]}') в '{last_line}' ({output_file}) "
                f"не число — проверьте формат вручную: {e}")

        return total_dG


class StabilityBatchProcessor:
    """
    Обходит папку с *_processed.pdb файлами, для каждого вызывает
    calculate_stability, делит результат на число слоёв и пишет всё в CSV.
    """

    def __init__(self, calculator: FoldXCLIStabilityCalculator, n_layers: int = 8,
                 delay_between_files: float = 3.0, retries: int = 2,
                 retry_delay: float = 10.0):
        self.calculator = calculator
        self.n_layers = n_layers
        self.delay_between_files = delay_between_files
        self.retries = retries
        self.retry_delay = retry_delay

    @staticmethod
    def _extract_pdb_code(filename: str) -> str:
        stem = Path(filename).stem
        return stem.split("_processed")[0].split("_")[0]

    def _calculate_with_retries(self, pdb_file: Path) -> float:
        last_error = None
        for attempt in range(1, self.retries + 2):
            try:
                return self.calculator.calculate_stability(pdb_file)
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

        results = []
        for i, pdb_file in enumerate(files):
            if i > 0 and self.delay_between_files > 0:
                time.sleep(self.delay_between_files)

            code = self._extract_pdb_code(pdb_file.name)
            print(f"Обработка {pdb_file.name} (код: {code}, "
                  f"repair={self.calculator.use_repair})...")
            try:
                total_dG = self._calculate_with_retries(pdb_file)
                per_layer_dG = total_dG / self.n_layers
                print(f"  ΔG всего = {total_dG:.3f} kcal/mol, "
                      f"на слой (÷{self.n_layers}) = {per_layer_dG:.3f} kcal/mol")
                results.append({
                    "pdb_code": code,
                    "file": pdb_file.name,
                    "repair": self.calculator.use_repair,
                    "Stability (kcal/mol)": round(total_dG, 3),
                    "per layer (kcal/mol)": round(per_layer_dG, 3),
                    "status": "ok",
                })
            except Exception as e:
                print(f"  ОШИБКА (после {self.retries + 1} попыток): {e}")
                results.append({
                    "pdb_code": code,
                    "file": pdb_file.name,
                    "repair": self.calculator.use_repair,
                    "Stability (kcal/mol)": None,
                    "per layer (kcal/mol)": None,
                    "status": f"error: {e}",
                })

        self._write_csv(results, csv_output_path)
        return results

    @staticmethod
    def _write_csv(results: list, csv_output_path: Path):
        csv_output_path = Path(csv_output_path)
        fieldnames = ["pdb_code", "file", "repair",
                      "Stability (kcal/mol)", "per layer (kcal/mol)", "status"]
        with open(csv_output_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for row in results:
                writer.writerow(row)
        print(f"\nРезультаты сохранены в {csv_output_path}")


if __name__ == "__main__":
    # --- Настройки под вашу установку FoldX ---
    PDB_DIR = Path("./pdb_output")               # папка с *_processed.pdb
    CSV_OUTPUT = Path("./stability_results.csv")  # базовое имя — суффикс добавится автоматически
    N_LAYERS = 8
    USE_REPAIR = False   # <-- переключатель: прогоните True и False, сравните два CSV

    FOLDX_EXECUTABLE = r"C:\Users\iliam\Desktop\FoldX\foldx_20261231.exe"
    ROTABASE_PATH = None              # путь к rotabase.txt, если он не рядом с foldx

    calculator = FoldXCLIStabilityCalculator(
        foldx_executable=FOLDX_EXECUTABLE,
        work_dir=Path("./foldx_work"),
        rotabase_path=ROTABASE_PATH,
        use_repair=USE_REPAIR,
    )

    processor = StabilityBatchProcessor(
        calculator, n_layers=N_LAYERS,
        delay_between_files=3.0,
        retries=2,
        retry_delay=10.0,
    )

    suffix = "_repaired" if USE_REPAIR else "_no_repair"
    out_path = CSV_OUTPUT.with_stem(CSV_OUTPUT.stem + suffix)
    processor.process_folder(PDB_DIR, out_path)
