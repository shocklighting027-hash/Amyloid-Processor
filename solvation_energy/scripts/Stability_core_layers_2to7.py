# Расчёт энергии Гиббса ЯДРА фибриллы — слои 2-7 из 8 — с учётом
# физического присутствия концевых слоёв (1-го и 8-го) как окружения, но
# БЕЗ их собственного вклада в итоговую сумму.
#
# Метод (см. обсуждение — команда FoldX Stability не умеет считать
# подмножество остатков напрямую): SequenceDetail даёт по-остаточное
# разложение энергии, посчитанное на ПОЛНОЙ 8-слойной структуре (слои 1
# и 8 физически присутствуют — правильное окружение для соседних слоёв),
# а дальше мы сами суммируем колонку total только по остаткам слоёв 2-7,
# полностью игнорируя собственный вклад слоёв 1 и 8. Так же считают в
# опубликованных работах по термодинамике амилоидов (van der Kant/Louros/
# Rousseau/Schymkowitz, Structure 2022, StAmP-DB) — по-остаточные вклады
# считаются на полной структуре, нужное подмножество выбирается уже
# постфактум.
#
# Вся низкоуровневая логика (запуск FoldX, RepairPDB, парсинг
# SequenceDetail, определение "цепь -> слой", сам расчёт диапазона слоёв)
# — в foldx_common.py (LayerRangeCalculator/LayerRangeBatchProcessor), он
# должен лежать рядом с этим файлом. Этот скрипт — только конфигурация
# и точка входа.

from pathlib import Path

from foldx_common import LayerRangeCalculator, LayerRangeBatchProcessor


if __name__ == "__main__":
    # --- Настройки под вашу установку FoldX ---
    PDB_DIR = Path("./pdb_output")                   # папка с *_processed.pdb
    CSV_OUTPUT = Path("./stability_core_2to7.csv")    # базовое имя — суффикс добавится автоматически
    N_LAYERS = 8
    USE_REPAIR = False   # <-- тот же переключатель, что и в Stability_calculator.py

    FOLDX_EXECUTABLE = r"C:\Users\iliam\Desktop\FoldX\foldx_20261231.exe"
    ROTABASE_PATH = None

    calculator = LayerRangeCalculator(
        foldx_executable=FOLDX_EXECUTABLE,
        work_dir=Path("./foldx_work"),
        rotabase_path=ROTABASE_PATH,
        use_repair=USE_REPAIR,
        n_layers=N_LAYERS,
        layer_start=2,   # 1-индексация, включительно
        layer_end=7,
    )

    processor = LayerRangeBatchProcessor(
        calculator,
        delay_between_files=3.0,
        retries=2,
        retry_delay=10.0,
    )

    suffix = "_repaired" if USE_REPAIR else "_no_repair"
    out_path = CSV_OUTPUT.with_stem(CSV_OUTPUT.stem + suffix)
    processor.process_folder(PDB_DIR, out_path)
