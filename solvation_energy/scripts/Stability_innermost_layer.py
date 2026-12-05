# Расчёт энергии Гиббса САМОГО ВНУТРЕННЕГО слоя из 8 — с учётом
# физического присутствия всех остальных 7 слоёв как окружения, но БЕЗ
# их собственного вклада в итоговую сумму. Метод и обоснование — те же,
# что в Stability_core_layers_2to7.py (SequenceDetail на полной
# структуре, суммируем только нужные остатки) — см. комментарии там.
#
# ВАЖНО про "самый внутренний слой" при 8 слоях: у чётного числа слоёв
# нет единственного центрального — слои 4 и 5 (1-индексация) РАВНО
# удалены от обоих концов (по 3 слоя до ближайшего края с каждой
# стороны). Формально это "ничья", а не то, что один из них более
# "внутренний", чем другой. По умолчанию ниже взят слой 4 — просто как
# конкретный, воспроизводимый выбор. Если по смыслу вашей задачи важнее
# слой 5 — поменяйте INNERMOST_LAYER на 5. Если хочется не выбирать, а
# усреднить оба "центральных" слоя — раскомментируйте LAYER_END = 5 ниже
# (тогда диапазон станет "слои 4-5", и суммарная ΔG будет по обоим
# сразу, не поделённая пополам — при необходимости среднего на слой
# поделите сами на 2 в CSV).
#
# Вся низкоуровневая логика — в foldx_common.py, он должен лежать рядом.

from pathlib import Path

from foldx_common import LayerRangeCalculator, LayerRangeBatchProcessor


if __name__ == "__main__":
    # --- Настройки под вашу установку FoldX ---
    PDB_DIR = Path("./pdb_output")                        # папка с *_processed.pdb
    CSV_OUTPUT = Path("./stability_innermost_layer.csv")  # базовое имя — суффикс добавится автоматически
    N_LAYERS = 8
    USE_REPAIR = False   # <-- тот же переключатель, что и в остальных скриптах

    INNERMOST_LAYER = 4   # 1-индексация; см. пояснение про "ничью" 4/5 выше
    LAYER_END = INNERMOST_LAYER   # поставьте = 5, чтобы взять диапазон "4-5" вместо одного слоя

    FOLDX_EXECUTABLE = r"C:\Users\iliam\Desktop\FoldX\foldx_20261231.exe"
    ROTABASE_PATH = None

    calculator = LayerRangeCalculator(
        foldx_executable=FOLDX_EXECUTABLE,
        work_dir=Path("./foldx_work"),
        rotabase_path=ROTABASE_PATH,
        use_repair=USE_REPAIR,
        n_layers=N_LAYERS,
        layer_start=INNERMOST_LAYER,
        layer_end=LAYER_END,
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
