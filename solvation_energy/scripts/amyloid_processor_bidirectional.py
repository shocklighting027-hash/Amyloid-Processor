# Вариант основного скрипта с ДВУСТОРОННЕЙ достройкой недостающих слоёв —
# специально для структур, попавших в категорию "extrapolation_risk"
# (мало реальных слоёв, большая доля достройки — см. amyloid_processor_v3.py).
#
# Идея: вместо того чтобы применять R_avg/t_avg n_built раз подряд С ОДНОГО
# конца (что накапливает ошибку максимально сильно в одном направлении),
# делим достройку примерно поровну на оба конца — вперёд от последнего
# настоящего слоя и назад (обратным преобразованием) от первого настоящего
# слоя. Итог — то же число слоёв (строго 8), но максимальная "глубина"
# экстраполяции в любую сторону примерно вдвое меньше, а значит и
# накопленная ошибка меньше.
#
# Требует amyloid_processor_v3.py рядом (импортирует UniversalAmyloidProcessor
# и переопределяет только один метод — _build_extended_layers).

import numpy as np
from amyloid_processor_v4 import UniversalAmyloidProcessor


class BidirectionalAmyloidProcessor(UniversalAmyloidProcessor):
    """
    То же самое, что UniversalAmyloidProcessor, но достройка недостающих
    слоёв распределяется на оба конца (примерно поровну), а не идёт
    целиком с одного. Использовать для структур, которые основной скрипт
    пометил категорией "extrapolation_risk".
    """

    def _build_extended_layers(self, layers, R_avg, t_avg, n_built):
        layers = list(layers)

        n_after = n_built // 2
        n_before = n_built - n_after

        # Обратное преобразование (идти от слоя i к слою i-1). R_avg —
        # матрица поворота (ортогональная), поэтому обратная = транспонированная.
        R_inv = R_avg.T
        t_inv = -R_avg.T @ t_avg

        print(f"    (двусторонняя достройка: {n_after} слоёв вперёд от последнего "
              f"настоящего, {n_before} слоёв назад от первого настоящего — вместо "
              f"{n_built} подряд с одного конца)")

        # Достраиваем вперёд (после последнего настоящего слоя) — как в
        # обычной, однонаправленной стратегии.
        for _ in range(n_after):
            prev_layer = layers[-1]
            new_layer = []
            for chain in prev_layer:
                new_chain = chain.clone()
                for res in new_chain:
                    for atom in res:
                        p = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                        new_p = R_avg @ p + t_avg
                        atom.pos.x, atom.pos.y, atom.pos.z = new_p
                new_layer.append(new_chain)
            layers.append(new_layer)

        # Достраиваем назад (перед первым настоящим слоем) — обратным
        # преобразованием, вставляя в начало списка.
        for _ in range(n_before):
            first_layer = layers[0]
            new_layer = []
            for chain in first_layer:
                new_chain = chain.clone()
                for res in new_chain:
                    for atom in res:
                        p = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                        new_p = R_inv @ p + t_inv
                        atom.pos.x, atom.pos.y, atom.pos.z = new_p
                new_layer.append(new_chain)
            layers.insert(0, new_layer)

        return layers, n_before, n_after


if __name__ == "__main__":
    # Пример прямого запуска на одном файле — обычно используется через
    # amyloid_processor_orchestrator.py, но можно и напрямую для проверки.
    import sys
    from pathlib import Path

    if len(sys.argv) < 3:
        print("Использование: python amyloid_processor_bidirectional.py "
              "<входной .cif> <выходной .cif>")
        sys.exit(1)

    input_path = Path(sys.argv[1])
    output_path = Path(sys.argv[2])

    processor = BidirectionalAmyloidProcessor(target_layers=8)
    report = processor.process_structure(input_path, output_path)
    print("\n=== ОТЧЁТ ===")
    print(report)
