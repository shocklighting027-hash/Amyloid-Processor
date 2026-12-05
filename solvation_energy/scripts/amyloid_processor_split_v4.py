# Второй скрипт: split-режим для структур, которые не подходят под
# основное предположение amyloid_processor_v3.py (что ВСЕ протофиламенты
# связаны ОДНИМ общим винтовым преобразованием).
#
# Для некоторых структур (например 2KIB) это предположение неверно: там
# на самом деле НЕСКОЛЬКО независимых, тесно упакованных "суб-фибрилл",
# каждая со своим собственным регулярным rise/twist, но не связанных
# друг с другом единой симметрией (например, два антипараллельных листа
# в отдельном "steric zipper"). Из-за этого основной скрипт пытается
# притянуть их к общей трансформации и получает физически бессмысленный
# результат (см. флаг needs_review в его отчёте).
#
# Этот скрипт разбивает такую структуру на P независимых суб-фибрилл
# (используя ту же детекцию оси/P, что и основной скрипт), строит каждую
# суб-фибриллу отдельно (со своим собственным rise/twist), проверяет
# каждую на физическую вменяемость, и если все прошли проверку —
# объединяет их обратно в одну итоговую структуру из target_layers слоёв.
#
# Использование: возьмите ID структур, которые основной скрипт пометил
# как needs_review, впишите их в problem_ids ниже, и запустите.

from pathlib import Path
from collections import Counter
import numpy as np
import gemmi

from amyloid_processor_v4 import (
    UniversalAmyloidProcessor,
    download_structures,
    convert_cif_to_pdb,
    zip_pdb_output,
)


class SplitFibrilProcessor(UniversalAmyloidProcessor):
    """
    Переиспользует из UniversalAmyloidProcessor: очистку лигандов
    (_clean_ligands), вырезание ядра (_identify_core_range, _trim_chain),
    определение оси фибриллы (_estimate_fibril_axis), расчёт
    трансформации (_average_growth_transform, _layer_kabsch), генерацию
    имён цепей и сборку/запись структуры (_generate_chain_names,
    _assemble_and_write). Добавляет альтернативный путь обработки —
    process_structure_split — вместо единой process_structure.
    """

    def process_structure_split(self, input_path: Path, output_path: Path):
        doc = gemmi.read_structure(str(input_path))
        model = doc[0]

        raw_chains = [ch for ch in model if ch.get_polymer()]
        if not raw_chains:
            print(
                f"  ОШИБКА [{input_path.name}]: полимерные цепи не найдены, структура пропущена.")
            return {"file": input_path.name, "status": "skipped",
                    "note": "полимерные цепи не найдены"}

        # --- Очистка лигандов (та же логика, что и в основном скрипте) ---
        cleaned_chains = []
        all_removed = []
        for ch in raw_chains:
            new_ch, removed = self._clean_ligands(ch)
            cleaned_chains.append(new_ch)
            all_removed.extend(removed)
        raw_chains = cleaned_chains
        if all_removed:
            removed_counts = Counter(all_removed)
            removed_str = ", ".join(
                f"{name}×{count}" for name, count in removed_counts.most_common())
            print(
                f"  Удалены искусственные лиганды/буферные молекулы: {removed_str}")

        chain_lengths = [len(list(ch)) for ch in raw_chains]
        print(f"Обработка {input_path.name} (SPLIT-режим): полимерных цепей = {len(raw_chains)}, "
              f"длины цепей (остатков) = min {min(chain_lengths)}, max {max(chain_lengths)}")

        # --- Вырезание ядра (та же логика, что и в основном скрипте) ---
        core_range = self._identify_core_range(raw_chains)
        total_residues = len(
            set(res.seqid.num for ch in raw_chains for res in ch))
        min_reasonable_core = max(10, int(0.3 * total_residues))
        if core_range is not None:
            start, end = core_range
            core_len = end - start + 1
            if core_len < min_reasonable_core:
                print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: ядро подозрительно короткое "
                      f"({core_len} из {total_residues}) — обрезка отменяется.")
                core_range = None
        if core_range is None:
            core_chains = [ch.clone() for ch in raw_chains]
        else:
            start, end = core_range
            print(f"  Ядро определено как остатки {start}-{end}")
            core_chains = [self._trim_chain(ch, start, end)
                           for ch in raw_chains]

        # --- Ось фибриллы и проекции (та же логика, что _detect_layers) ---
        chain_data = []
        for ch in core_chains:
            atoms = [atom for res in ch for atom in res]
            if not atoms:
                continue
            coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms])
            chain_data.append({'chain': ch, 'pos': coords.mean(axis=0)})
        if len(chain_data) < 2:
            print(
                f"  ОШИБКА [{input_path.name}]: слишком мало цепей, структура пропущена.")
            return {"file": input_path.name, "status": "skipped", "note": "слишком мало цепей"}

        positions = np.array([d['pos'] for d in chain_data])
        axis_vec = self._estimate_fibril_axis(positions)
        if axis_vec is None:
            print(
                f"  ОШИБКА [{input_path.name}]: не удалось определить ось, структура пропущена.")
            return {"file": input_path.name, "status": "skipped", "note": "не удалось определить ось"}

        center = positions.mean(axis=0)
        for d in chain_data:
            d['proj'] = float(np.dot(d['pos'] - center, axis_vec))
        cd_sorted = sorted(chain_data, key=lambda d: d['proj'])
        n = len(cd_sorted)
        print(
            f"  Проекции центроидов цепей на ось: {[round(d['proj'], 2) for d in cd_sorted]}")

        # --- Подбор P (та же логика, что в основном скрипте) ---
        candidates = []
        for P in range(1, n // 2 + 1):
            if n % P != 0:
                continue
            n_layers_candidate = n // P
            if n_layers_candidate < 2:
                continue
            steps = np.array([cd_sorted[i + P]['proj'] -
                             cd_sorted[i]['proj'] for i in range(n - P)])
            if len(steps) == 0 or np.any(steps <= 0):
                continue
            mean_step = steps.mean()
            relstd = steps.std() / mean_step
            plausible = 2.5 <= mean_step <= 9.0
            candidates.append({'P': P, 'mean_step': mean_step,
                              'relstd': relstd, 'plausible': plausible})
        chosen = next(
            (c for c in candidates if c['plausible'] and c['relstd'] <= 0.15), None)
        if chosen is None:
            chosen = min(candidates, key=lambda c: c['relstd']) if candidates else {
                'P': 1}
        P = chosen['P']
        print(f"  Число суб-фибрилл (протофиламентов) P = {P}")

        if P < 2:
            print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: P=1 — делить нечего, "
                  f"split-режим тут не применим, используйте основной скрипт.")
            return {"file": input_path.name, "status": "skipped",
                    "note": "P=1, split-режим не применим к этой структуре"}

        # --- Разбиение на P НЕЗАВИСИМЫХ суб-фибрилл ---
        # Суб-фибрилла k состоит из цепей на позиции k внутри каждого
        # "сырого" блока из P последовательных цепей отсортированного
        # списка. Раньше здесь бралась позиция k напрямую из сырой
        # сортировки по проекции — но для протофиламентов, находящихся
        # практически на одной высоте (co-located), эта позиция может
        # случайно поменяться местами в отдельном блоке из-за шума (тот
        # же баг, что чинили в основном скрипте). Поэтому сначала
        # стабилизируем порядок цепочкой от блока к блоку (как в
        # основном скрипте — см. _stabilize_layer_order), и только потом
        # извлекаем k-ю "колонку" как суб-фибриллу.
        raw_blocks = [[cd_sorted[j * P + k]['chain']
                       for k in range(P)] for j in range(n // P)]
        stabilized_blocks = self._stabilize_layer_order(raw_blocks)
        sub_fibril_chains = [[stabilized_blocks[j][k]
                              for j in range(n // P)] for k in range(P)]
        # проекции для каждой суб-фибриллы (для расчёта axial_span) берём
        # из исходных (несмещённых) блоков — стабилизация не меняет проекции,
        # только порядок внутри блока, поэтому это по-прежнему корректно
        sub_fibril_proj = [[cd_sorted[j * P + k]['proj']
                            for j in range(n // P)] for k in range(P)]

        all_plausible = True
        built_sub_fibrils = []
        all_real_rmsds = []  # RMSD настоящих пар всех суб-фибрилл вместе — для отчёта
        for k in range(P):
            sub_chains = sub_fibril_chains[k]
            # внутри суб-фибриллы P=1 (один протофиламент)
            sub_layers = [[ch] for ch in sub_chains]

            # RMSD каждой реальной пары ЭТОЙ суб-фибриллы — считаем ДО того,
            # как ниже все реальные цепи, кроме одной эталонной, будут
            # отброшены (split строит все target_layers слоёв заново от
            # одного эталона — см. пояснение у cls). После этого шага
            # сравнивать уже не с чем, поэтому собираем сейчас.
            for j in range(len(sub_layers) - 1):
                pair_res = self._layer_kabsch(
                    sub_layers[j], sub_layers[j + 1], axis_vec=axis_vec)
                if pair_res is not None:
                    all_real_rmsds.append(pair_res['rmsd'])

            R_avg, t_avg, high_variance_note = self._average_growth_transform(
                sub_layers, tag=f"{input_path.stem} суб-фибрилла {k}", axis_vec=axis_vec)

            axial_span = sub_fibril_proj[k][-1] - sub_fibril_proj[k][0]
            fit_angle_rad = np.arccos(
                np.clip((np.trace(R_avg) - 1) / 2, -1, 1))
            fit_angle_deg = np.degrees(fit_angle_rad)
            fit_rise = float(np.dot(t_avg, axis_vec))
            implausible = (abs(fit_rise) > max(axial_span, 1e-6) or abs(fit_rise) > 20.0
                           or fit_angle_deg > 90.0 or high_variance_note is not None)
            flag = "  <- ПРЕДУПРЕЖДЕНИЕ: неправдоподобно!" if implausible else ""
            print(f"  Суб-фибрилла {k} ({len(sub_chains)} цепей): "
                  f"rise={fit_rise:.2f} Å, twist={fit_angle_deg:.2f}°{flag}")
            if implausible:
                all_plausible = False
                continue

            ref_idx = len(sub_chains) // 2
            ref_chain = sub_chains[ref_idx]
            grown = [ref_chain.clone()]
            while len(grown) < self.target_layers:
                prev = grown[-1]
                new_chain = prev.clone()
                for res in new_chain:
                    for atom in res:
                        p = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                        new_p = R_avg @ p + t_avg
                        atom.pos.x, atom.pos.y, atom.pos.z = new_p
                grown.append(new_chain)
            built_sub_fibrils.append(grown)

        if not all_plausible:
            print(f"  ОШИБКА [{input_path.name}]: даже после разбиения на {P} независимых "
                  f"суб-фибрилл результат физически неправдоподобен — split-режим тоже не "
                  f"справился. Структура требует ручного разбора.")
            return {"file": input_path.name, "status": "needs_review",
                    "note": f"split-режим тоже не дал правдоподобного результата (P={P})"}

        # --- Объединение: слой j финальной структуры = j-я достроенная
        # копия КАЖДОЙ суб-фибриллы. Так как каждая суб-фибрилла растится
        # от своей РЕАЛЬНОЙ цепи в исходных координатах, их взаимное
        # расположение (как в исходной структуре) сохраняется. ---
        layers = [[built_sub_fibrils[k][j]
                   for k in range(P)] for j in range(self.target_layers)]
        final_layers = self._assemble_and_write(
            layers, output_path, tag=input_path.name)

        print(f"  Итог [{input_path.name}]: {P} независимых суб-фибрилл x {self.target_layers} "
              f"слоёв = {P * self.target_layers} цепей")

        rmsd_real_mean = round(
            float(np.mean(all_real_rmsds)), 4) if all_real_rmsds else None
        rmsd_real_max = round(float(np.max(all_real_rmsds)),
                              4) if all_real_rmsds else None

        return {
            "file": input_path.name,
            "status": "ok_split",
            "note": f"обработано SPLIT-режимом, {P} независимых суб-фибрилл",
            "core_range": core_range,
            "n_sub_fibrils": P,
            "initial_layers": n // P,
            "final_layers": len(final_layers),
            # split строит все target_layers слоёв заново от ОДНОГО
            # эталонного (среднего) реального слоя каждой суб-фибриллы —
            # честно: в финальной структуре только 1 "настоящий" слой,
            # остальные target_layers-1 достроены. RMSD выше — не про
            # финальную структуру (там сравнивать уже не с чем после
            # коллапса к одному эталону), а про то, насколько хорошо
            # реальные исходные данные (до коллапса) укладывались в
            # модель "одна винтовая ось" — тот же смысл, что и в
            # основном скрипте, просто измерено на более раннем шаге.
            "n_built_before": 0,
            "n_built_after": self.target_layers - 1,
            "rmsd_real_mean": rmsd_real_mean,
            "rmsd_real_max": rmsd_real_max,
        }


if __name__ == "__main__":
    # Список ID структур, которые основной скрипт (amyloid_processor_v3.py)
    # пометил как needs_review — их стоит попробовать обработать здесь.
    problem_ids = []

    download_dir = Path("./downloaded_structures")
    processed_dir = Path("./processed_output_split")
    pdb_output_dir = Path("./pdb_output_split")

    for folder in [processed_dir, pdb_output_dir]:
        folder.mkdir(parents=True, exist_ok=True)
        for old_file in folder.glob("*.*"):
            old_file.unlink()

    # Используем уже скачанные основным скриптом файлы, если они есть
    # (чтобы не скачивать повторно); иначе скачиваем. Папка намеренно та
    # же, что и у amyloid_processor_v4.py/оркестратора — раньше это могло
    # приводить к тому, что "прижившиеся" тут файлы молча попадали в
    # СЛЕДУЮЩИЙ прогон оркестратора, даже если их нет в его текущем
    # ids_to_download (оркестратор сканировал всю папку целиком). Теперь
    # amyloid_processor_orchestrator.py передаёт в process_batch явный
    # список файлов, скачанных ИМ САМИМ в конкретном запуске, так что
    # общая папка здесь больше не опасна.
    files_to_process = []
    for entry_id in problem_ids:
        expected = download_dir / f"{entry_id}_full_structure.cif"
        if expected.exists():
            files_to_process.append(expected)
        else:
            files_to_process.extend(
                download_structures([entry_id], download_dir))

    processor = SplitFibrilProcessor(target_layers=8)
    reports = []
    for file_path in files_to_process:
        clean_id = file_path.name.split('_')[0]
        output_file = processed_dir / f"{clean_id}_processed.cif"
        report = processor.process_structure_split(file_path, output_file)
        reports.append(report)
        print("-" * 40)

    print("\n" + "=" * 50)
    print("ИТОГ SPLIT-ОБРАБОТКИ")
    print("=" * 50)
    for r in reports:
        print(f"{r['file']}: {r['status']} — {r.get('note', '')}")

    convert_cif_to_pdb(processed_dir, pdb_output_dir)
    zip_pdb_output(pdb_output_dir, "pdb_output_split.zip")
