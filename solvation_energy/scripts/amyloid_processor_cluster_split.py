# Стратегия для структур, где базовое допущение скрипта ("все цепи —
# витки ОДНОЙ спирали с общей осью") не выполняется в принципе — потому
# что структура состоит из НЕСКОЛЬКИХ пространственно РАЗНЕСЁННЫХ
# протофиламентных "рукавов" (как лепестки/спицы), расходящихся из общей
# области В РАЗНЫХ НАПРАВЛЕНИЯХ, а не коаксиальных друг другу.
#
# ИСПРАВЛЕНО (после повторного разбора): изначально стратегия была
# написана и "провалидирована" на структуре 8EC7 — но эта валидация
# оказалась ОШИБОЧНОЙ. По независимой проверке (RCSB / Lu et al. 2023,
# J Biol Chem, DOI-статья по D290V hnRNPA2 LCD PM3) 8EC7 — это ОБЫЧНАЯ
# коаксиальная фибрилла из 3 протофиламентов (C1 симметрия, twist −0.72°,
# rise 4.78 Å), а НЕ звезда из 3 расходящихся рукавов. Признак, на
# который тогда положились ("резкий скачок между внутригрупповыми и
# межгрупповыми расстояниями") НЕ отличает настоящую звезду от обычной
# многопротофиламентной фибриллы — у обеих протофиламенты/рукава разнесены
# на десятки Å, а шаг ВНУТРИ рукава всего ~4.7-4.8 Å. Теперь detect_arms
# дополнительно проверяет, что локальные оси рукавов НЕ параллельны общей
# оси фибриллы (см. проверку в конце detect_arms) — иначе это обычная
# фибрилла, и cluster_split возвращает "не применимо", отдавая структуру
# permutation_rmsd (для 8EC7 корректно чинит сопоставление цепей внутри
# слоёв основного, одноосевого конвейера).
#
# Признак для автоматической детекции: иерархическая кластеризация
# центроидов ВСЕХ цепей ядра — если в дендрограмме есть явный резкий
# скачок (порядка нескольких раз) между "близкими" и "дальними"
# слияниями, это НЕОБХОДИМЫЙ (но не достаточный — см. выше проверку
# параллельности осей) признак звёздчатой топологии. Если разрыва нет —
# структура точно обычная, стратегия неприменима. Если разрыв есть, но
# рукава параллельны общей оси — тоже обычная (просто многопротофиламентная),
# стратегия тоже неприменима. Оба случая возвращают status="not_applicable",
# вызывающий код должен попробовать другую стратегию или оставить исходный
# результат.

from pathlib import Path
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist

from amyloid_processor_v4 import UniversalAmyloidProcessor
import gemmi


class ClusterSplitProcessor(UniversalAmyloidProcessor):
    """
    Обнаруживает пространственно разнесённые "рукава" среди цепей ядра
    и строит КАЖДЫЙ независимо (P=1 внутри рукава, обычная достройка).
    Итоговая структура — все рукава вместе, каждый до target_layers слоёв
    (т.е. итоговое число цепей = число_рукавов × target_layers — ЭТО
    ОТЛИЧАЕТСЯ от обычного режима, где итог всегда ровно target_layers
    слоёв суммарно; здесь "8 слоёв" относится к КАЖДОМУ рукаву отдельно).
    """

    def __init__(self, *args, cluster_gap_ratio_threshold: float = 3.0,
                 min_arm_chains: int = 2, arm_parallel_cos_threshold: float = 0.85,
                 **kwargs):
        super().__init__(*args, **kwargs)
        # Во сколько раз должен вырасти "скачок" в дендрограмме, чтобы
        # считать его настоящим разрывом (не просто плавным нарастанием
        # расстояний). Подобрано по образцу 8EC7 (там разрыв был на
        # порядок — 50-70 Å против 4.8-19 Å) с запасом.
        self.cluster_gap_ratio_threshold = cluster_gap_ratio_threshold
        # Минимальное число цепей в рукаве, чтобы вообще считать его
        # отдельным рукавом (не шумовым выбросом одной цепи).
        self.min_arm_chains = min_arm_chains
        # ВАЖНО (пересмотрено после повторного разбора 8EC7 — см.
        # detect_arms): порог, ниже которого |cos(угол между локальной
        # осью рукава и общей осью фибриллы)| считается "рукав
        # практически параллелен общей оси" -> обычная коаксиальная
        # многопротофиламентная фибрилла, НЕ звезда. 0.85 ~ до 31.7° от
        # параллельности.
        self.arm_parallel_cos_threshold = arm_parallel_cos_threshold

    @staticmethod
    def _chain_ca_coords(chain):
        coords = {}
        for res in chain:
            atom = res.find_atom("CA", "*")
            if atom is not None:
                coords[res.seqid.num] = np.array(
                    [atom.pos.x, atom.pos.y, atom.pos.z])
        return coords

    def detect_arms(self, chains):
        """
        Возвращает список списков цепей (по одному на "рукав"), либо
        None, если явного пространственного разрыва не найдено —
        значит, стратегия тут неприменима.
        """
        if len(chains) < 2 * self.min_arm_chains:
            return None

        centroids = []
        for ch in chains:
            coords = self._chain_ca_coords(ch)
            if not coords:
                return None
            centroids.append(np.mean(list(coords.values()), axis=0))
        centroids = np.array(centroids)

        try:
            Z = linkage(pdist(centroids), method='average')
        except Exception:
            return None

        merge_dists = Z[:, 2]
        if len(merge_dists) < 2 or merge_dists[0] <= 1e-9:
            return None

        gaps = merge_dists[1:] / np.maximum(merge_dists[:-1], 1e-9)
        best_gap_idx = int(np.argmax(gaps))
        if gaps[best_gap_idx] < self.cluster_gap_ratio_threshold:
            return None

        cut_height = (merge_dists[best_gap_idx] +
                      merge_dists[best_gap_idx + 1]) / 2
        cluster_ids = fcluster(Z, t=cut_height, criterion='distance')
        n_clusters = len(set(cluster_ids))
        if n_clusters < 2:
            return None

        arms_map = {}
        for ch, cid in zip(chains, cluster_ids):
            arms_map.setdefault(cid, []).append(ch)
        arm_list = list(arms_map.values())
        if any(len(arm) < self.min_arm_chains for arm in arm_list):
            return None

        # --- ВАЖНАЯ ПРОВЕРКА (добавлена после повторного разбора 8EC7) ---
        # Раньше здесь считалось, что "резкий скачок между внутригрупповыми
        # и межгрупповыми расстояниями" САМ ПО СЕБЕ означает звёздчатую
        # (не коаксиальную) топологию. Это оказалось НЕВЕРНО: у самой
        # обычной многопротофиламентной амилоидной фибриллы протофиламенты
        # тоже разнесены друг от друга на десятки Å (нормальная латеральная
        # упаковка), при шаге между слоями ВНУТРИ протофиламента всего
        # ~4.7-4.8 Å — тот же самый "разрыв" в расстояниях, что и у
        # настоящей звезды. По независимой проверке (RCSB/литература,
        # Lu et al. 2023, J Biol Chem) 8EC7 (PM3) — это ОБЫЧНАЯ коаксиальная
        # фибрилла из 3 протофиламентов (C1, twist −0.72°, rise 4.78 Å), а
        # НЕ звезда из 3 расходящихся рукавов, как считалось раньше —
        # предыдущая ручная проверка на этой структуре была ошибочной.
        #
        # Настоящий отличительный признак звезды — рукава расходятся в
        # РАЗНЫХ направлениях. У обычной коаксиальной фибриллы с
        # несколькими протофиламентами локальная ось КАЖДОГО "рукава"
        # (= протофиламента) почти ПАРАЛЛЕЛЬНА общей оси фибриллы (все
        # протофиламенты растут вдоль одной оси). Проверяем это явно:
        # общая ось считается методом, устойчивым именно к нескольким
        # протофиламентам (_estimate_fibril_axis — через собственный
        # вектор суммы внешних произведений направлений к ближайшему
        # соседу, см. amyloid_processor_v4.py), а не обычным PCA.
        all_positions = np.array([
            np.mean(list(self._chain_ca_coords(ch).values()), axis=0)
            for ch in chains
        ])
        global_axis = self._estimate_fibril_axis(all_positions)
        if global_axis is not None:
            arm_axes = [self._order_arm_by_pca(arm)[1] for arm in arm_list]
            cos_values = [abs(float(np.dot(a, global_axis))) for a in arm_axes]
            print(f"    [cluster_split] Проверка топологии: cos(угол между осью каждого "
                  f"рукава и общей осью фибриллы) = {[round(c, 3) for c in cos_values]} "
                  f"(порог параллельности = {self.arm_parallel_cos_threshold})")
            if min(cos_values) > self.arm_parallel_cos_threshold:
                print(f"    [cluster_split] ВСЕ рукава практически параллельны общей оси — "
                      f"похоже на обычную коаксиальную многопротофиламентную фибриллу, а "
                      f"НЕ на звёздчатую топологию. cluster_split неприменим для этой "
                      f"структуры (нужно чинить сопоставление цепей внутри слоёв основного "
                      f"конвейера, а не расщеплять на независимые рукава).")
                return None

        return arm_list

    def _order_arm_by_pca(self, arm_chains, hub_center=None):
        """Упорядочивает цепи одного рукава вдоль его СОБСТВЕННОЙ главной
        оси (метод главных компонент по центроидам) — у каждого рукава
        обычно своё направление, общая ось структуры тут неприменима.

        ВАЖНО (баг, найденный на 8EC7): знак главного вектора из SVD
        (Vt[0]) произволен и НИКАК не согласован между разными рукавами —
        для одного рукава он может указывать "от хаба наружу", а для
        другого — "от кончика к хабу". _build_extended_layers (базовый
        класс) всегда достраивает новые слои С КОНЦА списка (ordered[-1]),
        поэтому если знак оси для какого-то рукава "перевёрнут", новые
        слои пристраиваются не наружу, а ВНУТРЬ, к общему центру звезды,
        где уже есть цепи других рукавов — рукав визуально загибается на
        соседние вместо того, чтобы просто удлиниться.

        Чтобы это исправить, ориентируем ось КАЖДОГО рукава относительно
        ОБЩЕГО центра всей "звезды" (hub_center, считается один раз по
        всем рукавам вызывающим кодом) — так, чтобы положительное
        направление оси всегда указывало "от хаба наружу". Тогда
        ordered[-1] гарантированно оказывается дальним (наружным) концом
        рукава, независимо от случайного знака, который вернул SVD.
        Если hub_center не передан — старое поведение (для обратной
        совместимости / прямого вызова метода отдельно).
        """
        centroids = {id(ch): np.mean(list(self._chain_ca_coords(ch).values()), axis=0)
                     for ch in arm_chains}
        pts = np.array([centroids[id(ch)] for ch in arm_chains])
        center = pts.mean(axis=0)
        _, _, Vt = np.linalg.svd(pts - center)
        axis = Vt[0]
        if hub_center is not None and np.dot(center - hub_center, axis) < 0:
            axis = -axis
        proj = {id(ch): float(
            np.dot(centroids[id(ch)] - center, axis)) for ch in arm_chains}
        ordered = sorted(arm_chains, key=lambda ch: proj[id(ch)])
        return ordered, axis

    def process_structure_cluster_split(self, input_path: Path, output_path: Path) -> dict:
        model = self._load_model(input_path)
        raw_chains = [ch for ch in model if ch.get_polymer()]
        if not raw_chains:
            return {"file": input_path.name, "status": "skipped",
                    "note": "полимерные цепи не найдены"}

        cleaned_chains = []
        for ch in raw_chains:
            new_ch, _removed = self._clean_ligands(ch)
            cleaned_chains.append(new_ch)

        core_range = self._identify_core_range(cleaned_chains)
        if core_range is not None:
            start, end = core_range
            core_chains = []
            for ch in cleaned_chains:
                new_ch = gemmi.Chain(ch.name)
                for res in ch:
                    if start <= res.seqid.num <= end:
                        new_ch.add_residue(res.clone())
                core_chains.append(new_ch)
        else:
            core_chains = [ch.clone() for ch in cleaned_chains]

        arms = self.detect_arms(core_chains)
        if arms is None:
            return {"file": input_path.name, "status": "not_applicable",
                    "note": "явного пространственного разрыва между группами цепей не "
                            "найдено — cluster_split неприменим, структура, похоже, "
                            "обычная (не 'звёздчатая')"}

        print(f"  [cluster_split] Найдено {len(arms)} независимых 'рукавов' "
              f"(по {[len(a) for a in arms]} цепей)")

        # Общий центр ("хаб") ВСЕХ цепей ядра, по всем рукавам сразу —
        # нужен, чтобы согласованно ориентировать ось каждого рукава
        # (см. пояснение в _order_arm_by_pca про баг с произвольным
        # знаком SVD). Считается один раз, ДО цикла по рукавам.
        hub_center = np.mean(
            [np.mean(list(self._chain_ca_coords(ch).values()), axis=0)
             for ch in core_chains], axis=0)

        all_layers = []
        all_real_rmsds = []
        total_real = 0
        any_insufficient = False

        for arm_idx, arm_chains in enumerate(arms):
            ordered, axis = self._order_arm_by_pca(
                arm_chains, hub_center=hub_center)
            n_real = len(ordered)
            total_real += n_real

            arm_layers = [[ch] for ch in ordered]
            for j in range(len(arm_layers) - 1):
                res = self._layer_kabsch(
                    arm_layers[j], arm_layers[j + 1], axis_vec=axis)
                if res is not None:
                    all_real_rmsds.append(res['rmsd'])
                    print(f"    [cluster_split рукав {arm_idx}] слои {j}-{j+1}: "
                          f"rise={res['rise']:.2f} Å, twist={res['angle_deg']:.2f}°, "
                          f"rmsd={res['rmsd']:.4f} Å")

            if n_real < 2:
                any_insufficient = True
                print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: рукав {arm_idx} содержит всего "
                      f"{n_real} цепь(и) — недостаточно для вычисления трансформации, "
                      f"достройка невозможна для этого рукава, он останется как есть.")
                while len(arm_layers) < self.target_layers and arm_layers:
                    arm_layers.append([arm_layers[-1][0].clone()])
                all_layers.extend(arm_layers)
                continue

            R_avg, t_avg, high_variance_note = self._average_growth_transform(
                arm_layers, tag=f"{input_path.stem} рукав {arm_idx}", axis_vec=axis)
            if high_variance_note:
                any_insufficient = True

            n_built = self.target_layers - n_real
            if n_built > 0:
                built_layers, _n_before, _n_after = self._build_extended_layers(
                    arm_layers, R_avg, t_avg, n_built)
            else:
                built_layers = arm_layers[:self.target_layers]
            all_layers.extend(built_layers)

        final_layers = self._assemble_and_write(
            all_layers, output_path, tag=input_path.name)

        rmsd_real_mean = round(
            float(np.mean(all_real_rmsds)), 4) if all_real_rmsds else None
        rmsd_real_max = round(float(np.max(all_real_rmsds)),
                              4) if all_real_rmsds else None

        note = (f"обработано CLUSTER_SPLIT-режимом: {len(arms)} независимых пространственно "
                f"разнесённых 'рукава' по {self.target_layers} слоёв каждый (не единая "
                f"коаксиальная фибрилла)")
        if any_insufficient:
            note += "; у одного или нескольких рукавов было мало настоящих данных для надёжной достройки"

        return {
            "file": input_path.name,
            "status": "ok_cluster_split",
            "note": note,
            "review_categories": ["cluster_split_low_confidence"] if any_insufficient else [],
            "severity": "informational" if any_insufficient else None,
            "core_range": core_range,
            "n_arms": len(arms),
            "initial_layers": total_real,
            "final_layers": len(final_layers),
            "rmsd_real_mean": rmsd_real_mean,
            "rmsd_real_max": rmsd_real_max,
        }


if __name__ == "__main__":
    import sys

    if len(sys.argv) < 3:
        print("Использование: python amyloid_processor_cluster_split.py "
              "<входной .cif> <выходной .cif>")
        sys.exit(1)

    processor = ClusterSplitProcessor(target_layers=8)
    report = processor.process_structure_cluster_split(
        Path(sys.argv[1]), Path(sys.argv[2]))
    print("\n=== ОТЧЁТ ===")
    print(report)
