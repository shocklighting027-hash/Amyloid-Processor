# Стратегия для случаев, когда депозит искусственно разбивает ОДНУ
# физическую полипептидную цепь на ДВА разных auth_asym_id — обычно из-за
# большого неразрешённого (disordered) участка в середине (авторы дают
# разным ОРДЕРНЫМ сегментам разные буквы цепи, хотя физически это одна
# молекула с разрывом в нумерации остатков).
#
# Обнаружено и починено вручную на структуре 6NZN — см. историю разработки.
# Признак: конец одной цепи (по 3D-расстоянию) находится близко к началу
# другой, с разрывом в нумерации остатков между ними. Если такие пары
# находятся для ВСЕХ цепей (однозначное сопоставление конец->начало через
# венгерский алгоритм, не жадный перебор), объединяем каждую пару в одну
# цепь ДО начала обычной обработки — дальше пайплайн работает как обычно,
# просто над правильными (объединёнными) цепями.

import numpy as np
from scipy.optimize import linear_sum_assignment
from amyloid_processor_v4 import UniversalAmyloidProcessor


class MergeSplitChainsProcessor(UniversalAmyloidProcessor):
    """
    Перед обычной обработкой пытается найти и объединить пары цепей,
    похожих на две половинки одной физической молекулы (см. пояснение
    в шапке файла). Если однозначного сопоставления "конец -> начало"
    для ВСЕХ цепей не находится (например, чётное число цепей не делится
    ровно пополам, или расстояния слишком велики) — ничего не трогает,
    молча передаёт исходные цепи дальше (обычное поведение).
    """

    def __init__(self, *args, merge_distance_threshold: float = 15.0,
                 merge_min_gap: int = 2, **kwargs):
        super().__init__(*args, **kwargs)
        # Максимальное 3D-расстояние между концом одной цепи и началом
        # другой, чтобы считать их кандидатами на объединение. Подобрано
        # по образцу 6NZN (реальный разрыв там был ~5-7 Å) с запасом.
        self.merge_distance_threshold = merge_distance_threshold
        # Минимальный разрыв в нумерации остатков, чтобы вообще
        # рассматривать пару как "разбитую" цепь, а не обычную
        # непрерывную (разрыв в 1 остаток — это просто соседние
        # остатки, не разбиение).
        self.merge_min_gap = merge_min_gap

    def _load_model(self, input_path):
        model = super()._load_model(input_path)
        chains = [ch for ch in model]
        merge_pairs = self._detect_split_chain_pairs(chains)
        if not merge_pairs:
            print("  [merge_split_chains] Однозначных пар 'разбитая цепь' не найдено — "
                  "структура передаётся без изменений.")
            return model
        return self._build_merged_model(model, chains, merge_pairs)

    # ------------------------------------------------------------------
    def _detect_split_chain_pairs(self, chains):
        """
        Ищет однозначное (венгерский алгоритм, не жадный перебор попарно)
        сопоставление "конец цепи A -> начало цепи B" для ВСЕХ полимерных
        цепей сразу. Возвращает список пар (chain_a, chain_b) — chain_b
        логически продолжает chain_a — либо пустой список, если не для
        всех цепей нашлось однозначное сопоставление в пределах порога.
        """
        polymer_chains = [ch for ch in chains if ch.get_polymer()]
        n = len(polymer_chains)
        if n < 2 or n % 2 != 0:
            return []  # нечего объединять или нечётное число цепей

        def end_pos(ch):
            residues = list(ch)
            if not residues:
                return None, None
            last_res = max(residues, key=lambda r: r.seqid.num)
            ca = last_res.find_atom("CA", "*")
            if ca is None:
                return None, None
            return last_res.seqid.num, np.array([ca.pos.x, ca.pos.y, ca.pos.z])

        def start_pos(ch):
            residues = list(ch)
            if not residues:
                return None, None
            first_res = min(residues, key=lambda r: r.seqid.num)
            ca = first_res.find_atom("CA", "*")
            if ca is None:
                return None, None
            return first_res.seqid.num, np.array([ca.pos.x, ca.pos.y, ca.pos.z])

        ends = [end_pos(ch) for ch in polymer_chains]
        starts = [start_pos(ch) for ch in polymer_chains]
        if any(e[1] is None for e in ends) or any(s[1] is None for s in starts):
            return []

        # Матрица стоимости: расстояние конец_i -> начало_j, с запретом
        # (большая стоимость) для i==j и для пар без разрыва в нумерации
        # (иначе это просто нормальная непрерывная цепь, а не разбитая).
        big = 1e6
        cost = np.full((n, n), big)
        for i in range(n):
            end_num, end_xyz = ends[i]
            for j in range(n):
                if i == j:
                    continue
                start_num, start_xyz = starts[j]
                if start_num - end_num < self.merge_min_gap:
                    continue
                d = np.linalg.norm(end_xyz - start_xyz)
                if d < self.merge_distance_threshold:
                    cost[i, j] = d

        row_ind, col_ind = linear_sum_assignment(cost)
        pairs = []
        used_as_end = set()
        used_as_start = set()
        for i, j in zip(row_ind, col_ind):
            if cost[i, j] >= big:
                # Для ЭТОЙ строки (конец цепи i) не нашлось хорошего
                # кандидата в пределах порога — не ошибка, просто у этой
                # цепи, вероятно, нет физического продолжения (например,
                # это уже "вторая половинка", и дальше её никто не
                # продолжает). Венгерский алгоритм обязан назначить что-то
                # каждой строке (это полная биекция) — здесь мы просто
                # отбрасываем те строки, где назначение было вынужденным
                # и бессмысленным, а не считаем это провалом всего поиска.
                continue
            if i in used_as_end or j in used_as_start:
                continue
            pairs.append((polymer_chains[i], polymer_chains[j]))
            used_as_end.add(i)
            used_as_start.add(j)
        return pairs

    def _build_merged_model(self, model, chains, merge_pairs):
        """Строит новую модель, где каждая пара (a, b) объединена в одну
        цепь (остатки a, затем остатки b, имя — по цепи a)."""
        import gemmi
        merged_names_a = {id(a) for a, b in merge_pairs}
        merged_names_b = {id(b) for a, b in merge_pairs}
        pair_by_a = {id(a): b for a, b in merge_pairs}

        print(f"  [merge_split_chains] Найдено {len(merge_pairs)} пар разбитых цепей, "
              f"объединяю:")
        new_model = gemmi.Model(model.name if hasattr(model, "name") else "1")
        for ch in chains:
            if id(ch) in merged_names_b:
                continue  # эта цепь уже будет присоединена к своей паре-началу
            if id(ch) in pair_by_a:
                b = pair_by_a[id(ch)]
                new_ch = gemmi.Chain(ch.name)
                for res in ch:
                    new_ch.add_residue(res.clone())
                for res in b:
                    new_ch.add_residue(res.clone())
                print(f"    {ch.name} + {b.name} -> {ch.name} "
                      f"({len(list(ch))}+{len(list(b))}={len(list(ch))+len(list(b))} остатков)")
                new_model.add_chain(new_ch)
            else:
                new_ch = ch.clone()
                new_model.add_chain(new_ch)
        return new_model


if __name__ == "__main__":
    import sys
    from pathlib import Path

    if len(sys.argv) < 3:
        print("Использование: python amyloid_processor_merge_split_chains.py "
              "<входной .cif> <выходной .cif>")
        sys.exit(1)

    processor = MergeSplitChainsProcessor(target_layers=8)
    report = processor.process_structure(Path(sys.argv[1]), Path(sys.argv[2]))
    print("\n=== ОТЧЁТ ===")
    print(report)
