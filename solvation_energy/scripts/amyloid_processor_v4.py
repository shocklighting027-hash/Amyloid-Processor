# Рабочий вариант v3
from pathlib import Path
import gemmi
import itertools
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.transform import Rotation
import zipfile
from collections import Counter


# 20 стандартных аминокислот + селеномэтионин (частая модификация в
# кристаллографии, по сути та же полимерная цепь).
STANDARD_POLYMER_RESIDUES = {
    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
    'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL',
    'MSE',
}

# Одноостаточные посттрансляционные модификации (PTM) — представлены в
# PDB/mmCIF как один модифицированный остаток ПРЯМО В той же полимерной
# цепи (например, SEP вместо SER), а не отдельной химической группой.
# Именно поэтому их можно просто сохранять как есть, как и обычные
# аминокислоты: _build_extended_layers клонирует ВСЮ цепь целиком
# (chain.clone()) и применяет трансформацию ко всем её остаткам разом —
# значит, любой остаток, переживший _clean_ligands, автоматически
# "размножится" по всем слоям (реальным и достроенным), никакой
# отдельной логики для этого не требуется.
#
# ВАЖНО — это касается ТОЛЬКО такого типа модификаций (фосфорилирование,
# ацетилирование, метилирование — одноостаточные, в той же цепи).
# Гликозилирование, GPI-якорь, убиквитинилирование, SUMOилирование в
# PDB — это ОТДЕЛЬНЫЕ химические сущности/цепи (гликан — ветвящаяся
# цепь из нескольких остатков сахаров; убиквитин/SUMO — полноценный
# белок из ~76-100 остатков, ковалентно пришитый через LINK-запись) —
# они физически не попадают даже на вход _clean_ligands, потому что
# отсекаются более ранним фильтром `if ch.get_polymer()` в
# process_structure(), который отбирает только полимерные цепи ДО
# всякой очистки лигандов. Списком остатков эта категория не решается
# в принципе — нужна отдельная логика привязки такой цепи к "родительской"
# белковой цепи, и даже тогда это, скорее всего, сломает подсчёт P
# (число протофиламентов на слой) ниже по коду, который предполагает,
# что каждая оставшаяся цепь — копия одного и того же повторяющегося
# мотива фибриллы.
PTM_RESIDUES = {
    'SEP', 'TPO', 'PTR',           # фосфосерин / фосфотреонин / фосфотирозин
    'ALY',                          # ацетиллизин
    'MLZ', 'MLY', 'M3L',           # моно-/ди-/триметиллизин
}

# Фарнезилирование — как правило, отдельная HETATM-группа (не переименованный
# остаток аминокислоты, как ALY/SEP выше), ковалентно пришитая к цистеину
# (LINK-запись) в конце CaaX-мотива, но физически лежащая в ТОЙ ЖЕ цепи,
# что и белок — подтверждено на реальной структуре (RCSB 2H6F,
# "Farnesylated ... Peptide Product", код лиганда FAR). Раз она в той же
# цепи, что и белок, работает по той же логике, что PTM_RESIDUES — просто
# сохраняется, дальше размножается вместе со слоем автоматически.
FARNESYL_RESIDUES = {'FAR'}

# Вода — вопреки интуиции, чаще всего в PDB-файле она лежит в СВОЕЙ
# отдельной цепи (не полимерной), а не внутри белковой — значит, для
# типичного случая это добавление ничего не изменит (см. пояснение выше
# про фильтр ch.get_polymer()). Оставлено на случай депозитов, где вода
# записана в той же цепи, что и белок — такое иногда встречается.
WATER_RESIDUES = {'HOH', 'DOD'}

# Свободные нуклеотидтрифосфаты — как и вода, в подавляющем большинстве
# депозитов это отдельная (не полимерная) цепь-лиганд, и данное
# добавление сработает только для редкого случая, когда депозитор
# записал их в общей цепи с белком.
NUCLEOTIDE_TRIPHOSPHATES = {'ATP', 'GTP', 'CTP'}

# Остатки нуклеиновых кислот (ДНК/РНК) — сохраняются по явной просьбе:
# прежняя логика "possibly_not_amyloid" от их присутствия убрана (давала
# ложные срабатывания на настоящих амилоидах). ВАЖНО, в отличие от воды/
# ATP/PTM выше: цепь ДНК/РНК — САМА полимер, поэтому пройдёт более
# ранний фильтр `ch.get_polymer()` в process_structure() и попадёт в
# общий список цепей НАРАВНЕ с белковыми — а не будет тихо отброшена
# ещё до _clean_ligands, как большинство "отдельных" лигандов. Если её
# сохранить, она попадёт и в _detect_layers (там centroid считается по
# ВСЕМ атомам цепи, включая нуклеиновые — не только по CA — так что без
# явной ошибки, но и без гарантии, что её спроецированная позиция на ось
# фибриллы попадёт в осмысленный слой вместе с нужными белковыми цепями).
# См. предупреждение о такой цепи в process_structure().
NUCLEIC_ACID_RESIDUES = {
    'DA', 'DC', 'DG', 'DT', 'DU', 'DI',  # ДНК
    'A', 'C', 'G', 'U', 'I',              # РНК (обычные однобуквенные коды)
}

# Природные ионы металлов (и несколько распространённых немодифицированных
# природных ионов) — сохраняются как биологически значимые. Всё
# остальное среди гетероатомных остатков (криопротекторы, буферные
# молекулы, синтетические лиганды и т.п.) считается "искусственным" и
# удаляется.

# Кофакторы, характерные для функционально ДРУГИХ систем (фотосинтез,
# электрон-транспортные цепи и т.п.), а не для амилоидов — присутствие
# любого из них тоже сильный сигнал "это не амилоид" (пример: 8BCW —
# фотосистема I, с хлорофиллами и филлохиноном).
NON_AMYLOID_COFACTORS = {
    'CLA', 'CHL', 'BCL', 'BCB',  # хлорофиллы/бактериохлорофиллы
    'PQN', 'PHO', 'FX', 'F3S', 'SF4', 'FES',  # хиноны, железо-серные кластеры фотосистем
    'HEM', 'HEC', 'HEA',  # гем-группы (обычно означает гемопротеин, не амилоид)
}


NATURAL_ION_RESIDUES = {
    'ZN', 'MG', 'CA', 'MN', 'MN3', 'FE', 'FE2', 'NA', 'K', 'CU', 'CU1',
    'CO', 'NI', 'CD', 'HG', 'MO', 'W', 'V', 'CR', 'AG', 'AU', 'PT', 'PD',
    'SR', 'BA', 'CS', 'RB', 'LI', 'AL', 'GA', 'IN', 'SN', 'PB', 'TL', 'CL',
}


# Уровень серьёзности каждой категории review_categories — на основе
# накопленной статистики (сверка предупреждений с визуальной проверкой,
# по состоянию на выборку ~106 структур, точность по подтверждённым
# случаям):
#   possibly_not_amyloid       100% (4/4) — прямая проверка на ДНК/РНК/
#                                чужеродные кофакторы, подтверждено визуально
#   core_not_found              100% (8/8)
#   core_too_short                78% (7/9)
#   ambiguous_matching             58% (7/12)  — заметно ниже, чем казалось
#                                на маленькой выборке; больше половины —
#                                реальная проблема, но НЕ гарантия
#   large_stable_twist             75% (3/4)   — ПЕРЕСМОТРЕНО: на маленькой
#                                выборке (n=2) казалось 0%, дальнейшие
#                                данные (n=4) показали обратное — critical
#   extrapolation_risk              0% (0/7, старая выборка) — единственная
#                                категория, которая пока стабильно НЕ
#                                подтверждается визуально; см. предупреждение
#                                ниже про калибровку на малых числах
#
# ВАЖНО (урок из этой самой таблицы): "predупреждение ≠ структура неверна"
# ни для одной категории, кроме core_not_found. Даже критичные категории —
# это "стоит проверить, вероятность высокая", а не гарантированный брак.
# И наоборот: пересмотр large_stable_twist (0%->75% при росте выборки с 2
# до 4 наблюдений) — прямое предупреждение не делать далеко идущих выводов
# по 2-3 структурам; готовность пересматривать категории при поступлении
# новых данных — это фича процесса, а не признак нестабильности.
CATEGORY_SEVERITY = {
    "possibly_not_amyloid": "critical",
    "core_not_found": "critical",
    "core_too_short": "critical",
    "core_gaps": "informational",
    "single_layer": "critical",
    "ambiguous_matching": "critical",
    "implausible_transform": "critical",
    "too_many_chains_per_layer": "critical",
    "large_stable_twist": "critical",
    "extrapolation_risk": "informational",
    "possible_polymer_conjugate": "critical",
    "nonstandard_content": "critical",
    "manual_P_override": "informational",
    "nucleic_acid_extended": "informational",
    "nucleic_acid_not_extended": "critical",
}


class UniversalAmyloidProcessor:
    def __init__(self, target_layers: int = 8,
                 core_contact_cutoff: float = 8.0, core_min_density_fraction: float = 0.4,
                 core_max_gap: int = 2):
        self.target_layers = target_layers
        self.core_contact_cutoff = core_contact_cutoff
        self.core_min_density_fraction = core_min_density_fraction
        self.core_max_gap = core_max_gap

    # ------------------------------------------------------------------
    # Удаление "искусственных" гетероатомных остатков (криопротекторы,
    # буферные молекулы, синтетические лиганды и т.п.) из цепи, с
    # сохранением полимерной части и природных ионов металлов. Важно
    # делать это ДО любого CA-анализа: у иона кальция атом тоже часто
    # называется "CA", и без фильтрации он может случайно приниматься
    # за альфа-углерод остатка.
    # ------------------------------------------------------------------
    @staticmethod
    def _clean_ligands(chain, covalent_keep_ids: set = None):
        """
        covalent_keep_ids — множество (seqid.num, имя_остатка) для ЭТОЙ
        цепи, которые нужно сохранить НЕЗАВИСИМО от имени остатка,
        потому что этот конкретный экземпляр участвует в ковалентной
        связи (LINK/struct_conn), а не является случайным лигандом.
        Пара (номер, имя), а не голый номер — иначе после слияния
        гликановой цепи (нумерация остатков внутри неё почти всегда
        начинается с 1) её остатки могли бы случайно совпасть по одному
        только номеру с настоящими остатками белка (тоже пронумерован с
        1) и получить "сохранить" не по причине, а по совпадению.
        Пример: ACY (уксусная кислота) — обычно буферная молекула и
        удаляется как обычно, но если конкретный ACY ковалентно пришит
        к остатку/гликану (см. 7F29 — ACY использован как линкер к
        дисахариду), удалять его нельзя, хотя код остатка тот же самый,
        что и у настоящего буферного ACY в других структурах. Решение
        принимается на уровне КОНКРЕТНОГО экземпляра в файле, а не кода
        остатка вообще.
        """
        covalent_keep_ids = covalent_keep_ids or set()
        new_chain = gemmi.Chain(chain.name)
        removed_names = []
        keep_names = (STANDARD_POLYMER_RESIDUES | NATURAL_ION_RESIDUES |
                     PTM_RESIDUES | FARNESYL_RESIDUES | WATER_RESIDUES |
                     NUCLEOTIDE_TRIPHOSPHATES | NUCLEIC_ACID_RESIDUES)
        for res in chain:
            name = res.name.strip().upper()
            if name in keep_names or (res.seqid.num, name) in covalent_keep_ids:
                new_chain.add_residue(res.clone())
            else:
                removed_names.append(name)
        return new_chain, removed_names

    # ------------------------------------------------------------------
    # Определение диапазона "упорядоченных" остатков (амилоидное ядро).
    # Для каждого номера остатка считаем среднее число других копий этого
    # же остатка (из других цепей), находящихся в пределах contact_cutoff —
    # у ядра эта плотность высокая (остатки стоят "в регистре" между
    # слоями), у гибкой бахромы — низкая. Возвращает (start_seqid, end_seqid)
    # самого длинного непрерывного блока с высокой плотностью, либо None.
    # ------------------------------------------------------------------
    def _identify_core_range(self, chains):
        if len(chains) < 2:
            return None

        by_seqid = {}
        for ch in chains:
            for res in ch:
                atom = res.find_atom("CA", "*")
                if atom is None:
                    continue
                by_seqid.setdefault(res.seqid.num, []).append(
                    np.array([atom.pos.x, atom.pos.y, atom.pos.z]))

        if not by_seqid:
            return None

        densities = {}
        for seqid, positions in by_seqid.items():
            positions = np.array(positions)
            if len(positions) < 2:
                densities[seqid] = 0.0
                continue
            dmat = np.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=2)
            np.fill_diagonal(dmat, np.inf)
            densities[seqid] = (dmat < self.core_contact_cutoff).sum(axis=1).mean()

        max_density = max(densities.values())
        if max_density <= 0:
            return None
        threshold = max_density * self.core_min_density_fraction

        seqids = sorted(densities.keys())
        mask = [densities[s] >= threshold for s in seqids]

        # непрерывные "сырые" блоки True
        runs = []
        i = 0
        n = len(seqids)
        while i < n:
            if mask[i]:
                j = i
                while j < n and mask[j]:
                    j += 1
                runs.append([seqids[i], seqids[j - 1]])
                i = j
            else:
                i += 1
        if not runs:
            return None

        # склеиваем блоки, разделённые небольшими провалами (петли/повороты внутри ядра)
        merged = [runs[0]]
        for r in runs[1:]:
            if r[0] - merged[-1][1] - 1 <= self.core_max_gap:
                merged[-1][1] = r[1]
            else:
                merged.append(r)

        best = max(merged, key=lambda r: r[1] - r[0])
        return tuple(best)

    @staticmethod
    def _trim_chain(chain, start, end):
        """
        Обрезает бахрому по номеру остатка [start, end] — но ТОЛЬКО для
        обычных аминокислотных остатков. Всё, что пережило _clean_ligands,
        но не является стандартной аминокислотой (природные ионы, PTM,
        вода, нуклеотидтрифосфаты, ДНК/РНК, ковалентно слитые модификации
        вроде гликанов) — сохраняется независимо от номера остатка.

        Причина: само понятие "ядро/бахрома" определено только для
        нумерации ОСНОВНОЙ пептидной цепи — у ковалентно пришитой
        модификации может быть совершенно своя, не связанная нумерация
        (пример из практики: гликан в 7F29 пронумерован с 1, у пептида
        же ядро — остатки 6-42; без этого исключения гликан молча
        вырезался бы как "бахрома", хотя явно предназначен для
        сохранения — см. историю добавления _analyze_covalent_connections).

        ВАЖНО: это меняет поведение не только для новых случаев (гликаны),
        но и потенциально для любой уже обработанной структуры, где
        природный ион металла или другая не-аминокислотная модификация
        случайно оказывалась вне диапазона [start, end] — раньше такой
        ион тихо вырезался бы вместе с бахромой, теперь сохраняется. Если
        нужна точная воспроизводимость прежних чисел ФoldX для конкретной
        структуры — стоит перепроверить, не появился ли там новый
        сохранённый ион/остаток, которого раньше не было.
        """
        new_chain = gemmi.Chain(chain.name)
        for res in chain:
            name = res.name.strip().upper()
            if (start <= res.seqid.num <= end) or name not in STANDARD_POLYMER_RESIDUES:
                new_chain.add_residue(res.clone())
        return new_chain

    # ------------------------------------------------------------------
    # Определение оси фибриллы через направления к ближайшему соседу.
    # PCA (направление максимальной дисперсии) ненадёжен, когда слоёв
    # мало, а протофиламентов несколько: разброс МЕЖДУ протофиламентами
    # в одном слое может превышать продольный разброс вдоль оси стопки,
    # и PCA тогда находит направление между протофиламентами вместо оси
    # роста фибриллы. Вместо этого используем то, что для каждой цепи
    # ближайшая соседняя цепь почти всегда — тот же протофиламент в
    # соседнем слое (шаг ~4.7-4.8 Å), а не другой протофиламент в том же
    # слое (обычно заметно дальше). Усредняем эти направления через
    # собственный вектор матрицы суммы внешних произведений (устойчиво
    # к противоположно направленным векторам).
    # ------------------------------------------------------------------
    @staticmethod
    def _estimate_fibril_axis(positions):
        n = len(positions)
        if n < 2:
            return None
        disp_vectors = []
        for i in range(n):
            d = np.linalg.norm(positions - positions[i], axis=1)
            d[i] = np.inf
            j = np.argmin(d)
            disp_vectors.append(positions[j] - positions[i])
        disp_vectors = np.array(disp_vectors)
        outer_sum = np.einsum('ni,nj->ij', disp_vectors, disp_vectors)
        eigvals, eigvecs = np.linalg.eigh(outer_sum)
        axis = eigvecs[:, -1]
        return axis / np.linalg.norm(axis)

    # ------------------------------------------------------------------
    # Детекция слоёв вдоль оси фибриллы (см. _estimate_fibril_axis) —
    # не привязана к X/Y/Z, устойчива к произвольной ориентации фибриллы
    # в координатах PDB-депозита. Принимает уже обрезанный до ядра
    # список цепей.
    #
    # ВАЖНО: раньше "слой" определялся как группа цепей, близких друг к
    # другу по проекции на ось (порог 3 Å). Это ломается, если несколько
    # протофиламентов смещены друг относительно друга вдоль оси не на
    # целое число rise, а на его долю (например, на половину — обычная
    # архитектура для многих амилоидов). В этом случае цепи РАЗНЫХ
    # протофиламентов чередуются вдоль оси с равномерным шагом (~rise/P),
    # и ни одна пара цепей не оказывается "рядом" в смысле порога —
    # все цепи либо сливаются в один слой, либо режутся некорректно.
    #
    # Вместо порога ищем число протофиламентов P: для каждого делителя P
    # общего числа цепей проверяем шаг между цепями одного протофиламента
    # (каждая P-я цепь в отсортированном по проекции списке) — он должен
    # быть одновременно физически правдоподобным (типичный диапазон
    # амилоидного rise) и стабильным (низкий относительный разброс).
    # Берём наименьшее P, удовлетворяющее обоим условиям.
    # ------------------------------------------------------------------
    def _detect_layers(self, chains, plausible_rise_range=(2.5, 9.0), max_relstd=0.15, force_P=None):
        if not chains:
            return [], None, []

        chain_data = []
        for ch in chains:
            # Только CA — не все атомы цепи. Раньше это было безразлично
            # (все "лишние" остатки уже отсекались _clean_ligands), но
            # теперь в цепи могут физически лежать ковалентно пришитые
            # модификации (гликаны и т.п., см. _analyze_covalent_connections)
            # — их атомы не должны сдвигать вычисленную осевую позицию
            # цепи. Заодно это же исключает из детекции слоёв случайно
            # сохранённую цепь ДНК/РНК (у её остатков атома "CA" в
            # принципе нет) — раньше такая цепь участвовала бы в подсчёте
            # с координатами всех своих атомов, искажая P.
            atoms = [res.find_atom("CA", "*") for res in ch]
            atoms = [a for a in atoms if a is not None]
            if not atoms:
                continue
            coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms])
            chain_data.append({'chain': ch, 'pos': coords.mean(axis=0)})
        if not chain_data:
            return [], None, []

        positions = np.array([d['pos'] for d in chain_data])
        axis_vec = self._estimate_fibril_axis(positions)
        if axis_vec is None:
            return [], None, []

        center = positions.mean(axis=0)
        for d in chain_data:
            d['proj'] = float(np.dot(d['pos'] - center, axis_vec))

        cd_sorted = sorted(chain_data, key=lambda d: d['proj'])
        sorted_projections = [round(d['proj'], 2) for d in cd_sorted]
        n = len(cd_sorted)

        if n < 2:
            return [[d['chain'] for d in cd_sorted]], axis_vec, sorted_projections

        if force_P is not None:
            # Принудительная перегруппировка с заданным P (используется, когда
            # автоматически подобранное P даёт большой твист, и нужно
            # проверить, не является ли это признаком того, что P занижен
            # вдвое — см. process_structure). Не требуем точной делимости n
            # на force_P: в реальных депозитах протофиламенты нередко
            # представлены НЕПОРОВНУ (например, на одном конце фибриллы не
            # хватает одной цепи при моделировании) — лишние "хвостовые"
            # цепи просто отбрасываются, чтобы не терять саму проверку.
            P = force_P
            n_layers = n // P
            if n_layers < 2:
                return [], None, sorted_projections
            if n % P != 0:
                dropped = n - n_layers * P
                print(f"    (force_P={P}: {dropped} лишних цепей с конца отброшены, "
                      f"{n} не делится на {P} нацело)")
            layers = [[cd_sorted[j * P + k]['chain'] for k in range(P)] for j in range(n_layers)]
            return layers, axis_vec, sorted_projections

        candidates = []
        for P in range(1, n // 2 + 1):
            if n % P != 0:
                continue
            n_layers_candidate = n // P
            if n_layers_candidate < 2:
                continue
            steps = np.array([cd_sorted[i + P]['proj'] - cd_sorted[i]['proj'] for i in range(n - P)])
            if len(steps) == 0 or np.any(steps <= 0):
                continue
            mean_step = steps.mean()
            relstd = steps.std() / mean_step
            plausible = plausible_rise_range[0] <= mean_step <= plausible_rise_range[1]
            candidates.append({'P': P, 'mean_step': mean_step, 'relstd': relstd, 'plausible': plausible})

        chosen = next((c for c in candidates if c['plausible'] and c['relstd'] <= max_relstd), None)
        if chosen is None:
            chosen = min(candidates, key=lambda c: c['relstd']) if candidates else {'P': 1}

        P = chosen['P']
        n_layers = n // P
        layers = [[cd_sorted[j * P + k]['chain'] for k in range(P)] for j in range(n_layers)]
        return layers, axis_vec, sorted_projections

    # ------------------------------------------------------------------
    # Оптимальное (Hungarian) сопоставление цепей между двумя слоями по
    # центроидам — устойчиво к перемешанному порядку протофиламентов.
    # ------------------------------------------------------------------
    @staticmethod
    def _match_chains(layer_a, layer_b):
        def centroid(ch):
            # Тот же принцип, что в _detect_layers — только CA, чтобы
            # ковалентно пришитые модификации (гликаны и т.п.) не сдвигали
            # центроид цепи при сопоставлении соседних слоёв.
            atoms = [res.find_atom("CA", "*") for res in ch]
            atoms = [a for a in atoms if a is not None]
            if not atoms:
                # Не должно происходить для настоящей белковой цепи —
                # явная ошибка лучше тихого падения на pts.mean() пустого
                # массива.
                raise ValueError(f"У цепи {ch.name} не найдено ни одного CA-атома "
                                 f"— не белковая цепь?")
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms])
            return pts.mean(axis=0)

        cent_a = np.array([centroid(ch) for ch in layer_a])
        cent_b = np.array([centroid(ch) for ch in layer_b])
        cost = np.linalg.norm(cent_a[:, None, :] - cent_b[None, :, :], axis=2)
        row_ind, col_ind = linear_sum_assignment(cost)
        return [(layer_a[i], layer_b[j]) for i, j in zip(row_ind, col_ind)]

    # ------------------------------------------------------------------
    # Kabsch fit (rotation + translation) по УЖЕ сопоставленным парам
    # цепей. Возвращает R, t, rise, угол закрутки и RMSD посадки.
    #
    # rise считается как проекция t на ГЛОБАЛЬНУЮ ось фибриллы (та же,
    # что нашли в _estimate_fibril_axis), если она передана — а не через
    # ось вращения, извлечённую из R по формуле Родрига. Извлечение оси
    # из R численно неустойчиво при малом угле поворота (типичный
    # случай — твист близок к нулю или структура почти не закручена):
    # знаменатель sin(angle) стремится к нулю, и шум в R даёт почти
    # случайное направление оси, из-за чего rise может оказаться сильно
    # заниженным даже при физически корректном R,t. Глобальная ось
    # определена независимо и не подвержена этой проблеме.
    # ------------------------------------------------------------------
    @staticmethod
    def _kabsch_fit(matched_pairs, axis_vec=None):
        pos_a, pos_b = [], []
        for ch_a, ch_b in matched_pairs:
            for res_a, res_b in zip(list(ch_a), list(ch_b)):
                atom_a = res_a.find_atom("CA", "*")
                atom_b = res_b.find_atom("CA", "*")
                if atom_a and atom_b:
                    pos_a.append([atom_a.pos.x, atom_a.pos.y, atom_a.pos.z])
                    pos_b.append([atom_b.pos.x, atom_b.pos.y, atom_b.pos.z])

        if len(pos_a) < 3:
            return None

        P = np.array(pos_a)
        Q = np.array(pos_b)
        Pc, Qc = P.mean(axis=0), Q.mean(axis=0)
        H = (P - Pc).T @ (Q - Qc)
        U, S, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        D = np.diag([1.0, 1.0, d])
        R = Vt.T @ D @ U.T
        t = Qc - R @ Pc

        angle_rad = np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))
        angle_deg = np.degrees(angle_rad)

        if axis_vec is not None:
            rise = abs(np.dot(t, axis_vec))
        else:
            if angle_rad < 1e-3:
                axis = t / (np.linalg.norm(t) + 1e-12)
            else:
                axis = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
                axis = axis / (2 * np.sin(angle_rad))
            rise = abs(np.dot(t, axis))

        fitted = (R @ P.T).T + t
        rmsd = float(np.sqrt(np.mean(np.sum((fitted - Q) ** 2, axis=1))))
        return {'R': R, 't': t, 'angle_deg': angle_deg, 'rise': rise, 'rmsd': rmsd}

    # ------------------------------------------------------------------
    # Полный Kabsch fit между двумя слоями. Для небольшого числа цепей на
    # слой. Порядок цепей внутри layer_a/layer_b УЖЕ консистентен по
    # построению: _detect_layers формирует каждый слой как блок из P
    # последовательных цепей в отсортированном по оси списке, поэтому
    # позиция k внутри слоя всегда соответствует одному и тому же
    # протофиламенту во ВСЕХ слоях этого списка (и это сохраняется через
    # весь пайплайн — обрезка крайних слоёв и достройка не меняют
    # порядок). Поэтому сопоставляем строго ПОЗИЦИОННО (zip), не
    # пересчитывая соответствие заново.
    #
    # (Раньше здесь был перебор всех перестановок цепей с выбором по
    # минимальному RMSD — задумывался как защита от неоднозначности
    # Hungarian-сопоставления по центроидам. Но раз порядок и так
    # надёжен по построению, пересчёт был не нужен — и для структур с
    # почти точной симметрией между протофиламентами (например, 8QX9)
    # он создавал новый риск: "правильная" и "перепутанная" перестановки
    # давали почти одинаковый RMSD, и из-за накопления погрешности
    # округления выбор непредсказуемо переключался между соседними
    # парами слоёв, ломая регулярность результата.)
    # ------------------------------------------------------------------
    def _layer_kabsch(self, layer_a, layer_b, axis_vec=None):
        if len(layer_a) != len(layer_b):
            return None
        matched = list(zip(layer_a, layer_b))
        return self._kabsch_fit(matched, axis_vec=axis_vec)

    # ------------------------------------------------------------------
    # Стабилизация порядка цепей внутри слоёв. _detect_layers сортирует
    # цепи внутри каждого блока ТОЛЬКО по проекции на ось — этого
    # достаточно, чтобы отличить смещённые ("staggered") протофиламенты
    # друг от друга (там разница в проекции большая и однозначная), но
    # НЕ достаточно для протофиламентов, находящихся практически на одной
    # высоте (co-located): там порядок внутри блока по сути определяется
    # шумом и может СЛУЧАЙНО поменяться местами в ОТДЕЛЬНОМ слое, из-за
    # чего именно эта пара слоёв даёт грубо неверный rise/twist при
    # дальнейшем позиционном сопоставлении.
    #
    # Чтобы не решать эту неоднозначность заново при каждом вызове
    # _layer_kabsch (что при почти точной симметрии между протофиламентами
    # само по себе нестабильно), сопоставление делается ОДИН РАЗ здесь,
    # цепочкой от слоя к слою (полный перебор перестановок по RMSD для
    # каждого слоя относительно уже стабилизированного предыдущего), и
    # дальше везде в пайплайне используется уже стабилизированный порядок
    # без пересчёта.
    # ------------------------------------------------------------------
    def _stabilize_layer_order(self, layers):
        if len(layers) < 2:
            return [list(layer) for layer in layers]

        P = len(layers[0])
        stabilized = [list(layers[0])]
        for i in range(1, len(layers)):
            prev = stabilized[-1]
            curr = layers[i]
            if len(curr) != P:
                stabilized.append(list(curr))
                continue
            if P <= 6:
                best_perm, best_rmsd = None, None
                for perm in itertools.permutations(range(P)):
                    matched = [(prev[k], curr[perm[k]]) for k in range(P)]
                    res = self._kabsch_fit(matched)
                    if res is not None and (best_rmsd is None or res['rmsd'] < best_rmsd):
                        best_rmsd = res['rmsd']
                        best_perm = perm
                new_curr = [curr[best_perm[k]] for k in range(P)] if best_perm is not None else list(curr)
            else:
                matched = self._match_chains(prev, curr)
                curr_for_prev = {id(ch_prev): ch_curr for ch_prev, ch_curr in matched}
                new_curr = [curr_for_prev.get(id(prev[k]), curr[k]) for k in range(P)]
            stabilized.append(new_curr)
        return stabilized

    # ------------------------------------------------------------------
    # Отбраковка нерегулярных крайних слоёв. Даже после вырезания
    # "ядра" по остаткам, ЦЕЛЫЕ слои на концах стопки могут быть плохо
    # разрешены (типично для крайних слоёв cryo-EM/NMR реконструкций —
    # меньше сигнала на концах фибриллы) и давать заведомо неверные
    # rise/twist в паре с соседом. Итеративно проверяем крайние пары
    # (первую и последнюю) на выброс относительно медианы (MAD — устойчив
    # к единичным выбросам, в отличие от std) и отрезаем слой с
    # проблемной стороны, пока не останется консистентная "регулярная"
    # часть стопки.
    # ------------------------------------------------------------------
    def _trim_to_consistent_core(self, layers, tag="", axis_vec=None, outlier_factor=4.0, min_layers=2):
        layers = list(layers)
        while len(layers) > min_layers:
            pair_results = [self._layer_kabsch(layers[i], layers[i + 1], axis_vec=axis_vec) for i in range(len(layers) - 1)]
            if any(r is None for r in pair_results):
                break

            rises = np.array([r['rise'] for r in pair_results])
            angles = np.array([r['angle_deg'] for r in pair_results])
            rmsds = np.array([r['rmsd'] for r in pair_results])

            def z_scores(values, mad_floor):
                med = np.median(values)
                mad = max(np.median(np.abs(values - med)), mad_floor)
                return np.abs(values - med) / mad

            z_rise = z_scores(rises, mad_floor=0.3)      # Å
            z_angle = z_scores(angles, mad_floor=0.5)    # градусы
            z_rmsd = z_scores(rmsds, mad_floor=0.3)      # Å
            z_combined = np.maximum(np.maximum(z_rise, z_angle), z_rmsd)

            z_first, z_last = z_combined[0], z_combined[-1]
            if z_first < outlier_factor and z_last < outlier_factor:
                break  # обе крайние пары консистентны — регулярное ядро найдено

            if z_first >= z_last:
                print(f"  [{tag}] Убираю крайний слой 0 как нерегулярный "
                      f"(rise={rises[0]:.2f} Å, twist={angles[0]:.2f}°, rmsd={rmsds[0]:.2f} Å, z={z_first:.1f})")
                layers = layers[1:]
            else:
                print(f"  [{tag}] Убираю крайний слой {len(layers)-1} как нерегулярный "
                      f"(rise={rises[-1]:.2f} Å, twist={angles[-1]:.2f}°, rmsd={rmsds[-1]:.2f} Å, z={z_last:.1f})")
                layers = layers[:-1]

        return layers

    # ------------------------------------------------------------------
    # Усреднённая трансформация "шаг роста фибриллы" по ВСЕМ парам
    # соседних реальных слоёв (устойчивее одной последней пары).
    # ------------------------------------------------------------------
    def _average_growth_transform(self, layers, tag="", axis_vec=None):
        pair_results = []
        for i in range(len(layers) - 1):
            res = self._layer_kabsch(layers[i], layers[i + 1], axis_vec=axis_vec)
            if res is not None:
                pair_results.append(res)

        if not pair_results:
            print(f"  [{tag}] ПРЕДУПРЕЖДЕНИЕ: не удалось вычислить трансформацию между слоями "
                  f"(мало слоев или атомов) — достроенные слои будут наложены без сдвига!")
            return np.eye(3), np.zeros(3), "не удалось вычислить трансформацию между слоями"

        Rs = np.array([p['R'] for p in pair_results])
        ts = np.array([p['t'] for p in pair_results])
        angles = np.array([p['angle_deg'] for p in pair_results])
        rises = np.array([p['rise'] for p in pair_results])

        R_avg = Rotation.from_matrix(Rs).mean().as_matrix()
        t_avg = ts.mean(axis=0)

        angle_relstd = angles.std() / max(angles.mean(), 1e-6)
        print(f"  [{tag}] Шаг между слоями (по {len(pair_results)} парам): "
              f"rise = {rises.mean():.2f} ± {rises.std():.2f} Å, "
              f"twist = {angles.mean():.2f} ± {angles.std():.2f}°")

        high_variance_note = None
        if len(pair_results) > 1 and (angles.std() > 2.0 or rises.std() > 0.15 * rises.mean()
                                        or angle_relstd > 0.3):
            high_variance_note = (f"большой разброс rise/twist между парами слоёв (rise {rises.mean():.2f}"
                                    f"±{rises.std():.2f} Å, twist {angles.mean():.2f}±{angles.std():.2f}°, "
                                    f"относительный разброс twist {angle_relstd*100:.0f}%) — либо ошибка "
                                    f"детекции слоёв, либо структура имеет почти точную симметрию между "
                                    f"протофиламентами, из-за которой сопоставление цепей неоднозначно "
                                    f"(RMSD не может надёжно отличить правильное сопоставление от "
                                    f"перепутанного). Проверьте структуру вручную!")
            print(f"  [{tag}] ПРЕДУПРЕЖДЕНИЕ: {high_variance_note}")

        return R_avg, t_avg, high_variance_note

    # ------------------------------------------------------------------
    # Генератор уникальных имён цепей. Раньше использовалось
    # alphabet[i % 26] — при >26 цепях (например 8 слоёв x >3
    # протофиламента) счётчик заворачивался по модулю, и РАЗНЫМ цепям
    # присваивался ОДИН И ТОТ ЖЕ ID, из-за чего они накладывались друг
    # на друга / перезаписывали друг друга при чтении. Сначала выдаются
    # все 62 однобуквенных/однознаковых варианта (A-Z, a-z, 0-9), если
    # нужно больше — переходим на двухсимвольные комбинации и т.д.
    # ------------------------------------------------------------------
    @staticmethod
    def _generate_chain_names(n):
        single = list("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789")
        if n <= len(single):
            return single[:n]
        import itertools
        names = list(single)
        length = 2
        while len(names) < n:
            for combo in itertools.product(single, repeat=length):
                names.append(''.join(combo))
                if len(names) >= n:
                    break
            length += 1
        return names[:n]

    # ------------------------------------------------------------------
    # Достройка недостающих слоёв: применяет R_avg/t_avg последовательно
    # к последнему настоящему слою, добавляя n_built новых слоёв С ОДНОГО
    # КОНЦА. Это стандартная (однонаправленная) стратегия. Вынесена в
    # отдельный переопределяемый метод специально для того, чтобы
    # альтернативные стратегии (например, двусторонняя достройка — см.
    # amyloid_processor_bidirectional.py) могли переопределить только эту
    # часть, не трогая весь process_structure.
    # ------------------------------------------------------------------
    def _build_extended_layers(self, layers, R_avg, t_avg, n_built):
        """
        Возвращает (layers, n_before, n_after) — n_before/n_after нужны
        вызывающему коду (process_structure), чтобы пометить, какие пары
        соседних слоёв в итоговой валидации "настоящие" (обе стороны —
        реальные данные), а какие затрагивают достроенные слои. Базовая
        (однонаправленная) стратегия всегда добавляет всё В КОНЕЦ —
        n_before=0. Переопределяется в альтернативных стратегиях
        (см. amyloid_processor_bidirectional.py).
        """
        layers = list(layers)
        target_total = len(layers) + n_built
        while len(layers) < target_total:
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
        return layers, 0, n_built

    # ------------------------------------------------------------------
    # Сборка итоговой структуры из списка слоёв (список списков цепей) и
    # запись в файл. Используется и для нормального успешного пути (8
    # достроенных слоёв), и для fallback-путей (реальные слои как есть,
    # без достройки) — чтобы не дублировать код сборки.
    # ------------------------------------------------------------------
    def _extend_nucleic_acid_chain(self, chain, main_axis_vec, protein_axial_range):
        """
        Достраивает цепь ДНК/РНК вдоль фибриллярной оси — НЕ тем же
        механизмом, что белковые слои (клонирование + трансформация
        Кабша), а отдельной моделью "чистый перенос", специально под
        этот класс молекул.

        Почему другая модель: проверено на реальных координатах (7SP1,
        RNA-induced tau amyloid fibril) — атомы P последовательных
        нуклеотидов лежат ПОЧТИ ТОЧНО на подогнанной оси (радиус
        0.03-0.4 Å), а не по кругу вокруг неё с устойчивым поворотом на
        шаг, как остатки в белковом слое. Одиночная нить РНК/ДНК,
        электростатически лежащая вдоль поверхности фибриллы (не
        двойная спираль сама по себе), физически ведёт себя как прямая
        линия с равномерным шагом, а не как винтовая лестница.

        Если для КОНКРЕТНОЙ структуры радиус всё же значительный
        (закрученная, а не прямая нить) — это другой случай, для
        которого нужна полноценная модель переноса+поворота; она не
        реализована, функция в этом случае честно возвращает исходную
        (недостроенную) цепь с объяснением, а не пытается притвориться,
        что справилась.

        Возвращает (итоговая_цепь, note) — note описывает, что
        произошло: успешно достроено (сколько остатков и в какую
        сторону), либо почему достройка не выполнена.
        """
        all_residues = sorted(list(chain), key=lambda r: r.seqid.num)

        # Опорный атом есть не у каждого остатка — например, у 5'-концевого
        # нуклеотида часто нет ни P (фосфат появляется только со второй связи),
        # ни разрешённого C1' (частая неупорядоченность на самом конце цепи в
        # криоэм). Пропускаем такие остатки при геометрическом анализе, а не
        # роняем всю функцию из-за одного проблемного остатка — они всё равно
        # останутся в итоговой цепи как реальные координаты, просто не
        # участвуют в определении оси/шага и не используются как якорь для
        # достройки.
        residues, atoms = [], []
        skipped = []
        for res in all_residues:
            a = res.find_atom("P", "*") or res.find_atom("C1'", "*")
            if a is None:
                skipped.append(f"{res.name}{res.seqid.num}")
                continue
            residues.append(res)
            atoms.append(np.array([a.pos.x, a.pos.y, a.pos.z]))
        atoms = np.array(atoms) if atoms else np.empty((0, 3))
        skip_note = f" (без опорного атома, пропущены при анализе: {', '.join(skipped)})" if skipped else ""

        if len(residues) < 3:
            return chain, (f"цепь {chain.name}: слишком мало остатков с опорным атомом "
                           f"({len(residues)} из {len(all_residues)}){skip_note} — достройка "
                           f"пропущена, остаются только реальные координаты.")

        centered = atoms - atoms.mean(axis=0)
        _, _, Vt = np.linalg.svd(centered)
        local_axis = Vt[0]
        proj = centered @ local_axis
        radial_norms = np.linalg.norm(centered - np.outer(proj, local_axis), axis=1)
        mean_radius = float(radial_norms.mean())

        step_vectors = np.diff(atoms, axis=0)
        mean_step_vec = step_vectors.mean(axis=0)
        step_lengths = np.linalg.norm(step_vectors, axis=1)
        mean_step_len = float(step_lengths.mean())
        step_len_std = float(step_lengths.std())

        if mean_step_len > 0 and mean_radius / mean_step_len > 0.3:
            return chain, (f"цепь {chain.name}: радиус отклонения опорных атомов от "
                           f"подогнанной прямой оси {mean_radius:.2f} Å при шаге "
                           f"{mean_step_len:.2f} Å (>30%) — похоже на настоящую "
                           f"закрученную/спиральную геометрию, а не прямую нить. "
                           f"Модель \"чистый перенос\" для такого случая не подходит, "
                           f"полноценная модель (перенос+поворот) для нуклеиновых кислот "
                           f"пока не реализована — достройка пропущена, останутся "
                           f"только реальные {len(residues)} остатков.")

        step_along_main = float(np.dot(mean_step_vec, main_axis_vec))
        if abs(step_along_main) < 1e-3:
            return chain, (f"цепь {chain.name}: шаг практически перпендикулярен оси "
                           f"фибриллы (проекция ~0) — достройка пропущена.")

        target_min, target_max = protein_axial_range
        new_chain = chain.clone()

        # Нумерация новых остатков не должна совпасть ни с одним УЖЕ существующим
        # номером в цепи — включая пропущенные при геометрии (вроде A9 без
        # опорного атома, который физически остаётся в цепи). Пространственный
        # шаг и метка-номер ведутся раздельно: номер просто монотонно
        # продолжается в нужную сторону, перескакивая через уже занятые
        # значения — не пытаемся угадать, каким был бы "настоящий" пропущенный
        # номер, это всё равно синтетическое продолжение.
        existing_seqids = {r.seqid.num for r in all_residues}

        def add_copies(anchor_res, anchor_pos, direction_vec, seqid_step):
            """
            direction_vec — пространственный вектор ОДНОГО шага в эту сторону
            (не переиспользует знак seqid_step!). Цель (target_max/target_min)
            выбирается по РЕАЛЬНОМУ знаку проекции direction_vec на
            main_axis_vec, а не предполагается заранее — раньше здесь была
            ошибка: код считал, что "после" (растущий номер) всегда идёт в
            сторону target_max, а "до" — всегда в сторону target_min. Это
            верно только если естественный шаг РНК (mean_step_vec) сам
            направлен "в плюс" вдоль оси; если он направлен "в минус" (как
            оказалось у 7SP1), обе стороны уходили НЕ туда и упирались в
            защитный предел (500/500) — см. историю разбора.
            """
            step_proj = float(np.dot(direction_vec, main_axis_vec))
            if abs(step_proj) < 1e-6:
                return 0
            target = target_max if step_proj > 0 else target_min
            n_added = 0
            cur_proj = float(np.dot(anchor_pos, main_axis_vec))
            guard = 0
            next_seqid = anchor_res.seqid.num
            while ((step_proj > 0 and cur_proj < target) or (step_proj < 0 and cur_proj > target)) and guard < 500:
                guard += 1
                n_added += 1
                total_shift = direction_vec * n_added
                new_res = anchor_res.clone()
                next_seqid += seqid_step
                while next_seqid in existing_seqids:
                    next_seqid += seqid_step
                new_res.seqid.num = next_seqid
                existing_seqids.add(next_seqid)
                for atom in new_res:
                    p = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
                    new_p = p + total_shift
                    atom.pos.x, atom.pos.y, atom.pos.z = new_p
                new_chain.add_residue(new_res)
                cur_proj = float(np.dot(anchor_pos + total_shift, main_axis_vec))
            if guard >= 500:
                print(f"    ПРЕДУПРЕЖДЕНИЕ: достройка цепи {chain.name} упёрлась в защитный "
                      f"предел (500 остатков), не дойдя до цели естественным образом — "
                      f"результат в эту сторону, скорее всего, некорректен, проверьте отдельно.")
            return n_added

        n_after = add_copies(residues[-1], atoms[-1], direction_vec=mean_step_vec, seqid_step=1)
        n_before = add_copies(residues[0], atoms[0], direction_vec=-mean_step_vec, seqid_step=-1)

        note = (f"цепь {chain.name}: достроено {n_before} остатков в начало и {n_after} "
                f"в конец (модель \"чистый перенос\" вдоль оси, шаг "
                f"{mean_step_len:.2f}±{step_len_std:.2f} Å по {len(residues)} реальным "
                f"остаткам{skip_note}) — чтобы покрыть тот же осевой диапазон, что и построенная "
                f"белковая структура.")
        return new_chain, note

    def _assemble_and_write(self, layers, output_path, tag="", extra_chains: list = None):
        new_doc = gemmi.Structure()
        new_model = gemmi.Model("1")

        total_chains = sum(len(layer) for layer in layers) + len(extra_chains or [])
        chain_names = self._generate_chain_names(total_chains)
        if total_chains > 62:
            print(f"  ПРЕДУПРЕЖДЕНИЕ [{tag}]: {total_chains} цепей — "
                  f"больше 62 (A-Z,a-z,0-9), используются многосимвольные ID цепей, "
                  f"которые legacy PDB может не поддерживать (используйте mmCIF).")

        chain_id_counter = 0
        final_layers = []
        for layer in layers:
            current_layer_chains = []
            for chain in layer:
                new_chain = chain.clone()
                new_chain.name = chain_names[chain_id_counter]
                chain_id_counter += 1
                new_model.add_chain(new_chain)
                current_layer_chains.append(new_chain)
            final_layers.append(current_layer_chains)

        # Достроенные цепи ДНК/РНК (см. _extend_nucleic_acid_chain) — НЕ
        # часть "слоёв" (своя, отдельная от белка периодичность), поэтому
        # не участвуют в final_layers и в последующей layer-to-layer
        # Кабш-валидации — просто дописываются в ту же итоговую модель.
        for chain in (extra_chains or []):
            new_chain = chain.clone()
            new_chain.name = chain_names[chain_id_counter]
            chain_id_counter += 1
            new_model.add_chain(new_chain)

        new_doc.add_model(new_model)
        new_doc.setup_entities()
        new_doc.make_mmcif_document().write_file(str(output_path))
        return final_layers

    @staticmethod
    def _detect_non_amyloid_signals(model):
        """
        Дешёвая проверка ДО какой-либо детекции ядра/слоёв: ищет в СЫРОЙ
        структуре (все цепи, включая гетероатомные — до _clean_ligands)
        кофакторы, характерные для функционально ДРУГИХ систем (фотосинтез,
        электрон-транспорт и т.п.), а не для амилоидов. Возвращает список
        найденных сигналов (пустой список — сигналов нет).

        Раньше здесь была ещё проверка на нуклеиновые кислоты (ДНК/РНК) —
        убрана: на практике давала ложные срабатывания на настоящих
        амилоидах, а не только на случайно попавших в выборку не-амилоидах
        (как было с 7UOE/8FS7 изначально).
        """
        signals = []
        found_cofactors = set()
        for ch in model:
            for res in ch:
                name = res.name.strip().upper()
                if name in NON_AMYLOID_COFACTORS:
                    found_cofactors.add(name)
        if found_cofactors:
            signals.append(f"в структуре есть кофакторы, нехарактерные для амилоидов "
                            f"({', '.join(sorted(found_cofactors))}) — похоже на белок "
                            f"другой функциональной системы (фотосинтез, электрон-транспорт "
                            f"и т.п.), а не амилоид")
        return signals

    def _load_model(self, input_path: Path):
        """
        Загрузка модели из файла — вынесена в отдельный переопределяемый
        метод специально для того, чтобы альтернативные стратегии могли
        вмешаться ДО начала основной логики (например,
        amyloid_processor_merge_split_chains.py объединяет искусственно
        разбитые пополам цепи ещё на этом шаге), не переопределяя весь
        process_structure целиком.

        Заодно сохраняет self._last_connections — ковалентные связи
        (LINK/struct_conn) верхнего уровня Structure (не Model, поэтому
        их нельзя просто вернуть вместе с model). Нужны для того, чтобы
        отличать настоящие лиганды/буфер от ковалентно пришитых модификаций
        (см. _analyze_covalent_connections) — например, гликанов. Если
        какая-то стратегия переопределяет _load_model и не выставляет
        этот атрибут, process_structure подставит пустой список —
        поведение без учёта ковалентных связей, как было раньше.
        """
        doc = gemmi.read_structure(str(input_path))
        self._last_connections = list(doc.connections)
        return doc[0]

    def _analyze_covalent_connections(self, connections, model):
        """
        Разбирает список ковалентных связей (Structure.connections,
        ConnectionType.Covale — то, что в legacy PDB было LINK-записями)
        и определяет:

          covalent_keep_by_chain — {имя_полимерной_цепи: {(seqid, имя), ...}}
            — какие конкретные остатки внутри ПОЛИМЕРНЫХ цепей нельзя
            удалять в _clean_ligands, несмотря на код остатка (например,
            ACY, обычно буферный, но здесь ковалентно пришитый линкер —
            см. разбор 7F29). Пара (номер, имя), не голый номер — см.
            пояснение в _clean_ligands про риск коллизии после слияния.

          chain_merge_map — {имя_НЕполимерной_цепи: имя_полимерной_цепи}
            — какие целиком отдельные (branched/ligand) цепи нужно
            физически слить в какую полимерную цепь, потому что они с
            ней ковалентно связаны — напрямую или транзитивно (как
            X6X связан с полимером напрямую, а GAL — только через X6X).

        Ничего не решает про "хороший ли это лиганд вообще" на уровне
        кода остатка — только "эта конкретная связь ковалентная, а не
        случайное соседство", что и отличает модификацию от буфера/
        криопротектора того же самого химического класса.
        """
        polymer_names = {ch.name for ch in model if ch.get_polymer()}

        covalent_keep_by_chain = {}
        chain_links = {}
        for con in connections:
            if con.type != gemmi.ConnectionType.Covale:
                continue
            p1, p2 = con.partner1, con.partner2
            chain_links.setdefault(p1.chain_name, set()).add(p2.chain_name)
            chain_links.setdefault(p2.chain_name, set()).add(p1.chain_name)
            for p in (p1, p2):
                if p.chain_name in polymer_names:
                    covalent_keep_by_chain.setdefault(p.chain_name, set()).add(
                        (p.res_id.seqid.num, p.res_id.name.strip().upper()))

        chain_merge_map = {}
        non_polymer_starts = [n for n in chain_links if n not in polymer_names]
        for start in non_polymer_starts:
            seen = {start}
            queue = [start]
            found_parent = None
            while queue and found_parent is None:
                cur = queue.pop()
                for nxt in chain_links.get(cur, ()):
                    if nxt in polymer_names:
                        found_parent = nxt
                        break
                    if nxt not in seen:
                        seen.add(nxt)
                        queue.append(nxt)
            if found_parent:
                chain_merge_map[start] = found_parent

        return covalent_keep_by_chain, chain_merge_map

    def process_structure(self, input_path: Path, output_path: Path, force_P: int = None):
        """
        force_P — если задан, используется как ЗАДАННОЕ ЧИСЛО протофиламентов
        вместо автоматического подбора _detect_layers. Нужен для случаев,
        где geometрия принципиально неоднозначна (см. категория
        large_stable_twist — twist около 180° математически неотличим от
        вдвое заниженного P) и правильное P известно только из внешнего
        источника (статья/описание депозита), не из самой структуры.
        Пример из практики: 7SP1 (RNA-induced tau amyloid fibril) —
        автоматика определила P=3, twist≈177.5°; в статье прямо указано
        P=2 (\"eight tau layers of each protofilament\", два протофиламента) —
        пересчитано с force_P=2 подтвердило: с правильным P twist оказывается
        маленьким и стабильным (~4.9°), а не близким к 180°.
        """
        model = self._load_model(input_path)

        non_amyloid_signals = self._detect_non_amyloid_signals(model)

        raw_chains = [ch for ch in model if ch.get_polymer()]
        if not raw_chains:
            print(f"  ОШИБКА [{input_path.name}]: полимерные цепи не найдены, структура пропущена.")
            note = "полимерные цепи не найдены"
            if non_amyloid_signals:
                note += "; " + "; ".join(non_amyloid_signals)
            return {"file": input_path.name, "status": "skipped", "note": note,
                    "review_categories": ["possibly_not_amyloid"] if non_amyloid_signals else []}

        # --- Ковалентно пришитые модификации (гликаны, GPI-якорь и т.п.) ---
        # Сначала определяем, что с чем ковалентно связано (LINK/struct_conn),
        # ДО очистки лигандов — иначе branched-цепь гликана будет удалена
        # тем же способом, что и обычная примесь, просто раньше (фильтром
        # "ch.get_polymer()" на уровне модели), и до _clean_ligands не
        # дойдёт вообще. См. разбор реальной структуры 7F29 (дисахарид на
        # Aβ, связка ACY[в цепи белка]-X6X-GAL[отдельные цепи]).
        connections = getattr(self, "_last_connections", [])
        covalent_keep_by_chain, chain_merge_map = self._analyze_covalent_connections(
            connections, model)

        if chain_merge_map:
            all_chains_by_name = {ch.name: ch for ch in model}
            raw_chains_by_name = {ch.name: ch for ch in raw_chains}
            for branched_name, parent_name in chain_merge_map.items():
                branched_chain = all_chains_by_name.get(branched_name)
                parent_chain = raw_chains_by_name.get(parent_name)
                if branched_chain is None or parent_chain is None:
                    continue
                keep_ids = covalent_keep_by_chain.setdefault(parent_name, set())
                for res in branched_chain:
                    parent_chain.add_residue(res.clone())
                    keep_ids.add((res.seqid.num, res.name.strip().upper()))
                print(f"  [ковалентная связь] цепь {branched_name} слита в {parent_name} "
                      f"({len(list(branched_chain))} остатков — модификация, не отдельная "
                      f"цепь фибриллы)")

        # --- Удаление искусственных лигандов (криопротекторы, буферные
        # молекулы и т.п.), сохраняя полимер, природные ионы металлов и
        # конкретные экземпляры остатков с подтверждённой ковалентной
        # связью (см. выше) ---
        cleaned_chains = []
        all_removed = []
        for ch in raw_chains:
            new_ch, removed = self._clean_ligands(
                ch, covalent_keep_ids=covalent_keep_by_chain.get(ch.name))
            cleaned_chains.append(new_ch)
            all_removed.extend(removed)
        raw_chains = cleaned_chains
        if all_removed:
            removed_counts = Counter(all_removed)
            removed_str = ", ".join(f"{name}×{count}" for name, count in removed_counts.most_common())
            print(f"  Удалены искусственные лиганды/буферные молекулы: {removed_str}")

        chain_lengths = [len(list(ch)) for ch in raw_chains]
        print(f"Обработка {input_path.name}: полимерных цепей = {len(raw_chains)}, "
              f"длины цепей (остатков) = min {min(chain_lengths)}, max {max(chain_lengths)}, "
              f"медиана {sorted(chain_lengths)[len(chain_lengths)//2]}")

        review_flag = False
        review_reasons = []
        # Машиночитаемые категории причин review — нужны, чтобы отдельный
        # оркестратор мог автоматически направить структуру на подходящую
        # альтернативную обработку (см. amyloid_processor_orchestrator.py):
        #   "ambiguous_matching"     — неоднозначное сопоставление цепей между
        #                              протофиламентами (большой разброс
        #                              rise/twist) -> кандидат на split-скрипт
        #   "extrapolation_risk"     — мало реальных слоёв, большая доля
        #                              достройки -> кандидат на двустороннюю
        #                              достройку (не только с одного конца)
        #   "architectural_mismatch" — структура, скорее всего, в принципе не
        #                              той архитектуры (антипараллельная упаковка,
        #                              неоднозначная 2₁-симметрия, сбой детекции
        #                              ядра/слоёв и т.п.) -> чинить не пытаемся,
        #                              только предупреждаем
        review_categories = []

        if non_amyloid_signals:
            for signal in non_amyloid_signals:
                print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {signal}.")
                review_flag = True
                review_reasons.append(signal)
                review_categories.append("possibly_not_amyloid")

        # --- Вырезание амилоидного ядра (удаление бахромы/разветвлений) ---
        core_range = self._identify_core_range(raw_chains)
        core_range_originally_none = core_range is None
        all_seqids = set(res.seqid.num for ch in raw_chains for res in ch)
        total_residues = len(all_seqids)
        min_reasonable_core = max(10, int(0.3 * total_residues))

        if core_range is not None:
            start, end = core_range
            # Реальное число остатков, которые попадут в ядро — НЕ номинальная
            # длина диапазона (end-start+1), а сколько остатков в этом
            # диапазоне действительно присутствует. Если в нумерации есть
            # разрывы (например, структура из двух отдельных фрагментов —
            # N- и C-концевого после протеолиза), номинальная длина диапазона
            # может сильно превышать реальное число остатков.
            filled_count = len([s for s in all_seqids if start <= s <= end])
            nominal_span = end - start + 1
            if filled_count < min_reasonable_core:
                note = (f"определённое ядро подозрительно короткое ({filled_count} из "
                         f"{total_residues} остатков, порог {min_reasonable_core}) — похоже на сбой "
                         f"детекции (мало цепей для надёжной статистики контактов). Обрезка по "
                         f"остаткам отменяется, используется структура целиком — вероятно, "
                         f"бахрома/разветвления остались необрезанными.")
                print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note}")
                core_range = None
                review_flag = True
                review_reasons.append(note)
                review_categories.append("core_too_short")
            elif filled_count < 0.6 * nominal_span:
                print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: диапазон ядра {start}-{end} содержит "
                      f"разрывы в нумерации остатков — реально присутствует только {filled_count} "
                      f"из {nominal_span} номеров в этом диапазоне ({100*filled_count/nominal_span:.0f}%). "
                      f"Похоже, структура состоит из нескольких фрагментов (например, после "
                      f"протеолитического расщепления) — проверьте результат вручную.")
                review_flag = True
                review_reasons.append(f"диапазон ядра {start}-{end} содержит значительные разрывы "
                                        f"в нумерации остатков ({filled_count} из {nominal_span}, "
                                        f"{100*filled_count/nominal_span:.0f}%) — возможно, структура "
                                        f"состоит из нескольких фрагментов.")
                review_categories.append("core_gaps")

        if core_range is None:
            if core_range_originally_none:
                note = ("не удалось определить ядро по остаткам (слишком мало цепей для надёжной "
                         "статистики контактов) — используется структура целиком, вероятно, "
                         "бахрома/разветвления остались необрезанными.")
                print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note}")
                review_flag = True
                review_reasons.append(note)
                review_categories.append("core_not_found")
            core_chains = [ch.clone() for ch in raw_chains]
        else:
            start, end = core_range
            filled_count = len([s for s in all_seqids if start <= s <= end])
            print(f"  Ядро определено как остатки {start}-{end} "
                  f"({filled_count} из ~{total_residues}, убрано ~{total_residues - filled_count} "
                  f"остатков бахромы)")
            core_chains = [self._trim_chain(ch, start, end) for ch in raw_chains]

        # --- Проверка: осталось ли в финальном содержимом что-то, кроме
        # стандартных аминокислот и природных ионов? Все остальные классы
        # (PTM, фарнезил, вода, ATP/GTP/CTP, ДНК/РНК, слитые гликаны) были
        # добавлены в whitelist в рамках отдельной работы над лигандами и
        # НЕ гарантированно корректно ведут себя при достройке слоёв — это
        # не гипотетическое опасение, а факт, воспроизведённый на практике
        # (вода на 8TER копируется при достройке в физически неправдоподобной
        # позиции). Флагуем ЛЮБОЙ такой случай для обязательной визуальной
        # проверки построенного результата, а не только известные уже
        # проблемные классы — до отдельной проверки каждого класса на
        # реальных данных доверять достройке в этих случаях нельзя.
        nonstandard_found = Counter()
        for ch in core_chains:
            for res in ch:
                name = res.name.strip().upper()
                if name not in STANDARD_POLYMER_RESIDUES and name not in NATURAL_ION_RESIDUES:
                    nonstandard_found[name] += 1
        if nonstandard_found:
            found_str = ", ".join(f"{name}×{count}" for name, count in nonstandard_found.most_common())
            note = (f"в итоговой структуре сохранено что-то, кроме стандартных аминокислот и "
                    f"природных ионов ({found_str}). Два разных случая: (а) содержимое БЕЗ атома "
                    f"CA (например, остатки ДНК/РНК) не участвует в детекции слоёв "
                    f"(_detect_layers работает только по CA) — для цепей ДНК/РНК отдельно "
                    f"выполняется попытка достройки вдоль оси фибриллы своим механизмом "
                    f"(см. категории nucleic_acid_extended/nucleic_acid_not_extended ниже, "
                    f"если применимо); (б) остальное (PTM, фарнезил, вода, ATP/GTP/CTP, слитые "
                    f"гликаны) — физически размножается вместе со слоем при достройке, но эта "
                    f"конкретная структура отдельно визуально не проверялась (см. историю: вода "
                    f"на 8TER давала физически неправдоподобный результат при достройке именно "
                    f"в такой ситуации). В обоих случаях — обязательно проверьте построенную "
                    f"структуру визуально, прежде чем доверять результату.")
            print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note}")
            review_flag = True
            review_reasons.append(note)
            review_categories.append("nonstandard_content")

        layers, main_axis_vec, sorted_projections = self._detect_layers(core_chains, force_P=force_P)
        initial_count = len(layers)
        axis_str = f"[{main_axis_vec[0]:.2f}, {main_axis_vec[1]:.2f}, {main_axis_vec[2]:.2f}]" if main_axis_vec is not None else "?"
        layer_sizes = [len(layer) for layer in layers]
        n_protofilaments = layer_sizes[0] if layer_sizes else 0
        print(f"  Найдено слоев ядра = {initial_count} (протофиламентов P = {n_protofilaments}, "
              f"ось {axis_str}), целевых = {self.target_layers}")
        print(f"  Размер каждого слоя (число цепей): {layer_sizes}")
        print(f"  Проекции центроидов цепей на ось (отсортированы): {sorted_projections}")

        # Стабилизируем порядок цепей внутри слоёв (см. _stabilize_layer_order) —
        # до этого шага позиция k внутри слоя не гарантированно соответствует
        # одному и тому же протофиламенту во всех слоях.
        layers = self._stabilize_layer_order(layers)

        if initial_count == 0:
            print(f"  ОШИБКА [{input_path.name}]: слои не обнаружены после вырезания ядра, "
                  f"структура пропущена.")
            note = "слои не обнаружены после вырезания ядра"
            if review_reasons:
                note += "; " + "; ".join(review_reasons)
            return {"file": input_path.name, "status": "skipped", "note": note,
                    "review_categories": sorted(set(review_categories))}

        if initial_count == 1:
            note = (f"обнаружен только 1 слой ({layer_sizes[0]} цепей) — нет пары слоёв для "
                    f"вычисления rise/twist. Скорее всего, скачанный файл содержит только один "
                    f"'срез' фибриллы (одна асимметричная единица) — проверьте настройки "
                    f"скачивания (assembly/biological unit) в rcsbapi. Скрипт всё равно "
                    f"попытается достроить {self.target_layers} слоёв (без сдвига между ними, "
                    f"т.к. шаг неизвестен) — результат заведомо требует ручной проверки.")
            print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note}")
            review_flag = True
            review_reasons.append(note)
            review_categories.append("single_layer")

        layers = self._trim_to_consistent_core(layers, tag=input_path.stem, axis_vec=main_axis_vec)
        if len(layers) < initial_count:
            print(f"  После отбраковки нерегулярных крайних слоёв: {len(layers)} "
                  f"(было {initial_count}), размеры оставшихся слоёв: {[len(l) for l in layers]}")
        initial_count = len(layers)

        # Трансформацию считаем всегда (нужна и для достройки, и для справки в логе)
        R_avg, t_avg, high_variance_note = self._average_growth_transform(
            layers, tag=input_path.stem, axis_vec=main_axis_vec)
        if high_variance_note:
            review_flag = True
            review_reasons.append(high_variance_note)
            review_categories.append("ambiguous_matching")

        # --- Проверка физической вменяемости найденного шага роста ---
        # rise больше общего размаха структуры вдоль оси — всегда явная
        # ошибка (число слоёв определено неверно и т.п.).
        #
        # Большой twist (~180°) — НЕ всегда ошибка. Если он при этом ещё и
        # СТАБИЛЕН (низкий разброс между парами, high_variance_note не
        # сработал выше), это похоже на настоящую 2₁ винтовую симметрию —
        # распространённый тип упаковки протофиламентов в амилоидах (см.,
        # например, описание 6A6B: "two protofilaments intertwining along
        # an approximate 2_1 screw axis"). Применённое повторно, такое
        # жёсткое движение корректно строит регулярную структуру (слои
        # просто чередуют ориентацию ~0°/~180°, сдвигаясь на половину
        # шага) — это не ошибка, а другой, но полностью законный вариант
        # геометрии. Настоящий признак проблемы — именно НЕСТАБИЛЬНОСТЬ
        # (большой разброс между парами), которую high_variance_note уже
        # ловит отдельно. Поэтому большой, но стабильный twist только
        # помечается информационно, а не блокируется как "неправдоподобный".
        axial_span = sorted_projections[-1] - sorted_projections[0] if len(sorted_projections) >= 2 else 0.0
        fit_angle_rad = np.arccos(np.clip((np.trace(R_avg) - 1) / 2, -1, 1))
        fit_angle_deg = np.degrees(fit_angle_rad)
        fit_rise = float(np.dot(t_avg, main_axis_vec)) if main_axis_vec is not None else None
        implausible_rise = fit_rise is not None and (abs(fit_rise) > max(axial_span, 1e-6) or abs(fit_rise) > 20.0)
        large_stable_twist = fit_angle_deg > 90.0 and high_variance_note is None

        # --- Большой стабильный twist: две принципиально неразличимые трактовки ---
        # Angle ~180° со стабильным шагом означает ЛИБО (а) настоящую 2₁
        # винтовую симметрию внутри одного протофиламента (P определён
        # верно), ЛИБО (б) P занижен вдвое — то, что выглядит как
        # "слои одного протофиламента", на самом деле чередование ДВУХ
        # разных протофиламентов, связанных C2-симметрией.
        #
        # Эти два случая МАТЕМАТИЧЕСКИ НЕРАЗЛИЧИМЫ по одной геометрии: для
        # угла θ≈180°-ε удвоение P почти всегда даёт маленький угол
        # (2θ mod 360 ≈ 2ε) — это чистая арифметика по модулю, она
        # "сработает" одинаково что для настоящего P=1, что для реально
        # заниженного P, независимо от того, какой случай на самом деле
        # верен. Поэтому автоматически выбирать между ними нельзя —
        # честно показываем обе трактовки и оставляем решение человеку.
        doubled_note = ""
        if force_P is None and large_stable_twist and len(core_chains) // (n_protofilaments * 2) >= 2:
            doubled_P = n_protofilaments * 2
            alt_layers, alt_axis_vec, _ = self._detect_layers(core_chains, force_P=doubled_P)
            if alt_layers:
                alt_layers = self._stabilize_layer_order(alt_layers)
                alt_R, _, alt_high_variance_note = self._average_growth_transform(
                    alt_layers, tag=input_path.stem + " (P×2, только для справки)", axis_vec=alt_axis_vec)
                alt_angle_deg = np.degrees(np.arccos(np.clip((np.trace(alt_R) - 1) / 2, -1, 1)))
                doubled_note = (f" Если реально протофиламентов в {doubled_P} раз больше "
                                 f"(P={doubled_P} вместо {n_protofilaments}), то twist между "
                                 f"истинными слоями составил бы ~{alt_angle_deg:.2f}° "
                                 f"{'(стабильно)' if alt_high_variance_note is None else '(нестабильно)'}.")

        implausible_twist = fit_angle_deg > 90.0 and high_variance_note is not None

        if force_P is not None:
            note = (f"P задан вручную извне ({force_P}), не подобран автоматически — "
                    f"twist между слоями с этим P составил {fit_angle_deg:.2f}°"
                    f"{' (стабильно)' if high_variance_note is None else ' (НЕСТАБИЛЬНО — заданный P, похоже, тоже неверен)'}.")
            print(f"  [{input_path.name}]: {note}")
            review_categories.append("manual_P_override")
        elif large_stable_twist:
            note = (f"twist = {fit_angle_deg:.2f}° (близко к 180°), стабилен между парами слоёв "
                     f"(P={n_protofilaments} протофиламентов). Это МОЖЕТ быть настоящая 2₁ "
                     f"винтовая симметрия (частая упаковка в амилоидах) — тогда всё верно как "
                     f"есть. НО с равным успехом это может означать, что число протофиламентов "
                     f"определено неверно (заниженное вдвое) — чередование цепей ДВУХ разных "
                     f"протофиламентов ошибочно принято за один. Различить эти два случая по "
                     f"одной геометрии невозможно — нужна дополнительная информация (например, "
                     f"число протофиламентов из статьи/описания структуры)." + doubled_note)
            print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note}")
            review_flag = True
            review_reasons.append(note)
            review_categories.append("large_stable_twist")

        if implausible_rise or implausible_twist:
            note = (f"найденный шаг роста физически неправдоподобен (rise={fit_rise:.2f} Å при "
                     f"общем размахе структуры {axial_span:.2f} Å, twist={fit_angle_deg:.2f}°). "
                     f"Похоже, базовое предположение скрипта (все слои — регулярные витки ОДНОЙ "
                     f"спирали с общей осью) для этой структуры не выполняется — возможно, это "
                     f"две отдельные тесно упакованные структуры (например, антипараллельные "
                     f"листы), а не протофиламенты одной фибриллы. Структура всё равно достроена "
                     f"до {self.target_layers} слоёв этой трансформацией — результат заведомо "
                     f"требует ручной проверки.")
            print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note}")
            review_flag = True
            review_reasons.append(note)
            review_categories.append("implausible_transform")

        # Сохраняем реальные (прошедшие все проверки) слои как есть и
        # достраиваем только недостающее — а не пересобираем всё заново из
        # одного эталонного слоя. Так реальные экспериментальные данные
        # остаются в выдаче везде, где они были, и по картинке/по
        # валидации видно, где кончаются настоящие слои и начинаются
        # достроенные (у настоящих rise/twist слегка "дрожит" от пары к
        # паре, у достроенных — идеально одинаковый).
        n_chains_per_layer = len(layers[0])
        if n_chains_per_layer > 8:
            note = (f"{n_chains_per_layer} цепей в одном слое — необычно много протофиламентов, "
                     f"либо детекция слоёв сгруппировала цепи неверно.")
            print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note} Проверьте результат вручную.")
            review_flag = True
            review_reasons.append(note)
            review_categories.append("too_many_chains_per_layer")

        if len(layers) >= self.target_layers:
            # Слоёв достаточно или больше — берём первые target_layers
            # настоящих слоёв как есть, ничего не достраиваем.
            layers = [[ch.clone() for ch in layer] for layer in layers[:self.target_layers]]
            print(f"  Слоёв ядра ({len(layers)}) достаточно — используются реальные слои "
                  f"как есть, достройка не требуется.")
            n_before_built, n_after_built, n_real_used = 0, 0, len(layers)
        else:
            # Слоёв не хватает — оставляем все настоящие как есть и
            # достраиваем недостающие с одного конца, применяя R_avg/t_avg
            # к последнему настоящему слою.
            n_real = len(layers)
            n_built = self.target_layers - n_real
            n_real_pairs = n_real - 1
            layers = [[ch.clone() for ch in layer] for layer in layers]
            print(f"  Слоёв ядра ({n_real}) не хватает до {self.target_layers} — "
                  f"{n_built} слоёв достраивается от последнего "
                  f"настоящего слоя.")

            # --- Риск накопления ошибки при экстраполяции ---
            # R_avg/t_avg применяется ПОСЛЕДОВАТЕЛЬНО n_built раз подряд —
            # даже небольшая неточность оценки (неизбежная при малом числе
            # реальных пар) накапливается геометрически с каждым
            # повторным применением. Локальные проверки (разброс rise/twist
            # МЕЖДУ СОСЕДНИМИ парами) такой дрейф не ловят в принципе — он
            # проявляется только на расстоянии, за пределами того, что мы
            # вообще сравниваем. Если достраиваемых слоёв больше или
            # столько же, сколько настоящих (экстраполяция, а не лёгкая
            # достройка), да ещё и сама трансформация оценена по малой
            # выборке пар — предупреждаем и помечаем на проверку.
            if n_built >= n_real and n_real_pairs <= 4:
                note = (f"достраивается {n_built} слоёв из {self.target_layers} "
                         f"(больше или равно числу настоящих — {n_real}), а трансформация "
                         f"роста оценена всего по {n_real_pairs} реальным парам слоёв. Даже "
                         f"небольшая неточность такой оценки при последовательном "
                         f"({n_built}-кратном) применении может накопиться в заметный дрейф "
                         f"достроенной части в сторону от прямой оси — локальные проверки "
                         f"(разброс между соседними парами) это не ловят, поскольку сравнивают "
                         f"только соседние слои, а не накопленное отклонение на расстоянии. "
                         f"Стоит визуально сверить, что достроенная часть не отклоняется "
                         f"заметно от направления настоящих слоёв.")
                print(f"  ПРЕДУПРЕЖДЕНИЕ [{input_path.name}]: {note}")
                review_flag = True
                review_reasons.append(note)
                review_categories.append("extrapolation_risk")

            layers, n_before_built, n_after_built = self._build_extended_layers(
                layers, R_avg, t_avg, n_built)
            n_real_used = n_real
            print(f"    (достроено: {n_before_built} слоёв в начало, {n_after_built} слоёв в конец)")

        # --- Достройка ДНК/РНК вдоль оси фибриллы (отдельно от белковых
        # слоёв — своя, обычно более простая геометрия, см.
        # _extend_nucleic_acid_chain) ---
        extended_nucleic_chains = []
        nucleic_chains_found = [ch for ch in core_chains
                                if any(res.name.strip().upper() in NUCLEIC_ACID_RESIDUES for res in ch)]
        if nucleic_chains_found:
            protein_axial_proj = []
            for layer in layers:
                for ch in layer:
                    for res in ch:
                        ca = res.find_atom("CA", "*")
                        if ca is not None:
                            p = np.array([ca.pos.x, ca.pos.y, ca.pos.z])
                            protein_axial_proj.append(float(np.dot(p, main_axis_vec)))
            if protein_axial_proj:
                protein_axial_range = (min(protein_axial_proj), max(protein_axial_proj))
                for nuc_chain in nucleic_chains_found:
                    extended_chain, note = self._extend_nucleic_acid_chain(
                        nuc_chain, main_axis_vec, protein_axial_range)
                    extended_nucleic_chains.append(extended_chain)
                    print(f"  [ДНК/РНК] [{input_path.name}]: {note}")
                    if "достройка пропущена" in note:
                        review_flag = True
                        review_reasons.append(note)
                        review_categories.append("nucleic_acid_not_extended")
                    else:
                        review_categories.append("nucleic_acid_extended")
            else:
                print(f"  [ДНК/РНК] [{input_path.name}]: не удалось определить осевой "
                      f"диапазон построенной структуры — достройка ДНК/РНК пропущена.")
                extended_nucleic_chains = nucleic_chains_found

        final_layers = self._assemble_and_write(layers, output_path, tag=input_path.name,
                                                 extra_chains=extended_nucleic_chains)

        # Валидация итоговой сборки: rise, twist И rmsd по каждой паре
        # соседних слоёв. RMSD для пар, где ОБА слоя настоящие — честный
        # показатель качества (насколько хорошо реальные данные вообще
        # укладываются в модель "одна винтовая ось"). RMSD для пар,
        # где хотя бы один слой достроен — по построению будет ~0 (это
        # просто применение одной и той же трансформации, а не независимая
        # проверка) и НЕ говорит о правильности сборки — этот факт явно
        # помечается полем is_real_pair, чтобы не спутать тавтологию с
        # реальным качеством.
        validation_rows = []
        for i in range(len(final_layers) - 1):
            res = self._layer_kabsch(final_layers[i], final_layers[i + 1], axis_vec=main_axis_vec)
            if res is not None:
                is_real_pair = (i >= n_before_built) and (i + 1 < n_before_built + n_real_used)
                validation_rows.append({'pair': f"{i}-{i+1}", 'rise': round(res['rise'], 2),
                                         'twist_deg': round(res['angle_deg'], 2),
                                         'rmsd': round(res['rmsd'], 4),
                                         'is_real_pair': is_real_pair})

        print(f"  Валидация [{input_path.name}]:")
        for row in validation_rows:
            marker = "настоящая" if row['is_real_pair'] else "достроенная"
            print(f"    слои {row['pair']} [{marker}]: rise = {row['rise']} Å, "
                  f"twist = {row['twist_deg']}°, RMSD = {row['rmsd']} Å")

        real_rmsds = [row['rmsd'] for row in validation_rows if row['is_real_pair']]
        rmsd_real_mean = round(float(np.mean(real_rmsds)), 4) if real_rmsds else None
        rmsd_real_max = round(float(np.max(real_rmsds)), 4) if real_rmsds else None

        unique_categories = sorted(set(review_categories))
        severities = {CATEGORY_SEVERITY.get(c, "critical") for c in unique_categories}
        # critical, если ЛЮБАЯ из категорий критична — не даём информационной
        # категории "спрятать" критичную, если они встретились вместе.
        overall_severity = "critical" if "critical" in severities else (
            "informational" if severities else None)

        return {
            "file": input_path.name,
            "status": "needs_review" if review_flag else "ok",
            "note": "; ".join(review_reasons),
            "review_categories": unique_categories,
            "severity": overall_severity,
            "core_range": core_range,
            "initial_layers": initial_count,
            "final_layers": len(final_layers),
            "n_real_layers_used": n_real_used,
            "n_built_before": n_before_built,
            "n_built_after": n_after_built,
            "rmsd_real_mean": rmsd_real_mean,
            "rmsd_real_max": rmsd_real_max,
            "validation": validation_rows,
        }


def download_structures(ids: list[str], output_dir: Path) -> list[Path]:
    # Сама логика скачивания вынесена в отдельный модуль rcsb_downloader.py
    # (не тянуть весь этот файл туда, где нужно только скачивание). Здесь
    # оставлена тонкая обёртка для обратной совместимости с кодом, который
    # уже импортирует download_structures отсюда.
    from rcsb_downloader import download_structures as _download_structures
    return _download_structures(ids, output_dir)


def convert_cif_to_pdb(input_dir: Path, output_dir: Path, cif_files: list = None):
    """
    cif_files — необязательный явный список путей к .cif-файлам для
    конвертации. Если не передан — сканирует ВСЮ input_dir (старое
    поведение, оставлено для обратной совместимости и ручного запуска на
    уже готовой папке). Явный список стоит передавать всегда, когда он
    есть — иначе, если в input_dir остались файлы от предыдущих прогонов
    (в том числе других списков ID), они молча попадут в конвертацию и
    итоговый архив, даже если их не было в текущем запросе.
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    for old_file in output_dir.glob("*.pdb"):
        old_file.unlink()

    if cif_files is None:
        cif_files = list(Path(input_dir).glob("*_processed.cif"))
    else:
        cif_files = [Path(p) for p in cif_files]
    print("\n" + "=" * 40)
    print("Конвертация обработанных структур в PDB...")
    print("=" * 40)

    converted_paths = []
    for cif_path in cif_files:
        try:
            doc = gemmi.read_structure(str(cif_path))
            pdb_path = output_dir / f"{cif_path.stem}.pdb"
            doc.write_pdb(str(pdb_path))
            print(f"Конвертировано: {cif_path.name} -> {pdb_path.name}")
            converted_paths.append(pdb_path)
        except Exception as e:
            print(f"Ошибка конвертации {cif_path.name}: {e}")
    return converted_paths


def zip_pdb_output(output_dir: Path, zip_filename: str = "pdb_output.zip", pdb_files: list = None):
    """
    pdb_files — необязательный явный список путей к .pdb-файлам для
    архивации. Если не передан — сканирует ВСЮ output_dir (старое
    поведение). См. пояснение в convert_cif_to_pdb — та же причина.
    """
    zip_path = Path(zip_filename)
    print("\n" + "=" * 40)
    print(f"Упаковка файлов в архив {zip_path.name}...")
    print("=" * 40)

    with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as zipf:
        if pdb_files is None:
            pdb_files = list(Path(output_dir).glob("*.pdb"))
        else:
            pdb_files = [Path(p) for p in pdb_files]
        if not pdb_files:
            print("Предупреждение: Не найдено ни одного .pdb файла для архивации!")
            return
        for file_path in pdb_files:
            zipf.write(file_path, arcname=file_path.name)
            print(f"Добавлено в архив: {file_path.name}")

    print(f"Архив успешно создан: {zip_path.resolve()}")


# ----------------------------------------------------------------------
# Опциональная диагностика: геометрический поиск возможной ковалентной
# связи МЕЖДУ ДВУМЯ РАЗНЫМИ полимерными белковыми цепями (паттерн
# убиквитинилирования/SUMOилирования — C-конец одной цепи рядом с NZ
# лизина другой). НЕ вызывается автоматически внутри process_structure
# и не влияет на основной пайплайн — история вопроса: связи такого типа
# на практике не всегда попадают в LINK-записи даже в подтверждённых,
# опубликованных конъюгатах (проверено на 2BF8 и 3TBL — 0 connections
# в обоих, хотя изопептидная связь в статьях явно описана и геометрически
# подтверждается), поэтому проверять приходится по расстоянию, а не по
# метаданным файла — а такая проверка, встроенная по умолчанию,
# рискует ложно сработать на обычной плотной упаковке соседних слоёв
# фибриллы. Запускайте вручную, батчем, после основной обработки — см.
# scan_batch_for_polymer_conjugates.
# ----------------------------------------------------------------------

def detect_polymer_polymer_covalent_candidates(model, donor_len_range=(70, 105),
                                                distance_threshold=6.0):
    """
    Ищет пары (donor, acceptor) двух разных полимерных цепей, где C-конец
    donor физически близко (<= distance_threshold, по умолчанию 6 Å — с
    запасом сверх обычной длины амидной связи ~1.3 Å, потому что у
    подтверждённых депозитов часто не хватает последних 1-2 остатков
    убиквитина/SUMO, см. историю разбора 3TBL) к атому NZ какого-нибудь
    лизина acceptor.

    Двойной фильтр по длине цепей — оба условия одновременно:
      1. len(donor) внутри donor_len_range (по умолчанию 70-105 —
         убиквитин 76, SUMO1 ~101, SUMO2/3 ~93 остатка).
      2. |len(donor) - len(acceptor)| > 5.

    Второе условие — не менее важное, чем первое: в амилоидной фибрилле
    все протофиламентные цепи — копии ОДНОГО и того же белка одинаковой
    длины, а соседние слои стоят всего в ~4.5-5 Å друг от друга (rise) —
    без этого фильтра обычная, ничем не примечательная плотная упаковка
    легко давала бы ложные срабатывания. Требование "длины заметно
    разные" отсекает это в принципе: настоящий конъюгат убиквитин/SUMO
    почти всегда пришит именно к белку ДРУГОЙ длины (и, как правило,
    другой природы), не к копии самого себя.

    Возвращает список найденных кандидатов (пустой список — ничего не
    найдено). Ничего не решает и не меняет в самой структуре — только
    диагностика.
    """
    chains = list(model)
    candidates = []
    for donor in chains:
        donor_residues = list(donor)
        if not (donor_len_range[0] <= len(donor_residues) <= donor_len_range[1]):
            continue
        last_res = max(donor_residues, key=lambda r: r.seqid.num)
        c_atom = last_res.find_atom("C", "*")
        if c_atom is None:
            continue
        pos_c = np.array([c_atom.pos.x, c_atom.pos.y, c_atom.pos.z])

        for acceptor in chains:
            if acceptor.name == donor.name:
                continue
            acceptor_residues = list(acceptor)
            if abs(len(acceptor_residues) - len(donor_residues)) <= 5:
                continue
            for res in acceptor_residues:
                if res.name.strip().upper() != "LYS":
                    continue
                nz = res.find_atom("NZ", "*")
                if nz is None:
                    continue
                pos_nz = np.array([nz.pos.x, nz.pos.y, nz.pos.z])
                d = float(np.linalg.norm(pos_c - pos_nz))
                if d <= distance_threshold:
                    candidates.append({
                        "donor_chain": donor.name,
                        "donor_last_residue": last_res.seqid.num,
                        "donor_length": len(donor_residues),
                        "acceptor_chain": acceptor.name,
                        "acceptor_lys": res.seqid.num,
                        "acceptor_length": len(acceptor_residues),
                        "distance": round(d, 2),
                    })
    return candidates


def scan_batch_for_polymer_conjugates(input_dir, reports: list, **kwargs) -> list:
    """
    Проходит по СЫРЫМ файлам (*_full_structure.cif — тем же, что уже
    скачаны для основной обработки, из input_dir) для каждой структуры
    из reports, ищет геометрические признаки полимер-полимерной
    ковалентной связи (см. detect_polymer_polymer_covalent_candidates)
    и, если что-то нашлось, дописывает в соответствующий report:
      - "possible_polymer_conjugate" в review_categories
      - "polymer_conjugate_candidates" — сами найденные пары, для
        отображения в HTML-отчёте.

    Мутирует reports на месте (и возвращает его же, для удобства) —
    вызывайте ДО generate_review_report, чтобы находки попали в отчёт.
    Не требует повторной обработки структур основным пайплайном.

    ВАЖНО: помимо review_categories, также пересчитывает severity/status/
    note у затронутого отчёта — иначе новая категория тихо не будет
    учтена в generate_review_report/is_critical(), которые в первую
    очередь смотрят на уже готовое поле "severity" отчёта (посчитанное
    ДО этого дополнительного прохода), а не пересчитывают его заново по
    review_categories.
    """
    input_dir = Path(input_dir)
    for report in reports:
        if "file" not in report:
            continue
        code = report["file"].split("_full_structure")[0]
        raw_path = input_dir / f"{code}_full_structure.cif"
        if not raw_path.exists():
            continue
        try:
            doc = gemmi.read_structure(str(raw_path))
        except Exception as e:
            print(f"  [{code}] не удалось прочитать для проверки конъюгатов: {e}")
            continue
        candidates = detect_polymer_polymer_covalent_candidates(doc[0], **kwargs)
        if candidates:
            categories = report.setdefault("review_categories", [])
            if "possible_polymer_conjugate" not in categories:
                categories.append("possible_polymer_conjugate")
            report["polymer_conjugate_candidates"] = candidates
            report["severity"] = "critical"
            if report.get("status") != "skipped":
                report["status"] = "needs_review"
            extra_note = (f"возможный полимер-полимерный конъюгат "
                          f"({len(candidates)} кандидат(ов), см. polymer_conjugate_candidates)")
            report["note"] = (report.get("note") + "; " + extra_note) if report.get("note") else extra_note
            print(f"  [{code}] возможный полимер-полимерный конъюгат "
                  f"({len(candidates)} кандидат(ов)): {candidates}")
    return reports


if __name__ == "__main__":
    # ВНИМАНИЕ: это отдельный тестовый прогон для запуска файла НАПРЯМУЮ
    # (не через оркестратор). Папка скачивания намеренно другая
    # (downloaded_structures_v4_selftest), а НЕ ./downloaded_structures —
    # та общая папка используется оркестратором (amyloid_processor_orchestrator.py),
    # и если писать сюда тем же путём, при прямом запуске ЭТОГО файла в
    # неё останутся "чужие" .cif, которые потом молча попадут в следующий
    # прогон оркестратора (он сканирует всю папку целиком), даже если их
    # нет в текущем ids_to_download оркестратора.
    ids_to_download = ["21BQ", "2KIB", "2N0A", "2LBU", "6CU8", "2MXU", "9OYR"]

    download_dir = Path("./downloaded_structures_v4_selftest")
    processed_dir = Path("./processed_output_v4_selftest")
    pdb_output_dir = Path("./pdb_output_v4_selftest")

    for folder in [processed_dir, pdb_output_dir]:
        folder.mkdir(parents=True, exist_ok=True)
        for old_file in folder.glob("*.*"):
            old_file.unlink()

    downloaded_files = download_structures(ids_to_download, download_dir)

    processor = UniversalAmyloidProcessor(target_layers=8)
    summary_reports = []

    for file_path in downloaded_files:
        clean_id = file_path.name.split('_')[0]
        output_file = processed_dir / f"{clean_id}_processed.cif"

        report = processor.process_structure(file_path, output_file)
        if report:
            summary_reports.append(report)
        print("-" * 40)

    print("\n" + "=" * 50)
    print("СВОДНЫЙ ОТЧЕТ ВАЛИДАЦИИ СТРУКТУР")
    print("=" * 50)
    for rep in summary_reports:
        print(f"Файл: {rep['file']} | Ядро: {rep.get('core_range')} | "
              f"Слоев: {rep.get('initial_layers')} -> {rep.get('final_layers')}")
        for row in rep.get('validation', []):
            print(f"    слои {row['pair']}: rise = {row['rise']} Å, twist = {row['twist_deg']}°")
    print("=" * 50)

    needs_review = [r for r in summary_reports if r.get('status') == 'needs_review']
    skipped = [r for r in summary_reports if r.get('status') == 'skipped']
    ok_count = len(summary_reports) - len(needs_review) - len(skipped)

    print("\n" + "=" * 50)
    print(f"ИТОГ: {ok_count} успешно, {len(needs_review)} требуют проверки, {len(skipped)} пропущено")
    print("=" * 50)

    if needs_review:
        print("\n⚠ СТРУКТУРЫ, КОТОРЫЕ СТОИТ ПРОВЕРИТЬ ВРУЧНУЮ:")
        for r in needs_review:
            print(f"  - {r['file']}: {r['note']}")

    if skipped:
        print("\n✗ ПРОПУЩЕННЫЕ СТРУКТУРЫ (файл не создан):")
        for r in skipped:
            print(f"  - {r['file']}: {r['note']}")

    convert_cif_to_pdb(processed_dir, pdb_output_dir)
    zip_pdb_output(pdb_output_dir, "pdb_output.zip")
