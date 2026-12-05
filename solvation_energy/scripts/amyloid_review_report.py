# Сводный отчёт по результатам обработки: группирует needs_review-структуры
# по категории (review_categories), показывает ключевые числа для быстрой
# ручной сверки, отдельно — чистые (ok) и пропущенные (skipped) структуры.
#
# Принимает список отчётов — ровно то, что возвращает
# AmyloidOrchestrator.process_batch() (или UniversalAmyloidProcessor.process_structure()
# для каждой структуры, собранные в список).
#
# Задумывался специально для масштаба 100+ структур: вместо того чтобы
# выискивать проблемные места в длинном логе, сразу даёт сгруппированный,
# кликабельный список — что и почему требует внимания.
#
# ДВА УРОВНЯ ВАЖНОСТИ (см. CATEGORY_SEVERITY в amyloid_processor_v4.py):
# на выборке ~100 структур сверка предупреждений с визуальной проверкой
# показала, что часть категорий подтверждается как реальная проблема
# почти всегда (critical), а часть — НИ РАЗУ не подтвердилась визуально
# (informational: extrapolation_risk, large_stable_twist — 0% подтверждённых
# промахов). Обязательный список для проверки строится только из critical;
# informational показывается отдельно, для общей картины, но не требует
# просмотра каждой структуры.

from pathlib import Path
from datetime import datetime
from html import escape as _esc


# (заголовок, описание, важность) — важность здесь только для текста в
# отчёте; реальное разделение на critical/informational делает сам скрипт
# обработки (report["severity"]), это лишь человекочитаемые подписи.
CATEGORY_LABELS = {
    # (заголовок, описание, важность, вероятность_неверной_%, "N из M")
    # Вероятность = доля случаев, где визуальная проверка ПОДТВЕРДИЛА, что
    # структура построена неверно, среди всех структур этой категории,
    # которые реально проверялись глазами. None — вероятность ещё не
    # оценивалась (нет накопленных наблюдений).
    "possibly_not_amyloid": (
        "Вероятно, это вообще не амилоид",
        "В структуре найдены остатки нуклеиновых кислот или кофакторы, "
        "нехарактерные для амилоидов (ДНК/РНК-связывающий белок, фотосистема "
        "и т.п.) — похоже, структура случайно попала в список. Разбирать "
        "геометрию, скорее всего, не имеет смысла — стоит просто исключить "
        "из выборки.",
        "critical", 100, "4/4",
    ),
    "core_not_found": (
        "Ядро не определено вообще",
        "Слишком мало цепей для статистики контактов — вся структура "
        "использована без обрезки бахромы.",
        "critical", 100, "8/8",
    ),
    "core_too_short": (
        "Ядро подозрительно короткое",
        "Детекция ядра нашла подозрительно мало остатков и откатилась на "
        "полную цепь.",
        "critical", 78, "7/9",
    ),
    "single_layer": (
        "Обнаружен только один слой",
        "В скачанном файле нет пары слоёв для вычисления шага — вероятно, "
        "проблема с параметрами скачивания (assembly), а не со скриптом.",
        "critical", None, None,
    ),
    "ambiguous_matching": (
        "Неоднозначное сопоставление протофиламентов",
        "Split-режим уже опробован автоматически (см. поле «метод»). Больше "
        "половины оказываются реальной проблемой, но это НЕ гарантия — "
        "часть таких структур строится нормально.",
        "critical", 58, "7/12",
    ),
    "implausible_transform": (
        "Физически неправдоподобный шаг роста",
        "Структура, похоже, не той архитектуры (например, антипараллельная "
        "упаковка) — модель «одна спираль» тут не подходит в принципе.",
        "critical", None, None,
    ),
    "too_many_chains_per_layer": (
        "Слишком много цепей в одном слое",
        "Необычно большое число протофиламентов на слой — вероятен сбой "
        "группировки цепей.",
        "critical", None, None,
    ),
    "core_gaps": (
        "Разрывы в нумерации остатков ядра",
        "Похоже на структуру из нескольких физических фрагментов (например, "
        "после протеолиза) — чаще НЕ ошибка, а особенность депозита.",
        "informational", None, None,
    ),
    "extrapolation_risk": (
        "Риск накопления ошибки при экстраполяции",
        "Мало реальных слоёв — двусторонняя достройка уже применена "
        "автоматически.",
        "informational", 0, "0/7",
    ),
    "large_stable_twist": (
        "Большой, но стабильный твист (~180°)",
        "Может быть настоящей 2₁ винтовой симметрией — по одной геометрии "
        "неотличимо от заниженного вдвое P. Пересмотрено с «informational» "
        "на «critical»: малая выборка (2 структуры) сначала дала обманчивый "
        "результат (0%), на расширенной выборке — уже 75%.",
        "critical", 75, "3/4",
    ),
    "possible_polymer_conjugate": (
        "Возможна ковалентно пришитая цепь другого белка (убиквитин/SUMO-подобная)",
        "Отдельная (не автоматическая) геометрическая проверка нашла C-конец "
        "одной полимерной цепи в паре ангстрем от лизина другой, заметно "
        "отличающейся по длине — характерный паттерн убиквитинилирования/"
        "SUMOилирования. LINK-записи для такой связи на практике часто "
        "отсутствуют даже в подтверждённых конъюгатах (проверено на 2BF8, "
        "3TBL), поэтому обычная детекция по метаданным файла её не видит. "
        "Такая цепь искажает подсчёт P (число протофиламентов на слой), "
        "если не исключить её вручную перед обработкой — см. поле "
        "polymer_conjugate_candidates для конкретных пар цепь/остаток.",
        "critical", None, None,
    ),
    "nonstandard_content": (
        "В структуре сохранено что-то, кроме стандартных аминокислот/ионов — не полностью проверено",
        "Whitelist для лигандов/модификаций (вода, ДНК/РНК, ATP/GTP/CTP, PTM, "
        "фарнезил, ковалентно слитые гликаны) расширялся отдельно от основного "
        "пайплайна построения слоёв, и не каждый класс проверен на реальных "
        "данных до конца. Два разных известных случая: содержимое без атома CA "
        "(например, ДНК/РНК) не участвует в детекции слоёв (_detect_layers по "
        "CA) — для цепей ДНК/РНК отдельно выполняется попытка достройки своим "
        "механизмом (см. категории nucleic_acid_extended/nucleic_acid_not_"
        "extended, если применимо); остальное (PTM, фарнезил, вода, ATP/GTP/"
        "CTP, слитые гликаны) физически размножается вместе со слоем при "
        "достройке, но КОНКРЕТНО ЭТА структура отдельно не проверялась "
        "визуально (прецедент: вода на 8TER дала физически неправдоподобный "
        "результат именно в такой ситуации). Обязательно откройте построенную "
        "структуру и проверьте глазами, прежде чем доверять результату.",
        "critical", None, None,
    ),
    "manual_P_override": (
        "Число протофиламентов задано вручную (не автоопределение)",
        "Структура была помечена как large_stable_twist (twist около 180° — "
        "геометрически неотличимо от вдвое заниженного P), и правильное P "
        "установлено из внешнего источника (статья/описание депозита), не из "
        "самой геометрии. Не проблема сама по себе — просто пометка для "
        "прозрачности: итоговое P для этой структуры не результат автоматики.",
        "informational", None, None,
    ),
    "nucleic_acid_extended": (
        "Цепь ДНК/РНК успешно достроена вдоль оси фибриллы",
        "В структуре найдена цепь ДНК/РНК, для которой достройка выполнена — "
        "моделью \"чистый перенос\" вдоль подогнанной оси (не тем же механизмом, "
        "что для белковых слоёв: у одиночной нити ДНК/РНК, электростатически "
        "лежащей вдоль поверхности фибриллы, нет устойчивого поворота на шаг, "
        "только равномерный сдвиг — подтверждено на реальных координатах, 7SP1). "
        "Не проблема — пометка для прозрачности, что часть структуры построена "
        "этим отдельным механизмом, не основным.",
        "informational", None, None,
    ),
    "nucleic_acid_not_extended": (
        "Цепь ДНК/РНК НЕ достроена — требуется проверка",
        "В структуре найдена цепь ДНК/РНК, но достройка вдоль оси фибриллы не "
        "выполнена — либо геометрия не подошла под реализованную модель "
        "\"чистый перенос\" (например, похоже на настоящую закрученную нить, "
        "а не прямую — для такого случая нужна другая модель, которая пока не "
        "реализована), либо не хватило данных (мало остатков, не найден опорный "
        "атом). В структуре останутся только реальные, депонированные остатки "
        "ДНК/РНК без достройки — проверьте по note, что именно произошло.",
        "critical", None, None,
    ),
}

CRITICAL_ORDER = ["possibly_not_amyloid", "core_not_found", "core_too_short", "ambiguous_matching",
                  "large_stable_twist", "implausible_transform", "single_layer",
                  "too_many_chains_per_layer", "possible_polymer_conjugate", "nonstandard_content",
                  "nucleic_acid_not_extended"]
INFORMATIONAL_ORDER = ["extrapolation_risk", "core_gaps", "manual_P_override", "nucleic_acid_extended"]
INFORMATIONAL_ORDER = ["extrapolation_risk", "core_gaps"]


def _short(text: str, n: int = 220) -> str:
    text = text or ""
    return text if len(text) <= n else text[:n].rsplit(" ", 1)[0] + "…"


def _note_cell(note: str) -> str:
    """
    Ячейка с причиной: показывает сокращённый текст, полный доступен по
    клику (details/summary — реальный текст на странице, а не браузерная
    подсказка title, у которой есть собственные, ненадёжные ограничения
    по длине/переносу на разных браузерах).
    """
    note = note or ""
    short = _short(note)
    if short == note:
        return f"<td class='note'>{_esc(note)}</td>"
    return (f"<td class='note'><details><summary>{_esc(short)}</summary>"
            f"{_esc(note)}</details></td>")


def _by_rmsd_desc(r: dict):
    """
    Ключ сортировки: по убыванию RMSD настоящих пар — самые "плохие"
    (наибольшее расхождение реальных данных с моделью) идут первыми в
    каждой таблице. Структуры без RMSD (нет ни одной настоящей пары —
    например, single_layer) сортируются в конец: это не "хорошо" в
    смысле RMSD, просто метрику неоткуда взять, и такие случаи уже
    отдельно помечены другой причиной, не нуждаются в приоритете по
    этому конкретному критерию.
    """
    mean = r.get("rmsd_real_mean")
    return mean if mean is not None else -1.0


def _rmsd_cell(r: dict) -> str:
    """
    RMSD (по НАСТОЯЩИМ парам слоёв — среднее и максимум) — честный
    показатель качества укладки реальных данных в модель "одна винтовая
    ось". Для достроенных пар RMSD всегда ~0 по построению (это просто
    повторное применение одной и той же трансформации, а не независимая
    проверка) — сюда НЕ включается, чтобы не создавать иллюзию идеальной
    посадки там, где на самом деле нет собственных данных для проверки.
    """
    mean = r.get("rmsd_real_mean")
    n_before = r.get("n_built_before")
    n_after = r.get("n_built_after")
    if mean is None:
        return "<td class='rmsd'>—</td>"
    max_ = r.get("rmsd_real_max")
    built_note = ""
    if n_before or n_after:
        parts = []
        if n_before:
            parts.append(f"{n_before} в начало")
        if n_after:
            parts.append(f"{n_after} в конец")
        built_note = f"<br><span class='rmsd-built'>достроено: {', '.join(parts)}</span>"
    return f"<td class='rmsd'>{mean:.3f} Å (макс {max_:.3f}){built_note}</td>"


def _category_header(cat: str, count: int) -> str:
    """Заголовок секции категории с бейджем вероятности (если она оценена)."""
    title, desc, _sev, pct, _frac = CATEGORY_LABELS[cat]
    if pct is None:
        badge = '<span class="pct-badge pct-unknown">вероятность не оценена</span>'
    else:
        cls = "pct-high" if pct >= 70 else ("pct-mid" if pct >=
                                            40 else "pct-low")
        badge = (f'<span class="pct-badge {cls}">вероятность, что структура построена '
                 f'неверно: {pct}%</span>')
    return (f"<h2>{title} ({count}) {badge}</h2>"
            f'<div class="cat-desc">{desc}</div>')


def generate_review_report(reports: list, output_path: Path, batch_name: str = "",
                           failed_downloads: list = None) -> Path:
    """
    Строит HTML-отчёт по списку reports (см. формат в шапке файла) и
    сохраняет его в output_path. Возвращает путь к сохранённому файлу.

    failed_downloads — список ID, которые не удалось скачать (см.
    rcsb_downloader.download_structures_detailed). Без явной передачи
    этого списка такие ID остаются НЕВИДИМЫМИ во всём отчёте — они не
    попадают ни в reports (структура даже не дошла до обработки), ни в
    "total structures", создавая ложное впечатление, что все запрошенные
    ID были обработаны.
    """
    output_path = Path(output_path)
    failed_downloads = failed_downloads or []

    ok = [r for r in reports if r.get("status") == "ok"]
    ok_split = [r for r in reports if r.get("status") == "ok_split"]
    ok_cluster_split = [r for r in reports if r.get(
        "status") == "ok_cluster_split"]
    needs_review = [r for r in reports if r.get("status") == "needs_review"]
    skipped = [r for r in reports if r.get("status") == "skipped"]
    # "Всего" считает и то, что даже не дошло до обработки (не скачалось) —
    # иначе цифра тихо занижена относительно реального размера запрошенного
    # списка, и расхождение остаётся незамеченным.
    total = len(reports) + len(failed_downloads)

    def is_critical(r):
        sev = r.get("severity")
        if sev is not None:
            return sev == "critical"
        cats = r.get("review_categories") or []
        return any(CATEGORY_LABELS.get(c, (None, None, "critical"))[2] == "critical" for c in cats) or not cats

    def had_no_extrapolation(r):
        """
        True, если структуре НЕ потребовалось достраивать ни одного слоя —
        реальных слоёв в депозите было достаточно (>= target_layers), и
        весь вывод — это 1:1 настоящие координаты, ничего не экстраполировано
        (см. amyloid_processor_v4.py: n_before_built = n_after_built = 0
        именно в этой ветке, и только в ней).
        Это принципиально меняет цену любого предупреждения: категории вроде
        "implausible_transform" или "large_stable_twist" сигналят о риске,
        что ДОСТРОЕННЫЕ (не существующие в депозите) слои окажутся смещены
        или повёрнуты неверно — но если ничего не достраивалось, достраивать
        нечему, и этот конкретный риск просто отсутствует. Сами координаты
        атомов при этом ни на йоту не меняются относительно исходного файла
        (в отличие от случаев, где что-то реально экстраполировано) — так
        что смешивать такие структуры в общую кучу с теми, где часть слоёв
        придумана, не совсем честно по отношению к масштабу проблемы.
        Поле отсутствует (None) у структур, упавших ДО этой развилки
        (core_not_found и т.п.) — это НЕ считается "без экстраполяции",
        т.к. там вообще неизвестно, сколько слоёв должно было получиться.
        """
        return r.get("n_built_before") == 0 and r.get("n_built_after") == 0

    stable_reviews = [r for r in needs_review if had_no_extrapolation(r)]
    extrapolated_reviews = [r for r in needs_review if not had_no_extrapolation(r)]

    critical_reviews = [r for r in extrapolated_reviews if is_critical(r)]
    informational_only = [r for r in extrapolated_reviews if not is_critical(r)]

    def group_by_category(items, order):
        """
        Каждая структура попадает ровно в ОДНУ (самую приоритетную по
        порядку order — первую совпавшую) категорию, а не во все, где
        она формально отмечена. Это принципиально: когда детекция ядра
        уже провалилась (core_not_found/core_too_short), скрипт
        откатывается на всю цепь целиком, и на этой уже заведомо
        "мусорной" геометрии downstream-проверки (large_stable_twist,
        implausible_transform и т.п.) нередко тоже спонтанно срабатывают
        — это не новая независимая проблема, а вторичное следствие того
        же самого провала. Без этой группировки одна структура "размножа-
        ется" на 2-5 табличных строк, раздувая отчёт. Все реальные причины
        по-прежнему видны в колонке «Причина» (там показан полный note).
        """
        by_cat = {cat: [] for cat in order}
        uncategorized = []
        for r in items:
            cats = [c for c in (r.get("review_categories")
                                or []) if c in by_cat]
            if not cats:
                uncategorized.append(r)
                continue
            primary = next(c for c in order if c in cats)
            by_cat[primary].append(r)
        return by_cat, uncategorized

    critical_by_cat, critical_uncategorized = group_by_category(
        critical_reviews, CRITICAL_ORDER)
    info_by_cat, info_uncategorized = group_by_category(
        informational_only, INFORMATIONAL_ORDER)
    # Для "стабильных" (без экстраполяции) категория может быть в принципе
    # любая (критичная по своей природе или информационная) — важна тут не
    # серьёзность категории самой по себе, а то, что достройки не было.
    # Поэтому группируем по объединённому порядку из обоих списков.
    STABLE_ORDER = CRITICAL_ORDER + \
        [c for c in INFORMATIONAL_ORDER if c not in CRITICAL_ORDER]
    stable_by_cat, stable_uncategorized = group_by_category(
        stable_reviews, STABLE_ORDER)

    html_parts = []
    html_parts.append(f"""<!DOCTYPE html>
<html lang="ru">
<head>
<meta charset="utf-8">
<title>Сводный отчёт по обработке амилоидных структур</title>
<style>
  body {{ font-family: -apple-system, Segoe UI, Arial, sans-serif; background: #14161a;
          color: #e6e6e6; margin: 0; padding: 24px 40px 60px; line-height: 1.5; }}
  h1 {{ font-size: 22px; margin-bottom: 4px; }}
  .subtitle {{ color: #9aa0a8; font-size: 13px; margin-bottom: 28px; }}
  .stats {{ display: flex; gap: 16px; flex-wrap: wrap; margin-bottom: 32px; }}
  .stat-card {{ background: #1e2126; border-radius: 8px; padding: 14px 20px; min-width: 150px; }}
  .stat-card .num {{ font-size: 26px; font-weight: 700; }}
  .stat-card .label {{ font-size: 12px; color: #9aa0a8; margin-top: 2px; }}
  .stat-ok .num {{ color: #4ade80; }}
  .stat-critical .num {{ color: #f87171; }}
  .stat-info .num {{ color: #fbbf24; }}
  .stat-stable .num {{ color: #7dc4ff; }}
  .stat-skip .num {{ color: #9aa0a8; }}
  .section-banner {{ padding: 10px 16px; border-radius: 6px; font-size: 13px; margin: 36px 0 8px; }}
  .banner-critical {{ background: #3a1a1a; color: #ff9d9d; }}
  .banner-info {{ background: #33300f; color: #ffe08a; }}
  h2 {{ font-size: 17px; border-bottom: 1px solid #2a2e35; padding-bottom: 8px; margin-top: 28px; }}
  .cat-desc {{ color: #9aa0a8; font-size: 13px; margin: 4px 0 16px; max-width: 800px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; margin-bottom: 8px; }}
  th {{ text-align: left; color: #9aa0a8; font-weight: 600; padding: 6px 10px;
        border-bottom: 1px solid #2a2e35; }}
  td {{ padding: 7px 10px; border-bottom: 1px solid #22252b; vertical-align: top; }}
  tr:hover td {{ background: #1a1d22; }}
  .badge {{ display: inline-block; padding: 2px 8px; border-radius: 10px; font-size: 11px;
            font-weight: 600; }}
  .badge-main {{ background: #2a2e35; color: #cfd3da; }}
  .badge-split {{ background: #1e3a5f; color: #7dc4ff; }}
  .badge-bidirectional {{ background: #3d2e5f; color: #c4a3ff; }}
  .badge-permutation_rmsd {{ background: #1e3a5f; color: #7dc4ff; }}
  .badge-cluster_split {{ background: #1e4d3a; color: #7de0a8; }}
  .badge-merge_split_chains {{ background: #4d3a1e; color: #ffc47d; }}
  .pct-badge {{ display: inline-block; padding: 2px 10px; border-radius: 10px; font-size: 12px;
                font-weight: 600; margin-left: 10px; vertical-align: middle; }}
  .pct-high {{ background: #3a1a1a; color: #ff9d9d; }}
  .pct-mid {{ background: #33300f; color: #ffe08a; }}
  .pct-low {{ background: #16301c; color: #86e0a0; }}
  .pct-unknown {{ background: #22252b; color: #7c828c; }}
  .methods-box {{ background: #1e2126; border-radius: 8px; padding: 16px 20px; margin-bottom: 28px;
                   font-size: 13px; color: #cfd3da; }}
  .methods-box h3 {{ font-size: 13px; margin: 0 0 8px; color: #9aa0a8; text-transform: uppercase;
                      letter-spacing: 0.04em; }}
  .methods-box p {{ margin: 4px 0; }}
  .methods-box b {{ color: #e6e6e6; }}
  .note {{ color: #cfd3da; white-space: normal; word-break: break-word; }}
  .rmsd {{ color: #cfd3da; white-space: nowrap; font-family: monospace; font-size: 12px; }}
  .rmsd-built {{ color: #7c828c; font-family: -apple-system, Segoe UI, Arial, sans-serif; }}
  .note summary {{ cursor: pointer; }}
  .note summary:hover {{ color: #fbbf24; }}
  .note details[open] summary {{ color: #fbbf24; margin-bottom: 4px; }}
  .file {{ font-family: monospace; color: #fbbf24; }}
  .empty {{ color: #6b7280; font-style: italic; padding: 8px 10px; }}
  .ok-list {{ columns: 3; column-gap: 24px; font-family: monospace; font-size: 13px; }}
  .ok-list div {{ break-inside: avoid; padding: 2px 0; color: #4ade80; }}
  details {{ margin-top: 20px; }}
  summary {{ cursor: pointer; color: #9aa0a8; font-size: 13px; padding: 6px 0; }}
</style>
</head>
<body>
<h1>Сводный отчёт по обработке амилоидных структур{f' — {batch_name}' if batch_name else ''}</h1>
<div class="subtitle">Сформировано: {datetime.now().strftime('%Y-%m-%d %H:%M')}</div>
 
<div class="stats">
  <div class="stat-card stat-ok"><div class="num">{len(ok) + len(ok_split) + len(ok_cluster_split)}</div><div class="label">успешно ({len(ok)} обычно{f' + {len(ok_split)} split' if ok_split else ''}{f' + {len(ok_cluster_split)} cluster_split' if ok_cluster_split else ''})</div></div>
  <div class="stat-card stat-critical"><div class="num">{len(critical_reviews)}</div><div class="label">ОБЯЗАТЕЛЬНО проверить ({len(critical_reviews)*100//total if total else 0}%)</div></div>
  <div class="stat-card stat-info"><div class="num">{len(informational_only)}</div><div class="label">информационно ({len(informational_only)*100//total if total else 0}%)</div></div>
  <div class="stat-card stat-stable"><div class="num">{len(stable_reviews)}</div><div class="label">с пометками, но без достройки ({len(stable_reviews)*100//total if total else 0}%)</div></div>
  <div class="stat-card stat-skip"><div class="num">{len(skipped)}</div><div class="label">пропущено</div></div>
  <div class="stat-card"><div class="num">{total}</div><div class="label">всего структур</div></div>
</div>
 
<div class="methods-box">
<h3>Методы достройки (см. бейджи в колонке «Метод»)</h3>
<p><b>main</b> — обычная (однонаправленная) достройка, без альтернативной стратегии: недостающие
слои пристраиваются подряд с одного конца (за последним настоящим слоем).</p>
<p><b>bidirectional</b> — недостающие слои достраиваются в обе стороны от настоящих
(а не только в одну), чтобы снизить накопление ошибки при малом числе реальных слоёв;
применяется автоматически при риске экстраполяции (категория «extrapolation_risk»).</p>
<p><b>split</b> — структура разбивается на независимые суб-фибриллы (протофиламенты) и
достраивается по частям; применяется автоматически при неоднозначном сопоставлении
протофиламентов (категория «Неоднозначное сопоставление»), когда более точные стратегии
ниже не справились.</p>
<p><b>permutation_rmsd</b> — вместо последовательной (по одному слою за раз) стабилизации порядка
цепей внутри слоя перебираются ВСЕ комбинации перестановок сразу, с выбором по минимальному
суммарному RMSD; среди кандидатов с низким и примерно одинаковым RMSD (см. историю разбора
9JSU) предпочтение отдаётся варианту с наименьшим |twist| — большой twist (~180°) чаще всего
означает, что цепи двух разных протофиламентов спутаны через C2-симметрию, а не настоящую
2₁-винтовую симметрию. Применяется автоматически при категории «ambiguous_matching».</p>
<p><b>cluster_split</b> — для структур, где протофиламенты пространственно РАСХОДЯТСЯ в разные
стороны (настоящая "звёздчатая" топология, не коаксиальная фибрилла): каждый "рукав"
детектируется кластеризацией по расстояниям между цепями и достраивается независимо по
своей собственной оси. Перед этим проверяется, что оси рукавов НЕ параллельны общей оси
фибриллы (см. историю разбора 8EC7) — иначе это обычная многопротофиламентная фибрилла,
и cluster_split отдаёт структуру дальше, permutation_rmsd.</p>
<p><b>merge_split_chains</b> — не самостоятельная стратегия достройки, а предобработка: ищет пары
цепей, которые депозит искусственно разбил на два разных auth_asym_id (обычно из-за большого
неразрешённого участка в середине), и склеивает их в одну цепь ДО начала обычной обработки —
дальше конвейер работает как обычно, уже над правильными (объединёнными) цепями.</p>
</div>
""")

    html_parts.append(f'<div class="section-banner banner-critical">Обязательно проверить визуально — '
                      f'{len(critical_reviews)} структур. Точность разная по категориям (58-100%, '
                      f'см. описание под каждой) — предупреждение НЕ означает, что структура '
                      f'обязательно неверна, но вероятность проблемы заметно повышена.</div>')
    for cat in CRITICAL_ORDER:
        items = sorted(critical_by_cat[cat], key=_by_rmsd_desc, reverse=True)
        if not items:
            continue
        html_parts.append(_category_header(cat, len(items)))
        html_parts.append(
            "<table><tr><th>Файл</th><th>Метод</th><th>Слоёв</th><th>RMSD (настоящие пары)</th><th>Причина (сокращённо)</th></tr>")
        for r in items:
            method = r.get("method", "main")
            badge_cls = f"badge-{method}" if method in (
                "split", "bidirectional", "permutation_rmsd", "cluster_split",
                "merge_split_chains") else "badge-main"
            layers = f"{r.get('initial_layers', '?')} → {r.get('final_layers', '?')}"
            html_parts.append(
                f"<tr><td class='file'>{r.get('file', '?')}</td>"
                f"<td><span class='badge {badge_cls}'>{method}</span></td>"
                f"<td>{layers}</td>"
                + _rmsd_cell(r)
                + _note_cell(r.get('note', '')) + "</tr>"
            )
        html_parts.append("</table>")
    if critical_uncategorized:
        html_parts.append(
            f"<h2>Без категории, но критично ({len(critical_uncategorized)})</h2>")
        html_parts.append("<table><tr><th>Файл</th><th>Причина</th></tr>")
        for r in critical_uncategorized:
            html_parts.append(f"<tr><td class='file'>{r.get('file', '?')}</td>"
                              + _note_cell(r.get('note', '')) + "</tr>")
        html_parts.append("</table>")
    if not critical_reviews and not critical_uncategorized:
        html_parts.append(
            '<div class="empty">ни одной структуры в этой партии</div>')

    html_parts.append("<details>")
    html_parts.append(f'<summary>Информационные пометки — {len(informational_only)} структур '
                      f'(низкая или неоценённая вероятность реальной ошибки — см. проценты внутри). '
                      f'Нажмите, чтобы развернуть.</summary>')
    for cat in INFORMATIONAL_ORDER:
        items = sorted(info_by_cat[cat], key=_by_rmsd_desc, reverse=True)
        if not items:
            continue
        html_parts.append(_category_header(cat, len(items)))
        html_parts.append(
            "<table><tr><th>Файл</th><th>Метод</th><th>Слоёв</th><th>RMSD (настоящие пары)</th><th>Причина (сокращённо)</th></tr>")
        for r in items:
            method = r.get("method", "main")
            badge_cls = f"badge-{method}" if method in (
                "split", "bidirectional", "permutation_rmsd", "cluster_split",
                "merge_split_chains") else "badge-main"
            layers = f"{r.get('initial_layers', '?')} → {r.get('final_layers', '?')}"
            html_parts.append(
                f"<tr><td class='file'>{r.get('file', '?')}</td>"
                f"<td><span class='badge {badge_cls}'>{method}</span></td>"
                f"<td>{layers}</td>"
                + _rmsd_cell(r)
                + _note_cell(r.get('note', '')) + "</tr>"
            )
        html_parts.append("</table>")
    if info_uncategorized:
        html_parts.append(
            f"<h2>Без категории, информационно ({len(info_uncategorized)})</h2>")
        html_parts.append("<table><tr><th>Файл</th><th>Причина</th></tr>")
        for r in info_uncategorized:
            html_parts.append(f"<tr><td class='file'>{r.get('file', '?')}</td>"
                              + _note_cell(r.get('note', '')) + "</tr>")
        html_parts.append("</table>")
    html_parts.append("</details>")

    html_parts.append("<details>")
    html_parts.append(f'<summary>С пометками, но БЕЗ достройки — {len(stable_reviews)} структур. '
                      f'Реальных слоёв в депозите оказалось достаточно, ничего не '
                      f'экстраполировано — все атомы 1:1 из исходного файла. Категории '
                      f'ниже говорят о возможной неоднозначности сопоставления/группировки цепей '
                      f'в РЕАЛЬНЫХ данных, но не о риске неверно построенных (несуществующих) '
                      f'слоёв — такого риска здесь попросту нет. Нажмите, чтобы развернуть.</summary>')
    for cat in STABLE_ORDER:
        items = sorted(stable_by_cat[cat], key=_by_rmsd_desc, reverse=True)
        if not items:
            continue
        html_parts.append(_category_header(cat, len(items)))
        html_parts.append(
            "<table><tr><th>Файл</th><th>Метод</th><th>Слоёв</th><th>RMSD (настоящие пары)</th><th>Причина (сокращённо)</th></tr>")
        for r in items:
            method = r.get("method", "main")
            badge_cls = f"badge-{method}" if method in (
                "split", "bidirectional", "permutation_rmsd", "cluster_split",
                "merge_split_chains") else "badge-main"
            layers = f"{r.get('initial_layers', '?')} → {r.get('final_layers', '?')}"
            html_parts.append(
                f"<tr><td class='file'>{r.get('file', '?')}</td>"
                f"<td><span class='badge {badge_cls}'>{method}</span></td>"
                f"<td>{layers}</td>"
                + _rmsd_cell(r)
                + _note_cell(r.get('note', '')) + "</tr>"
            )
        html_parts.append("</table>")
    if stable_uncategorized:
        html_parts.append(
            f"<h2>Без категории, без достройки ({len(stable_uncategorized)})</h2>")
        html_parts.append("<table><tr><th>Файл</th><th>Причина</th></tr>")
        for r in stable_uncategorized:
            html_parts.append(f"<tr><td class='file'>{r.get('file', '?')}</td>"
                              + _note_cell(r.get('note', '')) + "</tr>")
        html_parts.append("</table>")
    html_parts.append("</details>")

    if skipped:
        html_parts.append(f"<h2>Пропущенные ({len(skipped)})</h2>")
        html_parts.append('<div class="cat-desc">Файл не создан — обработка не смогла даже начаться '
                          '(например, не найдено полимерных цепей или слоёв).</div>')
        html_parts.append("<table><tr><th>Файл</th><th>Причина</th></tr>")
        for r in skipped:
            html_parts.append(f"<tr><td class='file'>{r.get('file', '?')}</td>"
                              + _note_cell(r.get('note', '')) + "</tr>")
        html_parts.append("</table>")

    all_ok = ok + ok_split + ok_cluster_split
    if all_ok:
        html_parts.append(f"<h2>Успешно обработаны ({len(all_ok)})</h2>")
        html_parts.append('<div class="cat-desc">RMSD посчитан и для этих структур (по настоящим '
                          'парам слоёв) — статус «ok» означает, что ни одна из проверок скрипта '
                          'не сработала, но не заменяет визуальную сверку при высоком RMSD.</div>')
        html_parts.append("<table><tr><th>Файл</th><th>Метод</th><th>Слоёв</th>"
                          "<th>RMSD (настоящие пары)</th></tr>")
        for r in sorted(all_ok, key=_by_rmsd_desc, reverse=True):
            status = r.get("status")
            method = ("split" if status == "ok_split" else
                      "cluster_split" if status == "ok_cluster_split" else
                      r.get("method", "main"))
            badge_cls = f"badge-{method}" if method in (
                "split", "bidirectional", "permutation_rmsd", "cluster_split",
                "merge_split_chains") else "badge-main"
            layers = f"{r.get('initial_layers', '?')} → {r.get('final_layers', '?')}"
            html_parts.append(
                f"<tr><td class='file'>{r.get('file', '?')}</td>"
                f"<td><span class='badge {badge_cls}'>{method}</span></td>"
                f"<td>{layers}</td>"
                + _rmsd_cell(r) + "</tr>"
            )
        html_parts.append("</table>")

    html_parts.append("</body></html>")

    output_path.write_text("\n".join(html_parts), encoding="utf-8")
    return output_path


if __name__ == "__main__":
    generate_review_report(
        [], Path("./review_report_example.html"), batch_name="пример")
