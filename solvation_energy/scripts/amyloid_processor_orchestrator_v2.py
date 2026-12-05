# ЭКСПЕРИМЕНТАЛЬНАЯ версия оркестратора (v2) — отдельно от проверенной
# amyloid_processor_orchestrator.py, чтобы протестировать три новые
# стратегии, не рискуя уже рабочей версией:
#
#   "single_layer" / "core_not_found" / "core_too_short"
#       -> amyloid_processor_merge_split_chains.py (MergeSplitChainsProcessor)
#          объединяет цепи, искусственно разбитые депозитом пополам из-за
#          разрыва в нумерации остатков (см. историю разбора 6NZN),
#          ДО обычной обработки. Пробуется первым, независимо от
#          дальнейшей категории (если данных всё равно недостаточно —
#          остальные стратегии тоже вряд ли помогут).
#
#   "ambiguous_matching" -> пробуем ПО ОЧЕРЕДИ (используем первую, что
#                            разрешит неоднозначность):
#       1. amyloid_processor_permutation_rmsd.py (PermutationRMSDProcessor)
#          — глобальный (не последовательный) перебор перестановок цепей
#          внутри слоя, выбор по минимальной СУММЕ RMSD. Чинит случаи
#          вроде 9JSU — почти точная симметрия, где последовательная
#          стабилизация даёт локально хорошее, но глобально
#          несогласованное сопоставление.
#       2. amyloid_processor_cluster_split.py (ClusterSplitProcessor)
#          — обнаруживает "звёздчатую" топологию (несколько пространственно
#          разнесённых рукавов вместо одной оси, как 8EC7) и строит каждый
#          рукав независимо.
#       3. amyloid_processor_split_v4.py (SplitFibrilProcessor) — старая,
#          уже проверенная стратегия (разбить на суб-фибриллы вдоль ОДНОЙ
#          оси). Последняя попытка, если первые две не подошли.
#
#   "extrapolation_risk" -> amyloid_processor_bidirectional.py, как и
#                            раньше, без изменений.
#
#   всё остальное -> без изменений, не чиним, только предупреждаем.
#
# Требует рядом (в дополнение к обычному набору):
#   amyloid_processor_merge_split_chains.py, amyloid_processor_permutation_rmsd.py,
#   amyloid_processor_cluster_split.py.

from pathlib import Path
from amyloid_processor_v4 import (
    UniversalAmyloidProcessor, convert_cif_to_pdb, zip_pdb_output
)
from rcsb_downloader import download_structures_detailed, download_assembly_structures_detailed
from amyloid_review_report import generate_review_report
from amyloid_processor_split_v4 import SplitFibrilProcessor
from amyloid_processor_bidirectional import BidirectionalAmyloidProcessor
from amyloid_processor_merge_split_chains import MergeSplitChainsProcessor
from amyloid_processor_permutation_rmsd import PermutationRMSDProcessor
from amyloid_processor_cluster_split import ClusterSplitProcessor


class AmyloidOrchestratorV2:
    """
    То же самое, что AmyloidOrchestrator, но с тремя дополнительными
    стратегиями (merge_split_chains, permutation_rmsd, cluster_split).
    Отдельный класс — специально, чтобы не трогать уже проверенную
    AmyloidOrchestrator, пока новые стратегии не откалиброваны на
    реальных данных.
    """

    # Категории, означающие "данных в базовом файле физически недостаточно,
    # чтобы вообще определить периодичность" — запускают И docкачку
    # biological assembly (см. process_id), И попытку merge_split_chains
    # (см. process_one) — оба механизма решают одну и ту же проблему
    # ("может, в этом файле просто не хватает информации") с разных
    # сторон и не мешают друг другу.
    INSUFFICIENT_DATA_CATEGORIES = {
        "single_layer", "core_not_found", "core_too_short"}

    def __init__(self, target_layers: int = 8):
        self.main_processor = UniversalAmyloidProcessor(
            target_layers=target_layers)
        self.split_processor = SplitFibrilProcessor(
            target_layers=target_layers)
        self.bidirectional_processor = BidirectionalAmyloidProcessor(
            target_layers=target_layers)
        self.merge_split_chains_processor = MergeSplitChainsProcessor(
            target_layers=target_layers)
        self.permutation_rmsd_processor = PermutationRMSDProcessor(
            target_layers=target_layers)
        self.cluster_split_processor = ClusterSplitProcessor(
            target_layers=target_layers)

    @staticmethod
    def _is_improvement(new_report: dict, old_report: dict) -> bool:
        """
        Считает new_report лучше old_report, если: (а) новый статус не
        "skipped" (иначе он бесполезен), И (б) новый статус перестал быть
        needs_review, ПОКА старый им был, ИЛИ (в) настоящих слоёв стало
        больше. Используется для решения "принять результат альтернативной
        стратегии или остаться на прежнем".
        """
        if new_report.get("status") == "skipped":
            return False
        old_status = old_report.get("status")
        new_status = new_report.get("status")
        if old_status == "needs_review" and new_status not in ("needs_review", "skipped"):
            return True
        new_initial = new_report.get("initial_layers") or 0
        old_initial = old_report.get("initial_layers") or 0
        return new_initial > old_initial

    def process_one(self, input_path: Path, output_dir: Path) -> dict:
        """
        Обрабатывает один файл: основной проход + (при необходимости)
        альтернативные стратегии, в порядке, описанном в шапке файла.
        Возвращает итоговый отчёт с полем "method", показывающим, каким
        путём получен финальный результат.
        """
        output_path = output_dir / \
            f"{input_path.stem.replace('_full_structure', '')}_processed.cif"

        report = self.main_processor.process_structure(input_path, output_path)
        report["method"] = "main"

        if report["status"] != "needs_review":
            return report

        categories = set(report.get("review_categories", []))

        # --- Шаг 1: данных физически мало -> пробуем объединить возможно
        # искусственно разбитые цепи, ДО дальнейшей маршрутизации по
        # категориям (объединение может само по себе решить проблему,
        # или хотя бы дать более осмысленные категории для шага 2). ---
        insufficient_data = categories & self.INSUFFICIENT_DATA_CATEGORIES
        if insufficient_data:
            print(f"  -> категория(и) недостатка данных {sorted(insufficient_data)}: "
                  f"пробуем merge_split_chains...")
            merge_report = self.merge_split_chains_processor.process_structure(
                input_path, output_path)
            merge_report["method"] = "merge_split_chains"
            if self._is_improvement(merge_report, report):
                print(f"  -> merge_split_chains дал улучшение "
                      f"(настоящих слоёв: {merge_report.get('initial_layers')} против "
                      f"{report.get('initial_layers')}), используем его результат.")
                merge_report["main_script_note"] = report.get("note", "")
                report = merge_report
                if report["status"] != "needs_review":
                    return report
                categories = set(report.get("review_categories", []))
            else:
                print(f"  -> merge_split_chains не дал улучшения "
                      f"(вероятно, цепи не были искусственно разбиты), оставляем как было.")

        # --- Шаг 2: ambiguous_matching -> пробуем 3 стратегии по очереди ---
        if "ambiguous_matching" in categories:
            # ВАЖНО: сначала проверяем топологию (cluster_split), и только
            # потом чиним порядок цепей ВНУТРИ одной оси (permutation_rmsd).
            # Причина порядка — реальный случай 8EC7: если попробовать
            # permutation_rmsd ПЕРВЫМ на "звёздчатой" структуре, глобальный
            # перебор не может дать хорошего результата (сама модель "одна
            # ось" неприменима), НО уже существующая отбраковка нерегулярных
            # крайних слоёв может выкинуть данные ДРУГИХ рукавов как
            # "выбросы", оставив один рукав с идеальным RMSD — формально
            # ambiguous_matching исчезает, и это выглядит как "успех", хотя
            # на деле 2 из 3 реальных рукавов тихо потеряны, а оставшийся
            # достроен почти с нуля. cluster_split определяет топологию
            # НЕЗАВИСИМО от порядка цепей (по пространственной
            # кластеризации), поэтому не подвержен этой ловушке.
            original_initial = report.get("initial_layers") or 0

            print(f"  -> категория 'ambiguous_matching': сначала проверяем топологию "
                  f"(cluster_split)...")
            cluster_report = self.cluster_split_processor.process_structure_cluster_split(
                input_path, output_path)
            cluster_report["method"] = "cluster_split"
            if cluster_report.get("status") == "ok_cluster_split":
                print(f"  -> cluster_split справился (структура оказалась 'звёздчатой', "
                      f"{cluster_report.get('n_arms')} рукава(ов)), используем его результат.")
                cluster_report["main_script_note"] = report.get("note", "")
                return cluster_report
            print(f"  -> cluster_split неприменим ({cluster_report.get('note', '')}), "
                  f"пробуем permutation_rmsd (глобальный перебор перестановок)...")

            perm_report = self.permutation_rmsd_processor.process_structure(
                input_path, output_path)
            perm_report["method"] = "permutation_rmsd"
            perm_categories = set(perm_report.get("review_categories", []))
            perm_initial = perm_report.get("initial_layers") or 0
            # Защита от того же самого случая 8EC7: если permutation_rmsd
            # (в связке с отбраковкой нерегулярных слоёв) потерял РЕАЛЬНЫЕ
            # слои по сравнению с исходным результатом — это НЕ настоящее
            # разрешение неоднозначности, а тихая потеря данных. Такой
            # результат не принимаем, даже если формально ambiguous_matching
            # пропала из категорий.
            no_data_lost = perm_initial >= original_initial
            if (perm_report.get("status") != "skipped" and "ambiguous_matching" not in perm_categories
                    and no_data_lost):
                print(f"  -> permutation_rmsd разрешил неоднозначность (реальных слоёв: "
                      f"{perm_initial}, было {original_initial}), используем его результат.")
                perm_report["main_script_note"] = report.get("note", "")
                return perm_report
            if not no_data_lost:
                print(f"  -> permutation_rmsd формально убрал ambiguous_matching, но ПОТЕРЯЛ "
                      f"реальные данные (было {original_initial} слоёв, стало {perm_initial}) — "
                      f"похоже на побочный эффект отбраковки выбросов, а не настоящее решение. "
                      f"НЕ принимаем этот результат, пробуем обычный split-режим...")
            else:
                print(f"  -> permutation_rmsd не разрешил неоднозначность, пробуем обычный "
                      f"split-режим...")

            split_report = self.split_processor.process_structure_split(
                input_path, output_path)
            if split_report.get("status") == "ok_split":
                split_report["method"] = "split"
                split_report["main_script_note"] = report.get("note", "")
                print(f"  -> split-режим справился, используем его результат.")
                return split_report

            print(f"  -> ни одна альтернативная стратегия не разрешила неоднозначность "
                  f"(cluster_split, permutation_rmsd, split) — оставляем результат основного "
                  f"скрипта (needs_review).")
            report["alternative_strategies_attempted"] = "permutation_rmsd, cluster_split, split"
            return report

        if "extrapolation_risk" in categories:
            print(
                f"  -> категория 'extrapolation_risk': пробуем двустороннюю достройку...")
            bidir_report = self.bidirectional_processor.process_structure(
                input_path, output_path)
            bidir_report["method"] = "bidirectional"
            bidir_report["main_script_note"] = report.get("note", "")
            print(f"  -> двусторонняя достройка применена (снижает, но не обязательно "
                  f"устраняет риск — сама категория при малой реальной выборке "
                  f"срабатывает независимо от стратегии достройки).")
            return bidir_report

        remaining = sorted(categories) if categories else ["без категории"]
        print(f"  -> категория(и) {remaining}: альтернативная обработка не применяется, "
              f"оставляем как есть.")
        return report

    def process_id(self, pdb_id: str, download_dir: Path, output_dir: Path) -> dict:
        """
        То же самое, что AmyloidOrchestrator.process_id — сначала базовый
        файл, при физической нехватке данных докачиваем biological
        assembly 1 и используем тот вариант, где настоящих слоёв больше.
        """
        download_dir = Path(download_dir)
        pdb_id = pdb_id.strip().upper()

        base_files, base_failed = download_structures_detailed(
            [pdb_id], download_dir, assembly=False)
        if not base_files:
            return {"file": f"{pdb_id}_full_structure.cif", "status": "skipped",
                    "note": "не удалось скачать даже базовый файл", "download_source": None}

        report = self.process_one(base_files[0], output_dir)
        report["download_source"] = "base"

        initial = report.get("initial_layers")
        categories = set(report.get("review_categories", []))
        insufficient = (report.get("status") == "skipped") or bool(
            categories & self.INSUFFICIENT_DATA_CATEGORIES)

        if not insufficient:
            return report

        print(f"  -> базового файла физически недостаточно (настоящих слоёв: {initial}, "
              f"категории: {sorted(categories) or ['—']}) — пробуем biological assembly 1...")
        assembly_files, assembly_failed = download_assembly_structures_detailed([
                                                                                pdb_id], download_dir)
        if not assembly_files:
            print(
                f"  -> biological assembly скачать не удалось, оставляем результат базового файла.")
            return report

        assembly_report = self.process_one(assembly_files[0], output_dir)
        assembly_report["download_source"] = "assembly"
        assembly_initial = assembly_report.get("initial_layers") or 0

        if assembly_report.get("status") != "skipped" and assembly_initial > (initial or 0):
            print(f"  -> biological assembly дал больше настоящих слоёв "
                  f"({assembly_initial} против {initial}) — используем его результат.")
            return assembly_report
        else:
            print(f"  -> biological assembly не дал улучшения (настоящих слоёв: "
                  f"{assembly_initial}) — оставляем результат базового файла.")
            return report

    def process_batch_from_ids(self, ids: list, download_dir: Path, output_dir: Path) -> list:
        download_dir = Path(download_dir)
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        reports = []
        for pdb_id in ids:
            print(f"\nОбработка {pdb_id}...")
            report = self.process_id(pdb_id, download_dir, output_dir)
            reports.append(report)
            print("-" * 40)

        self._print_summary(reports)
        return reports

    def process_batch(self, input_dir: Path, output_dir: Path,
                      cif_files: list = None) -> list:
        output_dir.mkdir(parents=True, exist_ok=True)
        if cif_files is None:
            cif_files = sorted(Path(input_dir).glob("*_full_structure.cif"))
        else:
            cif_files = sorted(cif_files)
        if not cif_files:
            print(
                f"В папке {input_dir} не найдено файлов *_full_structure.cif.")
            return []

        reports = []
        for cif_file in cif_files:
            print(f"\nОбработка {cif_file.name}...")
            report = self.process_one(cif_file, output_dir)
            reports.append(report)
            print("-" * 40)

        self._print_summary(reports)
        return reports

    @staticmethod
    def _print_summary(reports: list):
        print("\n" + "=" * 50)
        print("ИТОГ ОРКЕСТРАЦИИ (v2 — с новыми стратегиями)")
        print("=" * 50)
        by_method = {}
        for r in reports:
            m = r.get("method", "?")
            by_method[m] = by_method.get(m, 0) + 1
        for method, count in sorted(by_method.items()):
            print(f"  {method}: {count}")

        still_review = [r for r in reports if r.get(
            "status") in ("needs_review",)]
        if still_review:
            print(f"\nВсё ещё требуют ручной проверки ({len(still_review)}):")
            for r in still_review:
                print(
                    f"  - {r.get('file')} [{r.get('method')}]: {r.get('note', '')[:150]}")

        skipped = [r for r in reports if r.get("status") == "skipped"]
        if skipped:
            print(f"\nПропущены ({len(skipped)}):")
            for r in skipped:
                print(f"  - {r.get('file')}: {r.get('note', '')}")


if __name__ == "__main__":
    ids_to_download = [
        # впишите список ID сюда — рекомендуется начать именно с тех,
        # что мы уже разбирали руками: 9JSU, 8EC7, 6NZN — чтобы сверить,
        # действительно ли новые стратегии воспроизводят наш ручной фикс
        "9JSU", "8EC7", "6NZN",
    ]

    DOWNLOAD_DIR = Path("./downloaded_structures_v2")
    PROCESSED_DIR = Path("./processed_output_orchestrated_v2")
    PDB_OUTPUT_DIR = Path("./pdb_output_orchestrated_v2")
    TARGET_LAYERS = 8

    orchestrator = AmyloidOrchestratorV2(target_layers=TARGET_LAYERS)
    reports = orchestrator.process_batch_from_ids(
        ids_to_download, DOWNLOAD_DIR, PROCESSED_DIR)

    processed_cif_files = []
    for r in reports:
        if r.get("status") == "skipped":
            continue
        stem = Path(r["file"]).stem.replace("_full_structure", "")
        candidate = PROCESSED_DIR / f"{stem}_processed.cif"
        if candidate.exists():
            processed_cif_files.append(candidate)

    pdb_paths = convert_cif_to_pdb(
        PROCESSED_DIR, PDB_OUTPUT_DIR, cif_files=processed_cif_files)
    zip_pdb_output(
        PDB_OUTPUT_DIR, "pdb_output_orchestrated_v2.zip", pdb_files=pdb_paths)

    report_path = generate_review_report(
        reports, Path("./review_report_v2_strategies.html"))
    print(f"\nСводный отчёт сохранён: {report_path.resolve()}")
