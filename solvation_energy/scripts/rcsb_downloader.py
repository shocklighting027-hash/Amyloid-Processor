# Скачивание структур с RCSB PDB — ДВА возможных источника:
#
#   1. "Базовый" файл — https://files.rcsb.org/download/{PDBID}.cif
#      Это то, что реально депонировано (asymmetric unit). Для многих
#      структур этого достаточно — там уже несколько слоёв фибриллы.
#   2. "Biological assembly 1" — https://files.rcsb.org/download/{PDBID}-assembly1.cif
#      Собранная (через операторы симметрии) полная сборка — для
#      депозитов, где в asymmetric unit всего 1-2 слоя, а остальные
#      получаются симметрией, это единственный способ увидеть настоящую
#      многослойную фибриллу.
#
# Обе ссылки — обычный mmCIF напрямую по HTTP, без zip и без сторонних
# библиотек (раньше использовался rcsbapi.model.ModelQuery — от него
# отказались, см. историю разработки).
#
# СТРАТЕГИЯ ВЫБОРА (реализована в оркестраторе, не здесь — см.
# AmyloidOrchestrator.process_id в amyloid_processor_orchestrator.py):
# сначала пробуем базовый файл; если после обработки настоящих слоёв
# оказалось МЕНЬШЕ, чем нужно достроить до target_layers, докачиваем
# biological assembly и пробуем ещё раз — используем тот вариант, где
# реальных (не достроенных) слоёв больше.

from pathlib import Path
import urllib.request
import urllib.error


BASE_URL_TEMPLATE = "https://files.rcsb.org/download/{pdb_id}.cif"
ASSEMBLY_URL_TEMPLATE = "https://files.rcsb.org/download/{pdb_id}-assembly1.cif"


def _download_one(url: str, dest_path: Path) -> bool:
    """Скачивает один файл по URL в dest_path. Возвращает True при успехе."""
    try:
        req = urllib.request.Request(
            url, headers={"User-Agent": "amyloid-pipeline/1.0"})
        with urllib.request.urlopen(req, timeout=60) as response:
            data = response.read()
        if not data or len(data) < 100:
            raise ValueError("пустой или подозрительно маленький ответ")
        dest_path.write_bytes(data)
        return True
    except urllib.error.HTTPError as e:
        print(f"  ПРЕДУПРЕЖДЕНИЕ: не удалось скачать {url} — HTTP {e.code}.")
        return False
    except Exception as e:
        print(f"  ПРЕДУПРЕЖДЕНИЕ: не удалось скачать {url} — {e}.")
        return False


def download_structures(ids: list[str], output_dir: Path, assembly: bool = False) -> list[Path]:
    """
    Скачивает структуры (базовый файл по умолчанию; assembly=True — сразу
    biological assembly 1) для списка PDB ID. Возвращает список путей к
    успешно скачанным файлам — используйте download_structures_detailed,
    если нужно узнать, какие ID не скачались.
    """
    downloaded, _failed = download_structures_detailed(
        ids, output_dir, assembly=assembly)
    return downloaded


def download_structures_detailed(ids: list[str], output_dir: Path, assembly: bool = False) -> tuple:
    """
    То же самое, что download_structures, но возвращает (downloaded, failed).
    assembly=False (по умолчанию) — базовый депонированный файл;
    assembly=True — biological assembly 1. Имя файла на диске одинаковое
    в обоих случаях ({ID}_full_structure.cif) — так, если сначала
    скачали базовый, а потом понадобилась assembly для той же структуры,
    второй вызов просто заменит файл на диске тем же именем, и вся
    остальная логика (пути вывода и т.п.) не зависит от того, какой
    источник реально использовался.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    url_template = ASSEMBLY_URL_TEMPLATE if assembly else BASE_URL_TEMPLATE
    label = "biological assembly 1" if assembly else "базовый файл"

    downloaded_files = []
    failed_ids = []
    for entry_id in ids:
        clean_id = entry_id.strip().upper()
        print(f"Скачивание {clean_id} ({label})...")
        url = url_template.format(pdb_id=clean_id)
        file_path = output_dir / f"{clean_id}_full_structure.cif"
        if _download_one(url, file_path):
            downloaded_files.append(file_path)
        else:
            failed_ids.append(clean_id)
    return downloaded_files, failed_ids


def download_assembly_structures_detailed(ids: list[str], output_dir: Path) -> tuple:
    """Удобный алиас: download_structures_detailed(..., assembly=True)."""
    return download_structures_detailed(ids, output_dir, assembly=True)


if __name__ == "__main__":
    ids_to_download = [
        # впишите список ID сюда
    ]
    DOWNLOAD_DIR = Path("./downloaded_structures")
    downloaded, failed = download_structures_detailed(
        ids_to_download, DOWNLOAD_DIR)
    print(f"\nСкачано файлов: {len(downloaded)} из {len(ids_to_download)}")
    if failed:
        print(f"Не удалось скачать ({len(failed)}): {failed}")
