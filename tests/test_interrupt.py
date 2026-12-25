"""Остановка во время ожидания записи должна завершать сессию до выхода CLI."""

import signal
import subprocess
import sys
import time
from contextlib import closing
from pathlib import Path

import pytest

from engine import archive, audit


@pytest.mark.parametrize("sig", [signal.SIGINT, signal.SIGTERM])
@pytest.mark.skipif(sys.platform == "win32", reason="Сигналы POSIX")
def test_cli_interrupt_waits_for_commit(tmp_path, sig):
    """Проверяет сохранение последнего пакета при получении сигнала остановки.

    @param tmp_path Временный каталог теста.
    @param sig Сигнал остановки процесса.
    """
    opts = (
        "run --stage wheel --n 10 --k 4 --w 1 --l 0 --engine exact --strategy catalog "
        "--mode target --seconds 20 --threads 1 --batch 1 --nodes 1 --cpu 50 --refresh 6"
    )
    cmd = [sys.executable, "-B", "-m", "engine", "--root", str(tmp_path), *opts.split()]
    with subprocess.Popen(
        cmd, cwd=Path(archive.__file__).resolve().parents[1], stdout=subprocess.PIPE, text=True
    ) as proc:
        try:
            assert "Сессия" in proc.stdout.readline()
            time.sleep(0.06)
            proc.send_signal(sig)
            out = proc.communicate(timeout=10)[0]
        finally:
            if proc.poll() is None:
                proc.kill()
    assert proc.returncode == 0 and '"status": "stopped"' in out
    with closing(archive.connect(tmp_path)) as db:
        row = archive.one(db, "SELECT status,ended,report FROM sessions")
        assert row["status"] == "stopped" and row["ended"] and row["report"]
        assert (tmp_path / "reports" / "1.md").is_file()
        audit.audit(db)
