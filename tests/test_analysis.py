"""Экспорт реального снимка из временной базы и проверка автономной карты."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from engine import analysis, archive, export


@pytest.fixture
def snapshot(tmp_path):
    source = tmp_path / "снимок.parquet"
    # Синтетические строки для проверки сериализации, вне публичного чтения снимка.
    with archive.writer(tmp_path) as db, archive.journal.transaction(db):
        sid = db.execute("INSERT INTO sessions(started,status) VALUES('test','completed')").lastrowid
        for n in range(4, 17):
            for k in range(3, min(n, 9)):
                if n * k % 2:
                    continue
                p = archive.ensure(db, sid, n, k)
                db.execute(
                    "UPDATE tasks SET ub=lb, proved=1, complete=?, classes=?, method=? WHERE id=?",
                    (int(n % 3 == 0), str(10**25 + 3), "Границы", p["id"]),
                )
                for w, l in ((2, 1), (2, 2), (3, 2)):
                    if n * w * l % 2:
                        continue
                    q = archive.ensure(db, sid, n, k, w, l, parent=p["id"])
                    db.execute(
                        "UPDATE tasks SET ub=lb+?, provisional=?, method=? WHERE id=?",
                        (
                            l,
                            int(n == 4),
                            "Проверка </script><script>window.injected=true</script>",
                            q["id"],
                        ),
                    )
        h = archive.remember(db, 4, 3, [(0, 2), (1, 3)], 1)
        r = archive.ensure(db, sid, 4, 3, 2, 1, ref=h)
        db.execute("UPDATE tasks SET method='EXCLUDED_R' WHERE id=?", (r["id"],))
        archive.ensure(db, sid, 18, 3)
        source.write_bytes(export.table(db, "parquet"))
    return source


def data(html):
    return json.loads(html.split('id="data">', 1)[1].split("</script>", 1)[0])


def test_html_map(snapshot, tmp_path):
    target = tmp_path / "subdir" / "map.html"
    assert analysis.html_map(snapshot, target) == target
    html = target.read_text(encoding="utf-8")
    assert "EXCLUDED_R" not in html and "</script><script>window.injected" not in html
    assert "https://" not in html and "http://" not in html
    parsed = data(html)
    assert [(w, l) for w, l, _ in parsed["layers"]] == [(1, 0), (2, 1), (2, 2), (3, 2)]
    assert parsed["layers"][0][2][0][5] == str(10**25 + 3)
    assert parsed["layers"][0][2][-1][3] is None
    assert parsed["layers"][1][2][0][4] & 4
    before = snapshot.read_bytes()
    with pytest.raises(ValueError):
        analysis.html_map(snapshot, snapshot)
    assert snapshot.read_bytes() == before


def test_empty(tmp_path):
    file = tmp_path / "empty.parquet"
    with archive.writer(tmp_path) as db:
        file.write_bytes(export.table(db, "parquet"))
    html = analysis.html_map(file, tmp_path / "empty.html").read_text(encoding="utf-8")
    assert data(html)["layers"] == []


_BROWSER = r"""
from playwright.sync_api import sync_playwright
import os, sys
with sync_playwright() as pw:
    browser = pw.chromium.launch(executable_path=os.environ['GRE_TEST_BROWSER'], headless=True)
    page = browser.new_page(viewport={'width': 1170, 'height': 850})
    errors = []
    page.on('pageerror', lambda e: errors.append(str(e)))
    page.on('request', lambda request: errors.append(request.url) if not request.url.startswith('file:') else None)
    page.goto(sys.argv[1])
    assert not errors, errors
    assert page.locator('#P').get_attribute('aria-pressed') == 'true'
    assert page.locator('#classes').inner_text() == str(10**25+3)
    assert page.locator('#catalog').inner_text() == 'Неполный'
    assert page.locator('#w').is_disabled()
    if 'GRE_MAP_SCREEN' in os.environ:
        page.screenshot(path=os.environ['GRE_MAP_SCREEN'])
    page.locator('#Q').click()
    assert page.locator('#w').input_value() == '2'
    assert page.locator('#l').input_value() == '1'
    assert page.locator('#upperLabel').inner_text() == 'Условная оценка'
    assert page.locator('#tile0.hatched').count() == 1
    page.select_option('#mode', 'gap')
    assert page.locator('#gap').inner_text() == '1 (условно)'
    page.select_option('#l', '2')
    assert page.locator('#gap').inner_text() == '2 (условно)'
    page.locator('#tile1').click()
    assert page.locator('#point').inner_text() != 'N = 4 · K = 3'
    assert page.locator('#gap').inner_text() == '2'
    assert not page.evaluate('Boolean(window.injected)')
    page.select_option('#w', '3')
    assert page.locator('#l').is_disabled()
    assert page.locator('#l').input_value() == '2'
    page.set_viewport_size({'width': 380, 'height': 760})
    page.locator('#P').click()
    assert page.evaluate('document.documentElement.scrollWidth <= innerWidth')
    assert not errors, errors
    browser.close()
"""


@pytest.mark.skipif(not os.environ.get("GRE_TEST_BROWSER"), reason="Нужен локальный Chromium")
def test_map_in_browser(snapshot, tmp_path):
    html = analysis.html_map(snapshot, tmp_path / "map.html")
    interpreter = Path(__file__).resolve().parents[1] / "scratch/ui-venv/bin/python"
    subprocess.run(
        [str(interpreter) if interpreter.is_file() else sys.executable, "-c", _BROWSER, html.as_uri()],
        check=True,
        timeout=30,
    )
