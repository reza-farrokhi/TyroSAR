from pathlib import Path
import runpy
import re
import pytest
import json
from tyrosar.project_store import ProjectStore

ROOT=Path(__file__).resolve().parents[1]


def test_lock_and_launcher():
    launch=runpy.run_path(str(ROOT/"windows_start.py"))
    launch["check_inputs"]()
    requirements=(ROOT/"requirements-windows.txt").read_text().splitlines()
    assert len(requirements)==58
    assert all(re.fullmatch(r"[a-z0-9._-]+==[^ ]+ --hash=sha256:[0-9a-f]{64}",v) for v in requirements)
    assert b"\r\n" in (ROOT/"run_windows.bat").read_bytes()


def test_release_check():
    report=runpy.run_path(str(ROOT/"scripts/release_check.py"))["check"]()
    assert report["archive_reopened"] and report["plot_export"] and report["invalid_csv_rejected"]
    assert report["pIC50"]==pytest.approx([6.301029995663981,5.6020599913279625])


def test_packaged_demo(tmp_path):
    import shutil
    fixture=ROOT/"examples/windows_demo"
    if not fixture.is_dir():
        pytest.skip("Demo generated locally in the source distribution")
    demo=tmp_path/"مسیر فارسی آزمایشی"
    shutil.copytree(fixture,demo)
    p=ProjectStore(demo)
    assert len(p.read()["runs"])==2 and all(r["status"]=="completed" for r in p.read()["runs"])
    assert p.export_zip().startswith(b"PK")
