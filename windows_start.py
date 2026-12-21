"""Bootstrap only with a Windows x64 CPython 3.12 interpreter."""
import argparse
import hashlib
import importlib.metadata as metadata
import os
from pathlib import Path
import platform
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
LOCK=ROOT/"requirements-windows.txt"
VENV=ROOT/".venv"
PY=VENV/"Scripts/python.exe"
NEEDED=["app.py","requirements-windows.txt","src/tyrosar/__init__.py",
        "src/tyrosar/workbench_ui.py","src/tyrosar/evaluation_ui.py",
        "data/examples/windows_demo.csv","scripts/release_check.py",
        "src/tyrosar/ui_assets/NotoKufiArabic-Regular.ttf",".streamlit/config.toml"]


def check_inputs():
    missing=[p for p in NEEDED if not (ROOT/p).is_file()]
    if missing:
        raise RuntimeError("Extract the entire ZIP. Missing: "+", ".join(missing))


def ready():
    for row in LOCK.read_text(encoding="ascii").splitlines():
        name,version=row.split()[0].split("==")
        try:
            if metadata.version(name)!=version:
                return False
        except metadata.PackageNotFoundError:
            return False
    return True


def launch(mode):
    os.chdir(ROOT)
    check_inputs()
    if sys.platform!="win32" or sys.version_info[:2]!=(3,12) or sys.maxsize<2**32 or platform.machine().lower() not in ("amd64","x86_64"):
        raise RuntimeError("Install Python 3.12 x64 for Windows.")
    if not PY.exists():
        subprocess.run([sys.executable,"-m","venv",str(VENV)],check=True)
    env=dict(os.environ,PYTHONUTF8="1",PYTHONNOUSERSITE="1",PYTHONPATH=str(ROOT/"src"),
             PIP_DISABLE_PIP_VERSION_CHECK="1")
    env.pop("PYTHONHOME",None)
    def run(*cmd):
        subprocess.run([str(PY),*cmd],env=env,check=True)
    if Path(sys.prefix).resolve()!=VENV.resolve():
        run(str(Path(__file__).resolve()),mode)
        return
    stamp=VENV/"tyrosar-ready"
    digest=hashlib.sha256(LOCK.read_bytes()).hexdigest()
    setup=not stamp.exists() or stamp.read_text()!=digest or not ready()
    if setup:
        opts=["--no-index","--find-links",str(ROOT/"wheelhouse")] if (ROOT/"wheelhouse").is_dir() else []
        run("-m","pip","install","--only-binary=:all:","--require-hashes","--no-deps",*opts,"-r",str(LOCK))
        run("-m","pip","check")
        if not ready():
            raise RuntimeError("Dependency verification failed")
    if mode=="check" or setup:
        run("scripts/release_check.py","--output","release_check.json")
        stamp.write_text(digest)
    if mode=="run":
        run("-m","streamlit","run","app.py","--server.address=127.0.0.1",
            "--server.headless=false","--browser.serverAddress=localhost","--browser.gatherUsageStats=false")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("mode",choices=["run","check"],default="run",nargs="?")
    try:
        launch(parser.parse_args().mode)
    except (OSError,RuntimeError,subprocess.CalledProcessError) as err:
        print("TyroSAR setup or startup failed:",err)
        sys.exit(1)
