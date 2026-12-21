"""One source and one protocol per plot. Never pool studies by compound name."""
import csv
import hashlib
import io
import json
import math
import platform
import zipfile
from pathlib import Path
import matplotlib
from . import plot_series

FIELDS = "series status source target method forcefield reference atoms window protocol metric axis unit x value".split()
SCHEMA = {"Docking": ("system", {"kcal/mol","kJ/mol"}),
          "RMSD": ("time", {"nm","A"}), "RMSF": ("residue", {"nm","A"}),
          **{key: ("system", {"nm","A"}) for key in ("Mean RMSD","Mean Rg","Mean Cu distance")}}
STATUS = {"historical summary","exploratory","published summary","user data","synthetic"}


def parse(raw):
    if len(raw)>12_000_000 or b"\0" in raw:
        raise ValueError("ورودی متنی CSV تا ۱۲ مگابایت مجاز است.")
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), strict=True)
    if reader.fieldnames != FIELDS:
        raise ValueError("ستون‌ها باید مطابق الگوی CSV باشند.")
    rows = []
    last = -math.inf
    labels = set()
    for i, row in enumerate(reader, 2):
        if None in row or not all(v and v.strip() and len(v)<=500 for v in row.values()):
            raise ValueError(f"ستون ناقص یا بلند در سطر {i}")
        row = {k:v.strip() for k,v in row.items()}
        if not rows:
            meta = {k:row[k] for k in FIELDS[:-2]}
            if meta["metric"] not in SCHEMA or meta["status"] not in STATUS:
                raise ValueError("نوع شاخص یا وضعیت منبع نامعتبر است.")
            axis, units = SCHEMA[meta["metric"]]
            allowed = {"time (ps)","time (ns)"} if axis=="time" else {axis}
            if meta["axis"] not in allowed or meta["unit"] not in units:
                raise ValueError("محور یا واحد با شاخص همخوان نیست.")
            if axis!="system" and (meta["status"] not in {"user data","synthetic"} or
                    any(meta[k].lower() in {"unknown","na","n/a","-"} for k in
                        ["forcefield","reference","atoms","window","protocol"])):
                raise ValueError("برای پروفایل، دادهٔ عددی و تعریف کامل تحلیل لازم است.")
        if any(row[k]!=v for k,v in meta.items()):
            raise ValueError(f"تغییر پروتکل یا سری در سطر {i}")
        y = float(row["value"])
        if not math.isfinite(y) or (meta["metric"]!="Docking" and y<0):
            raise ValueError(f"مقدار نامعتبر در سطر {i}")
        if axis=="system":
            if row["x"] in labels or len(labels)>=100 or len(row["x"])>80:
                raise ValueError("شناسهٔ سیستم باید یکتا باشد. حداکثر ۱۰۰ سیستم در هر شکل.")
            labels.add(row["x"])
        else:
            x = float(row["x"])
            if not math.isfinite(x) or x<=last or (axis=="residue" and not x.is_integer()) or (axis=="time" and x<0):
                raise ValueError("محور باید صعودی و شمارهٔ جایگاه صحیح باشد.")
            last=x
        rows.append(row)
    if not rows or (axis!="system" and len(rows)<2):
        raise ValueError("تعداد داده‌ها کافی نیست.")
    return rows, meta


def package(raw):
    rows, meta = parse(raw)
    settings = dict(meta, sha256=hashlib.sha256(raw).hexdigest(),
                    python=platform.python_version(), matplotlib=matplotlib.__version__)
    png = plot_series.draw(rows, settings)
    blob = io.BytesIO()
    with zipfile.ZipFile(blob,"w",zipfile.ZIP_DEFLATED) as z:
        z.writestr("data.csv",raw)
        z.writestr("figure.png",png)
        z.writestr("settings.json",json.dumps(settings,ensure_ascii=False,indent=2))
        z.writestr("plot.py",Path(plot_series.__file__).read_bytes())
        z.writestr("requirements.txt","matplotlib=="+matplotlib.__version__+"\n")
        z.writestr("README.txt","Install requirements.txt and run python plot.py. See settings.json for provenance. No trajectory reconstruction or potency inference.")
    return png,blob.getvalue()


def record(project, raw):
    _, meta=parse(raw)
    asset=project.add_asset("series.csv",raw,"dataset",source_label=meta["source"])
    run=project.begin_run("evidence_plot",asset_ids=[asset["asset_id"]],parameters=meta)
    try:
        (project.output_directory(run)/"plot.zip").write_bytes(package(raw)[1])
        project.finish_run(run)
    except Exception as error:
        project.finish_run(run,status="failed",error=str(error))
        raise
    return run
