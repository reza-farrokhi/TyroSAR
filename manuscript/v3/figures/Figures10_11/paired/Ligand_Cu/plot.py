"""Standalone renderer for an exported TyroSAR series."""
from pathlib import Path
import csv
import json
from io import BytesIO
from matplotlib.figure import Figure
from matplotlib import rc_context


def draw(rows, config):
    with rc_context({"text.parse_math": False, "font.size": 10}):
        profile = config["axis"] != "system"
        fig = Figure(figsize=(8, 4.5 if profile else max(3, 1.8 + .32*len(rows))),
                     layout="constrained")
        ax = fig.subplots()
        y = [float(r["value"]) for r in rows]
        color = "#006c73" if profile else "#38538a"
        if profile:
            x = [float(r["x"]) for r in rows]
            ax.plot(x, y, color=color, lw=1.5)
            ax.set_xlabel(config["axis"])
            ax.set_ylabel(config["metric"]+" ("+config["unit"]+")")
        else:
            ax.barh([r["x"] for r in rows], y, color=color, height=.63)
            ax.invert_yaxis()
            ax.set_xlabel(config["metric"]+" ("+config["unit"]+")")
        if config["metric"].startswith("Mean "):
            fig.suptitle(config["atoms"]+" · "+config["window"], fontsize=10)
        ax.set_title(config["series"]+" · "+config["status"], loc="left", pad=14)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y" if profile else "x", color="#e1e7eb")
        out = BytesIO()
        fig.savefig(out, format="png", dpi=180)
        return out.getvalue()


if __name__ == "__main__":
    root = Path(__file__).parent
    with (root/"data.csv").open(encoding="utf-8-sig", newline="") as f:
        data = list(csv.DictReader(f))
    settings = json.loads((root/"settings.json").read_text(encoding="utf-8"))
    (root/"figure.png").write_bytes(draw(data, settings))
