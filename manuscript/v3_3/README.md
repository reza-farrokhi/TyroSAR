# TyroSAR manuscript 3.3

This directory adds the revised figure typography and a numerical cross-check. It uses the frozen inputs in the adjacent v3 directory. No raw assay exports, private model weights or trajectories are added. The bundled reviewer archive already contains the necessary plotting inputs and a licensed Noto fallback font, so skip prepare.py there.

Use Python 3.12 and install Noto Naskh Arabic Bold on the system or put NotoNaskhArabic-Bold.ttf in figures/fonts. B Mitra Bold is requested by the SVG artwork for Word. The scripts render TIFF fallbacks with Noto.

    python -m pip install -r figures/requirements.txt
    python prepare.py
    python audit.py
    python figures/workflow.py
    python figures/Figures4/plot.py
    python figures/Figures6/plot.py
    python figures/Figure8/plot.py
    python figures/Figure9/plot.py
    python figures/Figures10/plot.py
    python ../v3/review/intervals.py

The output for figures 10 and 11 corresponds to supplementary figures S1 and S2 from the historical paired run. Figures 2 and 3 are application captures. Audit.py checks frozen predictions, not model retraining. Full predictions from SMILES require the separate research weights. The original v3 analysis is unchanged.
