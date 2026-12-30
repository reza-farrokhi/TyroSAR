TyroSAR | جدول ۸ و شکل ۸
python -m pip install -r requirements.txt
python plot.py
test.csv contains the archived outer-test predictions and verified nearest-training Tanimoto scores. No model fitting or fingerprint generation is required. Publication and structure identifiers are anonymized. Folds 0–4 correspond to manuscript folds 1–5. pIC50 is the measured response. Mean is the weighted training mean. supported means max_similarity >= threshold for the corresponding fold.
results.csv gives publication-balanced MAE in each subset, the exploratory mean paired difference (supported minus unsupported, 30 shared publications), and descriptive Spearman correlations of similarity with absolute error over 527 observations. paired.csv contains the individual publication differences. Points are offset vertically for readability.
