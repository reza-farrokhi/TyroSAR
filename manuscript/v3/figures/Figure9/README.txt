TyroSAR | جدول ۹ و شکل ۹
python -m pip install -r requirements.txt
python plot.py
The 74 final records are from Stage12, also archived in Paper13. data.csv contains experimental IC50 in micromolar, observed pIC50, DOI, stored predictions, nearest-training similarity and coverage flag. Mean is the weighted training reference. blind_id is a legacy identifier. Assessment was retrospective and non-blinded.
strict = tripeptides [18], primary descriptive group
substrate_pending = piperazines [20]
species_pending = series 6 [21]
triazole13_pending = series 13 [21]
coumarin_pending = coumarin derivatives [22]
The last four are exploratory. Each series is evaluated separately. No retraining. summary.csv contains the 20 model-series results. The figure plots absolute RF error minus absolute reference error, with vertical offsets for readability. Diamonds denote means.
