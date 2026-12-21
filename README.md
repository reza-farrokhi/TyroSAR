# TyroSAR Local Workbench 0.10.0

A local Persian-language workbench for assay-resolved structure–activity exploration. The data bank accepts CSV files, preserves original measurements, standardizes units, flags conflicts and duplicates, and compares source and structural overlap across datasets. Nine existing explorer tabs remain available.

[راهنمای اجرا](START_HERE_FA.md) · [بانک داده](docs/Stage5_FA.md)

Use Python 3.12 in a virtual environment. On Windows, extract the package first and run `run_windows.bat`. The current release was tested on Linux. For a manual installation run these commands from the application folder.

```bash
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
python -m streamlit run app.py
```

Open Projects, create a local workspace and select Data Bank. The source distribution supports personal CSV input and includes a clearly labelled synthetic example. The full research ZIP additionally contains the existing curated data, historical models, results, portal examples, source attribution and reference checks. Keep your own project directory outside the checkout.

Run `python -m pytest -q`. The reference test depends on the full research bundle. See [Stage 6](docs/Stage6_FA.md) for absolute pIC50 training, evaluation and classifier scores. Reference weights are in the full research bundle.

Author-owned code is covered by LICENSE. See THIRD_PARTY_NOTICES.md and src/tyrosar/ui_assets/NOTO_FONT_LICENSE.txt for upstream rights. Reference data in the research bundle have separate attribution in data/raw/SOURCE_ATTRIBUTION.md.


[داکینگ، دینامیک و دریافت کد رسم](docs/Stage7_FA.md) · [راهنمای مدل‌ها](docs/Stage6_FA.md)

[مطالعهٔ مرجع مقالهٔ دوم و بازتولید](docs/Stage8_FA.md)

[ارزیابی علمی و آزمون کاربردپذیری](docs/Stage9_FA.md)

[راهنمای بستهٔ ویندوز و آزمون محلی](docs/Stage10_FA.md)
