# Attribution and separation of code, data and literature

Author-owned application code: MIT; see LICENSE.

ChEMBL-derived data and the combined derived data tables: retain CC BY-SA 3.0 attribution and upstream share-alike conditions as documented in data/raw/SOURCE_ATTRIBUTION.md. BindingDB-curated source material retains its own upstream attribution. This project does not relicense the original papers.

RDKit: https://github.com/rdkit/rdkit — upstream BSD license.

mmpdb: https://github.com/rdkit/mmpdb — retain upstream copyright, license and citation. The software is called as an installed dependency; upstream source is not bundled here.

Streamlit, pandas, NumPy, SciPy, NetworkX, Plotly, matplotlib, PyYAML and requests remain under their respective upstream licenses.

Input data is from the user's revised tyrosinase data-article package. Snapshot identity and derived table hashes are recorded in results/pilot_v1/manifest.json. Metadata fetched from the public ChEMBL API are cached with source URLs, retrieval timestamps and response hashes.

Reference tools and papers include SwissBioisostere, Matcher, SPARFlow and the 2021 tyrosinase activity-cliff study. Their availability precludes a claim that MMP extraction or activity-cliff analysis itself is new.
