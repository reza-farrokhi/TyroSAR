set -eu
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD/TyroSAR/src:${PYTHONPATH:-}"
(cd TyroSAR && python -m pytest -q tests/test_scientific_invariants.py tests/test_projects.py tests/test_coverage_note.py tests/test_qsar.py::test_serialized_prediction_matches_sklearn_on_new_inputs tests/test_qsar.py::test_leakage_rejected)
python -m pytest -q -s test_flow.py
python serialize.py
python recheck.py
