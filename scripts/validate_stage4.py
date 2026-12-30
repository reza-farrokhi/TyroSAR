"""Validate the bundled project and preserved scientific results without refitting."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import tempfile
import zipfile
import io

from tyrosar.project_store import ProjectStore

ROOT=Path(__file__).resolve().parents[1]
sample=ProjectStore(ROOT/'examples/tyrosinase_project')
data=sample.read();output=sample.verified_output()
assert len(data['assets'])==4 and len(data['runs'])==1
assert data['runs'][0]['status']=='completed'
assert data['runs'][0]['parameters']['new_model_fit'] is False
assert data['runs'][0]['parameters']['execution_origin']=='packaged_reference_replay'
original=json.loads((ROOT/'results/pilot_v1/manifest.json').read_text())['table_hashes']
fresh=json.loads((output/'manifest.json').read_text())['table_hashes']
assert len(original)==16 and original==fresh
for name,digest in fresh.items():
    candidate=output/name
    if not candidate.exists():candidate=output/(name+'.csv')
    assert candidate.exists(),name
    assert hashlib.sha256(candidate.read_bytes()).hexdigest()==digest,name
with tempfile.TemporaryDirectory(prefix='tyrosar_portability_') as folder:
    archive=sample.export_zip()
    root=Path(folder)/'مسیر تازه با فاصله'
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        assert z.testzip() is None
        for name in z.namelist():assert (root/name).resolve().is_relative_to(root.resolve())
        z.extractall(root)
    reopened=ProjectStore(root/sample.root.name)
    assert reopened.read()['project_id']==data['project_id']
    assert reopened.read()['view_settings']==data['view_settings']
    assert reopened.read()['notes']==data['notes']
    assert reopened.verified_output().is_relative_to(root)
    assert all(r['status']=='verified' for r in reopened.verify_assets())
checks=dict(status='pass',project_create_save_reopen_tested=True,project_zip_portability_verified=True,
            path_with_spaces_and_Persian_verified_on_Linux=True,registered_input_files=4,
            reference_csv_tables_byte_identical=16,reference_replay_only=True,new_model_fit=False,
            new_external_biological_validation=False,new_MD_or_docking=False,
            native_Windows_tested=False,independent_user_study_performed=False)
target=ROOT/'validation/stage4/project_portability.json'
target.parent.mkdir(exist_ok=True,parents=True);target.write_text(json.dumps(checks,indent=2)+'\n')
print(json.dumps(checks,indent=2))
