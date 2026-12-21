import io
import json
from pathlib import Path
import shutil
import zipfile

import pytest
from streamlit.testing.v1 import AppTest
from tyrosar.project_store import ProjectStore, ProjectError, clone_project, execute_analysis

ROOT = Path(__file__).resolve().parents[1]


def test_unicode_project_reopens_with_inputs_notes_and_view(tmp_path):
    project = ProjectStore.create(tmp_path / 'پژوهش من', 'آزمون تیروزیناز')
    asset = project.add_asset('نمونه داده.csv', b'SMILES,IC50_nM\nCCO,100\n', 'dataset')
    project.save_details(notes='یادداشتِ ماندگار', view_settings={'species': 'Agaricus bisporus', 'threshold': 1.5, 'query_smiles': 'CCO'})
    reopened = ProjectStore(project.manifest_path)
    assert reopened.asset_path(asset['asset_id']).read_bytes() == b'SMILES,IC50_nM\nCCO,100\n'
    data = reopened.read()
    assert data['notes'] == 'یادداشتِ ماندگار'
    assert data['view_settings']['threshold'] == 1.5
    assert reopened.verify_assets()[0]['status'] == 'verified'


def test_identical_asset_import_reuses_reference(tmp_path):
    p = ProjectStore.create(tmp_path, 'same')
    first = p.add_asset('one.csv', b'a,b\n1,2', 'dataset')
    second = p.add_asset('another.csv', b'a,b\n1,2', 'dataset')
    assert first['asset_id'] == second['asset_id']
    assert len(p.read()['assets']) == 1


def fixture_completed_run(p):
    asset = p.add_asset('fixture.json', b'{"fixture":true}', 'configuration')
    rid = p.begin_run('storage_fixture', asset_ids=[asset['asset_id']], parameters={'not_scientific_data': True})
    output = p.output_directory(rid)
    (output / 'summary.json').write_text('{"fixture":true}')
    (output / 'manifest.json').write_text('{"fixture":true}')
    p.finish_run(rid, activate=True)
    return rid


def test_completed_run_survives_move_and_zip_export(tmp_path):
    p = ProjectStore.create(tmp_path / 'original', 'portable')
    rid = fixture_completed_run(p)
    p.save_details(notes='portable notes', view_settings={'assay': 'same context'})
    archive = p.export_zip()
    new_parent = tmp_path / 'جای تازه با فاصله'
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        z.extractall(new_parent)
    moved = ProjectStore(new_parent / p.root.name)
    assert moved.read()['runs'][0]['run_id'] == rid
    assert moved.read()['notes'] == 'portable notes'
    assert moved.verified_output().parent.name == rid
    assert str(p.root) not in moved.manifest_path.read_text()


def test_changed_input_blocks_use_and_export(tmp_path):
    p = ProjectStore.create(tmp_path, 'changed')
    a = p.add_asset('input.csv', b'original', 'dataset')
    p.asset_path(a['asset_id']).write_bytes(b'changed')
    assert p.verify_assets()[0]['status'] == 'missing_or_changed'
    with pytest.raises(ProjectError):p.asset_path(a['asset_id'])
    with pytest.raises(ProjectError):p.export_zip()


def test_changed_result_is_not_silently_displayed(tmp_path):
    p = ProjectStore.create(tmp_path, 'changed output')
    fixture_completed_run(p)
    active = p.verified_output()
    (active / 'summary.json').write_text('{"changed":true}')
    with pytest.raises(ProjectError):p.verified_output()


def test_export_checks_inactive_historical_results_too(tmp_path):
    p = ProjectStore.create(tmp_path, 'history integrity')
    first = fixture_completed_run(p)
    old_output = p.output_directory(first)
    fixture_completed_run(p)
    (old_output / 'summary.json').write_text('{"changed":true}')
    assert p.verified_output().exists()
    with pytest.raises(ProjectError):p.export_zip()


def test_atomic_save_failure_preserves_previous_manifest(tmp_path, monkeypatch):
    p = ProjectStore.create(tmp_path, 'atomic')
    p.save_details(notes='previous')
    before = p.manifest_path.read_bytes()
    def fail(*args):raise OSError('simulated disk failure')
    monkeypatch.setattr('tyrosar.project_store.os.replace', fail)
    with pytest.raises(OSError):p.save_details(notes='not saved')
    assert p.manifest_path.read_bytes() == before
    assert p.read()['notes'] == 'previous'


def test_lock_prevents_overlapping_writes(tmp_path):
    p = ProjectStore.create(tmp_path, 'locked')
    with p._locked():
        with pytest.raises(ProjectError):ProjectStore(p.root).save_details(notes='collision')
    ProjectStore(p.root).save_details(notes='saved')
    assert p.read()['notes'] == 'saved'


@pytest.mark.parametrize('bad', ['../outside.csv', '/tmp/outside.csv', 'D:/outside.csv', 'inputs\\..\\outside.csv'])
def test_project_rejects_escaping_paths(tmp_path, bad):
    p = ProjectStore.create(tmp_path, 'paths')
    with pytest.raises(ProjectError):p.relative_path(bad)


def test_link_outside_project_is_rejected(tmp_path):
    p = ProjectStore.create(tmp_path, 'links')
    outside = tmp_path / 'outside.csv';outside.write_bytes(b'outside')
    link = p.root / 'inputs/link.csv'
    try:link.symlink_to(outside)
    except (OSError, NotImplementedError):pytest.skip('Symlink creation unavailable')
    with pytest.raises(ProjectError):p.relative_path('inputs/link.csv')


def test_model_file_is_registered_without_loading(tmp_path):
    p = ProjectStore.create(tmp_path, 'model metadata')
    a = p.add_asset('model.pkl', b'not a serialized model', 'model')
    assert a['execution_status'] == 'registered_only'
    assert p.asset_path(a['asset_id']).read_bytes() == b'not a serialized model'


def test_failed_analysis_records_failure_without_result(tmp_path, monkeypatch):
    p = ProjectStore.create(tmp_path, 'failure ledger')
    ds = p.add_asset('input.csv', b'a,b', 'dataset')
    cfg = p.add_asset('config.yaml', b'fixture: true', 'configuration')
    def fail(*args):raise RuntimeError('fixture failure')
    monkeypatch.setattr('tyrosar.analysis.run_analysis', fail)
    with pytest.raises(RuntimeError):execute_analysis(p, ds['asset_id'], cfg['asset_id'])
    run = ProjectStore(p.root).read()['runs'][0]
    assert run['status'] == 'failed' and run['error'] == 'fixture failure'
    assert p.verified_output() is None


def test_completed_run_cannot_be_relabelled(tmp_path):
    p = ProjectStore.create(tmp_path, 'immutable run')
    rid = fixture_completed_run(p)
    with pytest.raises(ProjectError):p.finish_run(rid, status='failed')
    assert p.read()['runs'][0]['status'] == 'completed'


def test_clone_gets_new_project_identity_but_preserves_history(tmp_path):
    p = ProjectStore.create(tmp_path / 'one', 'copy source')
    fixture_completed_run(p)
    cloned = clone_project(p, tmp_path / 'two')
    assert cloned.read()['project_id'] != p.read()['project_id']
    assert cloned.read()['runs'] == p.read()['runs']
    assert cloned.verified_output().exists()


def test_project_ui_saves_and_reopens_in_a_new_session(tmp_path):
    app = AppTest.from_file(str(ROOT / 'app.py'), default_timeout=90).run()
    assert not app.exception
    app.radio(key='workspace_view').set_value('projects').run()
    app.text_input(key='workspace_parent').set_value(str(tmp_path / 'فضای من'))
    app.text_input(key='workspace_new_name').set_value('آزمون رابط')
    app.button(key='workspace_create').click().run()
    assert not app.exception
    path = app.session_state['workspace_project']
    app.text_area(key='workspace_notes').set_value('ذخیره از رابط')
    app.button(key='workspace_save_project').click().run()
    assert ProjectStore(path).read()['notes'] == 'ذخیره از رابط'
    second = AppTest.from_file(str(ROOT / 'app.py'), default_timeout=90).run()
    second.radio(key='workspace_view').set_value('projects').run()
    second.text_input(key='workspace_open_path').set_value(str(Path(path) / 'project.tyrosar.json'))
    second.button(key='workspace_open').click().run()
    assert not second.exception
    assert second.text_area(key='workspace_notes').value == 'ذخیره از رابط'
    second.radio(key='workspace_view').set_value('explorer').run()
    assert not second.exception and len(second.tabs) == 9


def test_direct_navigation_reopens_project_in_a_fresh_session(tmp_path):
    project = ProjectStore.create(tmp_path, 'navigation with project')
    project.save_details(notes='survives navigation')
    app = AppTest.from_file(str(ROOT / 'app.py'), default_timeout=90)
    app.query_params['workspace'] = 'explorer'
    app.query_params['project'] = str(project.root)
    app.run()
    assert not app.exception and len(app.tabs) == 9
    assert app.session_state['workspace_project'] == str(project.root)
    assert ProjectStore(app.session_state['workspace_project']).read()['notes'] == 'survives navigation'
