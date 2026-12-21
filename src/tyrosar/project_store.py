"""Portable local project storage. Scientific analysis remains in analysis.py."""
from __future__ import annotations

from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import tempfile
import uuid
import zipfile

MANIFEST = 'project.tyrosar.json'
ASSET_KINDS = {'dataset', 'provenance', 'configuration', 'references', 'model', 'document'}
TERMINAL = {'completed', 'failed', 'interrupted'}


class ProjectError(ValueError):
    pass


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def sha256_file(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def safe_filename(name):
    name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', '_', str(name)).strip(' .')[:100]
    if not name:
        name = 'asset'
    if name.split('.')[0].upper() in {'CON', 'PRN', 'AUX', 'NUL', *(f'COM{i}' for i in range(1, 10)), *(f'LPT{i}' for i in range(1, 10))}:
        name = '_' + name
    return name


class ProjectStore:
    def __init__(self, path):
        selected = Path(path).expanduser()
        self.root = (selected.parent if selected.name == MANIFEST else selected).resolve()
        self.manifest_path = self.root / MANIFEST

    @classmethod
    def create(cls, parent, name, *, description='', species='Agaricus bisporus'):
        name = str(name).strip()
        if not name or len(name) > 160:
            raise ProjectError('نام پروژه باید بین ۱ تا ۱۶۰ نویسه باشد.')
        parent = Path(parent).expanduser().resolve()
        parent.mkdir(parents=True, exist_ok=True)
        identifier = uuid.uuid4().hex
        root = parent / (safe_filename(name)[:65] + '_' + identifier[:8])
        root.mkdir(exist_ok=False)
        project = cls(root)
        for directory in ['inputs', 'models', 'configs', 'runs', 'exports']:
            (root / directory).mkdir()
        stamp = utc_now()
        data = dict(schema_version=1, project_id=identifier, name=name,
                    description=str(description), primary_species=str(species),
                    created_utc=stamp, updated_utc=stamp, revision=0,
                    app_version_created='0.10.0', assets=[], runs=[],
                    view_settings={}, notes='', active_output='',
                    events=[dict(type='project_created', utc=stamp)])
        project._write(data)
        return project

    def relative_path(self, relative):
        relative = str(relative)
        posix = PurePosixPath(relative)
        if not relative or '\\' in relative or ':' in relative or posix.is_absolute() or '..' in posix.parts:
            raise ProjectError('مسیر ثبت‌شده باید داخل پوشهٔ پروژه باشد.')
        result = (self.root / Path(*posix.parts)).resolve()
        if not result.is_relative_to(self.root):
            raise ProjectError('مسیر یا پیوند فایل از پوشهٔ پروژه خارج می‌شود.')
        return result

    def read(self):
        try:
            if self.manifest_path.stat().st_size > 20 * 1024 * 1024:
                raise ProjectError('فایل مشخصات پروژه بیش از اندازه بزرگ است.')
            data = json.loads(self.manifest_path.read_text(encoding='utf-8'))
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            raise ProjectError('مشخصات پروژه خوانده نشد؛ پوشه یا فایل project.tyrosar.json را انتخاب کنید.') from error
        if not isinstance(data, dict) or data.get('schema_version') != 1 or not data.get('project_id'):
            raise ProjectError('قالب پروژه پشتیبانی نمی‌شود.')
        if not isinstance(data.get('assets'), list) or not isinstance(data.get('runs'), list):
            raise ProjectError('فهرست فایل‌ها یا اجراهای پروژه معتبر نیست.')
        ids = set()
        for asset in data['assets']:
            if not isinstance(asset, dict) or asset.get('kind') not in ASSET_KINDS or not asset.get('asset_id') or asset['asset_id'] in ids:
                raise ProjectError('شناسه یا نوع فایل ثبت‌شده معتبر نیست.')
            ids.add(asset['asset_id'])
            self.relative_path(asset.get('path', ''))
            if not re.fullmatch(r'[0-9a-f]{64}', str(asset.get('sha256', ''))):
                raise ProjectError('هش فایل پروژه معتبر نیست.')
        for run in data['runs']:
            if run.get('status') not in {'running', *TERMINAL}:
                raise ProjectError('وضعیت اجرا معتبر نیست.')
            self.relative_path(run.get('directory', ''))
            for output in run.get('outputs', []):
                self.relative_path(output.get('path', ''))
        if data.get('active_output'):
            self.relative_path(data['active_output'])
        return data

    def _write(self, data):
        payload = json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + '\n'
        target = None
        try:
            with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=self.root, prefix='.tyrosar-', suffix='.tmp', delete=False) as handle:
                target = Path(handle.name)
                handle.write(payload)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(target, self.manifest_path)
        finally:
            if target and target.exists():
                target.unlink()

    @contextmanager
    def _locked(self):
        path = self.root / '.tyrosar.lock'
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
        except FileExistsError as error:
            raise ProjectError('پروژه در حال ذخیره‌شدن است؛ دوباره تلاش کنید. اگر برنامه قبلی ناگهانی بسته شده، پس از اطمینان از بسته‌بودن آن فایل قفل را بردارید.') from error
        try:
            os.write(fd, str(os.getpid()).encode())
            os.close(fd)
            yield
        finally:
            path.unlink(missing_ok=True)

    def _update(self, change, event):
        with self._locked():
            data = self.read()
            change(data)
            stamp = utc_now()
            data['revision'] = int(data.get('revision', 0)) + 1
            data['updated_utc'] = stamp
            data.setdefault('events', []).append(dict(type=event, utc=stamp))
            self._write(data)
        return data

    def save_details(self, *, notes=None, description=None, view_settings=None):
        def update(data):
            if notes is not None:
                data['notes'] = str(notes)
            if description is not None:
                data['description'] = str(description)
            if view_settings is not None:
                allowed = {'species', 'target', 'assay', 'threshold', 'decision_substrate', 'query_smiles', 'reference_mode'}
                data['view_settings'] = {k: v for k, v in view_settings.items() if k in allowed and isinstance(v, (str, int, float, bool))}
        return self._update(update, 'project_saved')

    def add_asset(self, name, content, kind, *, source_label='user', max_bytes=25 * 1024 * 1024):
        if kind not in ASSET_KINDS:
            raise ProjectError('نوع فایل پشتیبانی نمی‌شود.')
        if not isinstance(content, bytes) or len(content) > max_bytes:
            raise ProjectError('هر فایل باید حداکثر ۲۵ مگابایت باشد.')
        digest = hashlib.sha256(content).hexdigest()
        with self._locked():
            data = self.read()
            for asset in data['assets']:
                if asset['kind'] == kind and asset['sha256'] == digest:
                    self.asset_path(asset['asset_id'])
                    return asset
            identifier = 'asset_' + uuid.uuid4().hex[:16]
            directory = 'models' if kind == 'model' else 'configs' if kind in {'configuration', 'references'} else 'inputs'
            relative = f'{directory}/{identifier}_{safe_filename(name)}'
            path = self.relative_path(relative)
            path.write_bytes(content)
            asset = dict(asset_id=identifier, name=safe_filename(name), kind=kind,
                         path=relative, bytes=len(content), sha256=digest,
                         imported_utc=utc_now(), source_label=str(source_label),
                         execution_status='registered_only' if kind == 'model' else 'available')
            data['assets'].append(asset)
            data['revision'] += 1
            data['updated_utc'] = utc_now()
            data['events'].append(dict(type='asset_registered', asset_id=identifier, utc=data['updated_utc']))
            try:
                self._write(data)
            except BaseException:
                path.unlink(missing_ok=True)
                raise
            return asset

    def asset_path(self, asset_id):
        data = self.read()
        asset = next((r for r in data['assets'] if r['asset_id'] == asset_id), None)
        if not asset:
            raise ProjectError('فایل انتخاب‌شده در این پروژه ثبت نشده است.')
        path = self.relative_path(asset['path'])
        if not path.is_file() or sha256_file(path) != asset['sha256']:
            raise ProjectError('فایل ورودی حذف یا تغییر کرده است؛ پیش از اجرا نسخهٔ صحیح را دوباره ثبت کنید.')
        return path

    def verify_assets(self):
        result = []
        for asset in self.read()['assets']:
            try:
                self.asset_path(asset['asset_id'])
                status = 'verified'
            except ProjectError:
                status = 'missing_or_changed'
            result.append(dict(asset_id=asset['asset_id'], name=asset['name'], status=status))
        return result

    def begin_run(self, kind, *, asset_ids=(), parameters=None):
        asset_ids = list(asset_ids)
        data = self.read()
        selected = [next((r for r in data['assets'] if r['asset_id'] == aid), None) for aid in asset_ids]
        for aid in asset_ids:
            self.asset_path(aid)
        identifier = 'run_' + uuid.uuid4().hex[:16]
        directory = 'runs/' + identifier
        self.relative_path(directory).mkdir()
        run = dict(run_id=identifier, kind=str(kind), status='running', started_utc=utc_now(),
                   finished_utc=None, directory=directory, app_version='0.10.0',
                   input_assets=[dict(asset_id=r['asset_id'], sha256=r['sha256']) for r in selected],
                   parameters=parameters or {}, outputs=[], error='')
        self._update(lambda d: d['runs'].append(run), 'run_started')
        return identifier

    def output_directory(self, run_id):
        run = next((r for r in self.read()['runs'] if r['run_id'] == run_id), None)
        if not run:
            raise ProjectError('اجرای انتخاب‌شده پیدا نشد.')
        output = self.relative_path(run['directory'] + '/outputs')
        output.mkdir(exist_ok=True)
        return output

    def finish_run(self, run_id, *, status='completed', error='', activate=False):
        if status not in TERMINAL:
            raise ProjectError('وضعیت پایان اجرا معتبر نیست.')
        def update(data):
            run = next((r for r in data['runs'] if r['run_id'] == run_id), None)
            if not run or run['status'] != 'running':
                raise ProjectError('اجرای فعال برای پایان‌دادن پیدا نشد.')
            for asset in run['input_assets']:
                if status == 'completed':
                    self.asset_path(asset['asset_id'])
            output = self.relative_path(run['directory'] + '/outputs')
            files = sorted(p for p in output.rglob('*') if p.is_file()) if output.exists() else []
            outputs = []
            for path in files:
                self.relative_path(path.relative_to(self.root).as_posix())
                outputs.append(dict(path=path.relative_to(self.root).as_posix(), bytes=path.stat().st_size, sha256=sha256_file(path)))
            if status == 'completed' and not outputs:
                raise ProjectError('اجرای بدون خروجی را نمی‌توان کامل ثبت کرد.')
            if activate and (status != 'completed' or not (output / 'summary.json').is_file() or not (output / 'manifest.json').is_file()):
                raise ProjectError('خروجی کامل تحلیل برای فعال‌کردن موجود نیست.')
            run.update(status=status, finished_utc=utc_now(), outputs=outputs, error=str(error))
            if activate:
                data['active_output'] = output.relative_to(self.root).as_posix()
        return self._update(update, 'run_finished')

    def verified_output(self):
        """Return the active completed analysis only if every saved output is intact."""
        data = self.read()
        if not data.get('active_output'):
            return None
        active = self.relative_path(data['active_output'])
        run = next((r for r in data['runs'] if active == self.relative_path(r['directory'] + '/outputs') and r['status'] == 'completed'), None)
        if not run:
            raise ProjectError('خروجی فعال به یک اجرای کامل متصل نیست.')
        self._verify_run_files(run)
        return active

    def _verify_run_files(self, run):
        assets = {r['asset_id']: r for r in self.read()['assets']}
        for item in run['input_assets']:
            if item['asset_id'] not in assets or assets[item['asset_id']]['sha256'] != item['sha256']:
                raise ProjectError('نسخهٔ ورودی با ورودی ثبت‌شدهٔ اجرا برابر نیست.')
            self.asset_path(item['asset_id'])
        for item in run['outputs']:
            path = self.relative_path(item['path'])
            if not path.is_file() or sha256_file(path) != item['sha256']:
                raise ProjectError('خروجی ثبت‌شده حذف یا تغییر کرده است؛ نتیجهٔ سالم را بازیابی یا تحلیل را دوباره اجرا کنید.')

    def export_zip(self, max_bytes=180 * 1024 * 1024):
        with self._locked():
            data = self.read()
            for row in self.verify_assets():
                if row['status'] != 'verified':
                    raise ProjectError('پیش از خروجی‌گرفتن، فایل حذف‌شده یا تغییریافته را بازیابی کنید.')
            if data.get('active_output'):
                self.verified_output()
            paths = {MANIFEST, *(r['path'] for r in data['assets'])}
            for run in data['runs']:
                self._verify_run_files(run)
                paths.update(r['path'] for r in run.get('outputs', []))
            total = sum(self.relative_path(n).stat().st_size for n in paths)
            if total > max_bytes:
                raise ProjectError('پروژه برای خروجی ZIP در حافظه بزرگ است؛ پوشهٔ کامل پروژه را کپی کنید.')
            result = io.BytesIO()
            with zipfile.ZipFile(result, 'w', zipfile.ZIP_DEFLATED) as z:
                for name in sorted(paths):
                    z.write(self.relative_path(name), self.root.name + '/' + name)
            return result.getvalue()


def execute_analysis(project, dataset_id, config_id, *, provenance_id=None, references_id=None, execution_origin='local_execution'):
    """Run the existing scientific pipeline, preserving a project-owned run ledger."""
    from .analysis import run_analysis
    assets = [dataset_id, config_id] + ([provenance_id] if provenance_id else []) + ([references_id] if references_id else [])
    run_id = project.begin_run('assay_analysis', asset_ids=assets,
                               parameters=dict(pipeline='tyrosar.analysis.run_analysis', new_model_fit=False, execution_origin=execution_origin,
                                               dataset_id=dataset_id, configuration_id=config_id,
                                               provenance_id=provenance_id, references_id=references_id))
    output = project.output_directory(run_id)
    try:
        run_analysis(project.asset_path(dataset_id), project.asset_path(provenance_id) if provenance_id else None,
                     project.asset_path(references_id) if references_id else None, project.asset_path(config_id), output)
        project.finish_run(run_id, activate=True)
    except Exception as error:
        project.finish_run(run_id, status='failed', error=str(error))
        raise
    return output


def register_reference_inputs(project, app_root):
    root = Path(app_root)
    definitions = [('dataset', root / 'data/raw/tyrosinase_assay_records.csv'),
                   ('provenance', root / 'data/raw/tyrosinase_raw_provenance.csv'),
                   ('configuration', root / 'configs/pilot_v1.yaml'),
                   ('references', root / 'data/raw/chembl_document_refs_enriched.json')]
    return {kind: project.add_asset(path.name, path.read_bytes(), kind, source_label='bundled_revised_data_v3') for kind, path in definitions}


def clone_project(source, parent, *, name=None):
    """Copy a portable example; retain the origin of its historical run outputs."""
    source = source if isinstance(source, ProjectStore) else ProjectStore(source)
    payload = source.export_zip()
    data = source.read()
    target = ProjectStore.create(parent, name or data['name'], description=data['description'], species=data['primary_species'])
    new_identity = target.read()
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        for item in z.infolist():
            rel = PurePosixPath(item.filename).relative_to(source.root.name).as_posix()
            if rel == MANIFEST:
                continue
            path = target.relative_path(rel)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(z.read(item))
    data.update(project_id=new_identity['project_id'], name=name or data['name'],
                created_utc=new_identity['created_utc'], updated_utc=utc_now(), revision=0)
    data['events'].append(dict(type='project_copied', source_project_id=source.read()['project_id'], utc=utc_now()))
    target._write(data)
    return target
