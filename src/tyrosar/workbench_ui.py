"""Project/roadmap UI added around the existing nine-tab explorer."""
from __future__ import annotations
from html import escape
import json
from pathlib import Path
import re
from urllib.parse import quote
import base64
import pandas as pd
import streamlit as st

from .chemistry import molecule_svg
from .project_store import ProjectStore, ProjectError, clone_project, execute_analysis, register_reference_inputs
from .workbench_parts import VIEWS, KIND_LABELS, STATUS_LABELS, fa, icon, svg_images, stylesheet, home_markup, roadmap_markup, assets_markup, runs_markup

FILTER_KEYS = ['species', 'target', 'assay', 'threshold', 'decision_substrate', 'query_smiles', 'reference_mode']


def active_project():
    path = st.session_state.get('workspace_project')
    if not path:
        return None
    project = ProjectStore(path)
    project.read()
    return project


def activate_project(project):
    data = project.read()
    if any(row['status'] != 'verified' for row in project.verify_assets()):
        raise ProjectError('بعضی فایل‌های پروژه حذف یا تغییر کرده‌اند؛ ابتدا نسخهٔ اصلی فایل‌ها را بازیابی کنید.')
    output = project.verified_output()
    st.session_state['workspace_project'] = str(project.root)
    st.query_params['project'] = str(project.root)
    for key in FILTER_KEYS + ['chosen_pair', 'neighbor', 'query_standardized', 'active_output']:
        st.session_state.pop(key, None)
    for key, value in data.get('view_settings', {}).items():
        if key in FILTER_KEYS and isinstance(value, (str, int, float, bool)):
            st.session_state[key] = value
    if output and not data.get('view_settings', {}).get('reference_mode', False):
        st.session_state['active_output'] = str(output)
    st.session_state.pop('workspace_notes', None)
    st.session_state.pop('workspace_zip_project', None)


def settings_snapshot():
    settings = {key: st.session_state[key] for key in FILTER_KEYS if key in st.session_state and isinstance(st.session_state[key], (str, int, float, bool))}
    settings['reference_mode'] = not bool(st.session_state.get('active_output'))
    return settings


def apply_styles():
    nav_masks = ''
    for i, name in enumerate(['grid','folder','molecule','roadmap','database','clock','database','molecule'], 1):
        encoded = base64.b64encode(icon(name, 19).encode()).decode()
        nav_masks += f'[data-testid="stSidebar"] [data-testid="stRadioGroup"]>div:nth-child({i}) label::before{{mask-image:url(data:image/svg+xml;base64,{encoded});-webkit-mask-image:url(data:image/svg+xml;base64,{encoded});}}'
    st.html('<style>' + stylesheet() + nav_masks + '''
html,body,button,input,textarea,select{font-family:TyroNoto,Tahoma,sans-serif}
.stApp{background:#f4f6f8;color:#172e3c}.stMainBlockContainer{max-width:1390px;padding-top:4.5rem;padding-left:2.5rem;padding-right:2.5rem}
[data-testid="stToolbar"]{display:none}[data-testid="stHeader"]{background:transparent}
[data-testid="stAppViewContainer"]{direction:rtl}[data-testid="stSidebar"]{background:#142b38;color:#d9e7ea;border-left:1px solid #244150;direction:rtl}
[data-testid="stSidebarHeader"]{height:28px!important;min-height:28px!important;padding-top:0!important;padding-bottom:0!important}
[data-testid="stSidebarUserContent"]{padding-top:0!important}
[data-testid="stSidebar"] [data-testid="stMarkdownContainer"]{color:#d7e6ea;text-align:right;direction:rtl}
[data-testid="stSidebar"] [data-testid="stCaptionContainer"]{color:#92aab5!important;font-size:10px}
[data-testid="stSidebar"] [data-testid="stRadioOption"]{padding:10px 13px;border-radius:9px;margin:2px 0;color:#a8bec8;line-height:2;font-size:12px;width:100%;gap:12px;box-sizing:border-box}
[data-testid="stSidebar"] [data-testid="stRadioOption"]:has(input:checked){background:#234735;color:#bce5d2}
[data-testid="stSidebar"] [data-testid="stRadioOption"]>div>div:first-child{display:none}
[data-testid="stSidebar"] [data-testid="stRadioOption"]::before{content:'';display:block;width:19px;height:19px;flex-shrink:0;background:currentColor;mask-size:contain;-webkit-mask-size:contain;mask-repeat:no-repeat;-webkit-mask-repeat:no-repeat}
[data-testid="stSidebar"] [data-testid="stRadioOption"]>div{flex:1}
[data-testid="stSidebar"] [data-testid="stRadioGroup"]{width:100%;align-items:stretch}
[data-testid="stSidebar"] [data-testid="stRadioGroup"]>div{width:100%;align-self:stretch}
[data-testid="stSidebar"] [data-testid="stRadioOption"]{display:flex!important;width:100%!important}
[data-testid="stSidebar"] [data-testid="stRadio"] p{font-size:11px}
[data-testid="stSidebar"] [data-testid="stBaseButton-secondary"]{background:#203d4b;color:#d2e6e9;border-color:#345564}
[data-testid="stSidebar"] [data-testid="stCode"]{direction:ltr;background:#102633;font-size:9px}
h1,h2,h3,p,[data-testid="stMarkdownContainer"]{direction:rtl;text-align:right}.stButton button,.stDownloadButton button{font-family:TyroNoto,Tahoma,sans-serif;border-radius:9px;font-size:11px}
button[kind="primary"]{background:#13877e!important;border-color:#13877e!important}input,textarea{font-family:TyroNoto,Tahoma,sans-serif!important;font-size:12px!important}
[data-testid="stMetric"]{background:white;border:1px solid #e4e9ec;border-radius:12px;padding:15px}
[data-testid="stTabs"]{background:white;border:1px solid #e4e9ec;border-radius:13px;padding:14px}
[data-testid="stTabs"] button p{font-size:10px}code,pre{direction:ltr;text-align:left}.mol-panel{background:white;border:1px solid #e4e9ec;border-radius:12px;padding:15px;text-align:center}.mol-panel svg{max-width:100%;height:280px}.app-subtitle{color:#788a94}
@media(max-width:750px){.stMainBlockContainer{padding:1.2rem}}
@media(min-width:900px){[data-testid="stSidebar"]{width:242px!important;min-width:242px!important;max-width:242px!important}}
</style>''')


def render_sidebar(root):
    selected_project = st.query_params.get('project')
    if selected_project and selected_project != st.session_state.get('workspace_project'):
        try:
            activate_project(ProjectStore(selected_project))
        except (ProjectError, OSError) as error:
            st.error(str(error))
    request = st.query_params.get('workspace')
    if request in VIEWS and request != st.session_state.get('_workspace_applied_query'):
        st.session_state['workspace_view'] = request
        st.session_state['_workspace_applied_query'] = request
    with st.sidebar:
        st.html(svg_images(f'<div style="font-family:Arial,sans-serif;font-size:27px;font-weight:600;letter-spacing:1px;display:flex;align-items:center;gap:12px;direction:ltr;color:#e3f0ee;padding:8px 0 3px">{icon("molecule",31)} Tyro<span style="color:#83bda9;margin-left:-10px">SAR</span></div>', color='#c8e5d8'))
        st.caption('فضای پژوهش ساختار–فعالیت')
        st.markdown('')
        view = st.radio('مسیر پژوهش', list(VIEWS), format_func=VIEWS.get, key='workspace_view', label_visibility='collapsed')
        if request != view:
            st.query_params['workspace'] = view
            st.session_state['_workspace_applied_query'] = view
        st.divider()
        try:
            project = active_project()
            if project:
                data = project.read()
                st.caption('پروژهٔ باز')
                st.markdown('**' + data['name'].replace('*', '') + '**')
                st.caption(f'{fa(len(data["assets"]))} فایل · {fa(len(data["runs"]))} اجرا')
                if st.button('ذخیرهٔ نمای فعلی', key='workspace_save_view', use_container_width=True):
                    project.save_details(view_settings=settings_snapshot())
                    st.success('نمای پروژه ذخیره شد.')
                with st.expander('محل پروژه'):
                    st.code(str(project.manifest_path), language=None)
                if st.button('بستن پروژه', key='workspace_close', use_container_width=True):
                    st.session_state.pop('workspace_project', None)
                    if 'project' in st.query_params:
                        del st.query_params['project']
                    st.session_state.pop('active_output', None)
                    for key in FILTER_KEYS + ['chosen_pair', 'neighbor', 'query_standardized']:
                        st.session_state.pop(key, None)
                    st.rerun()
            else:
                st.caption('هنوز پروژه‌ای باز نشده است.')
                st.caption('از بخش پروژه‌ها شروع کنید و در بانک داده یک فایل را بررسی کنید.')
        except ProjectError as error:
            st.error(str(error))
        st.divider()
        st.caption('نسخهٔ پژوهشی ۰٫۱۰٫۰ · اجرای محلی')
    return view


def live_html(markup):
    """Keep the chosen local project across same-tab navigation/reloads."""
    path = st.session_state.get('workspace_project')
    if path:
        encoded = quote(path, safe='')
        markup = re.sub(r'href="\?workspace=([a-z]+)"', lambda m: f'href="?workspace={m[1]}&amp;project={encoded}"', markup)
    st.html(svg_images(markup))


def _show_home(root):
    project = active_project()
    data = project.read() if project else None
    if project:
        output = project.verified_output()
        summary = json.loads((output / 'summary.json').read_text()) if output else {}
    else:
        reference = root / 'results/pilot_v1/summary.json'
        summary = json.loads(reference.read_text()) if reference.exists() else {}
    live_html(home_markup(data, summary, molecule_svg('O=c1cc(CO)occ1O', size=(190, 140)), reference=not project and bool(summary)))


def _show_projects(root):
    st.html('<div class="ws-page"><div class="ws-kicker">فضای کار محلی</div><h1>یک پروژه، همهٔ مسیر پژوهش</h1><p class="ws-muted" style="margin:8px 0 22px">محل فایل‌ها را خودت انتخاب کن. ورودی، تنظیمات و خروجی هر اجرا کنار هم باقی می‌مانند.</p></div>')
    project = active_project()
    if project:
        data = project.read()
        st.success(f'پروژهٔ باز: {data["name"]}')
        with st.form('workspace_details_form'):
            notes = st.text_area('یادداشت پروژه', value=data.get('notes', ''), key='workspace_notes', height=120)
            if st.form_submit_button('ذخیرهٔ پروژه', key='workspace_save_project', type='primary'):
                project.save_details(notes=notes, view_settings=settings_snapshot())
                st.success('پروژه و تنظیمات ذخیره شدند.')
        c1, c2 = st.columns(2)
        with c1:
            if st.button('آماده‌کردن خروجی پروژه', key='workspace_prepare_export'):
                st.session_state['workspace_zip'] = project.export_zip()
                st.session_state['workspace_zip_project'] = (str(project.root), project.read()['revision'])
            if st.session_state.get('workspace_zip_project') == (str(project.root), project.read()['revision']):
                st.download_button('دریافت پروژهٔ کامل', st.session_state['workspace_zip'], file_name=project.root.name + '.zip', mime='application/zip', key='workspace_export_download')
        with c2:
            if (root/'data/raw/tyrosinase_assay_records.csv').exists() and st.button('افزودن دادهٔ مرجع همراه', key='workspace_register_reference'):
                register_reference_inputs(project, root)
                st.success('چهار فایل مرجع ثبت شدند.')
        with st.expander('اجرای تحلیل روی دادهٔ ثبت‌شده'):
            _analysis_controls(project)
    left, right = st.columns(2)
    with left:
        with st.form('workspace_create_form'):
            st.subheader('پروژهٔ جدید')
            title = st.text_input('نام پروژه', value='مطالعهٔ تیروزیناز', key='workspace_new_name')
            parent = st.text_input('پوشهٔ نگهداری پروژه‌ها', value=str(Path.home() / 'TyroSAR Projects'), key='workspace_parent')
            description = st.text_area('هدف کوتاه پژوهش', value='بررسی شواهد مهارکننده‌های تیروزیناز با حفظ گونه و زمینهٔ سنجش.', key='workspace_new_description')
            if st.form_submit_button('ساخت پروژه', key='workspace_create', type='primary'):
                created = ProjectStore.create(parent, title, description=description)
                activate_project(created)
                st.rerun()
        if (root/'examples/tyrosinase_project/project.tyrosar.json').exists() and st.button('ساخت پروژهٔ نمونه در محل انتخابی', key='workspace_copy_sample'):
            sample = root / 'examples/tyrosinase_project'
            if not (sample / 'project.tyrosar.json').exists():
                raise ProjectError('پروژهٔ نمونه در این نصب موجود نیست؛ فایل‌های مرجع را به پروژهٔ تازه اضافه کنید.')
            target = clone_project(sample, st.session_state['workspace_parent'])
            activate_project(target)
            st.rerun()
    with right:
        with st.form('workspace_open_form'):
            st.subheader('بازکردن پروژه')
            selected = st.text_input('مسیر پوشه یا فایل پروژه', placeholder='D:/Research/My Project/project.tyrosar.json', key='workspace_open_path')
            st.caption('برای پروژهٔ ZIP، ابتدا کل پوشه را استخراج کن و سپس فایل project.tyrosar.json را باز کن.')
            if st.form_submit_button('بازکردن پروژه', key='workspace_open'):
                opened = ProjectStore(selected)
                opened.read()
                activate_project(opened)
                st.rerun()
        if (root/'examples/tyrosinase_project/project.tyrosar.json').exists():
            st.info('در نمونهٔ همراه، تحلیل مرجع با همان هستهٔ قبلی بازاجرا شده است. کپی‌کردن نمونه، اجرای علمی تازه روی کامپیوتر شما محسوب نمی‌شود.')


def _analysis_controls(project):
    data = project.read()
    choices = {kind: [a for a in data['assets'] if a['kind'] == kind] for kind in ['dataset', 'configuration', 'provenance', 'references']}
    if not choices['dataset'] or not choices['configuration']:
        st.caption('ابتدا فایل داده و تنظیمات را ثبت کن یا دادهٔ مرجع همراه را اضافه کن.')
        return
    selected = {}
    for kind in choices:
        options = [a['asset_id'] for a in choices[kind]]
        names = {a['asset_id']: a['name'] for a in choices[kind]}
        if kind in {'provenance', 'references'}:
            options = [''] + options
        selected[kind] = st.selectbox(KIND_LABELS[kind], options, format_func=lambda value, lookup=names: lookup.get(value, 'بدون فایل اختیاری'), key='workspace_analyze_' + kind)
    st.caption('این اجرا، تحلیل ساختار–فعالیت موجود است؛ مدل تازه‌ای آموزش نمی‌دهد.')
    if st.button('اجرای تحلیل در پروژه', key='workspace_analyze', type='primary'):
        with st.spinner('ثبت ورودی‌ها و استخراج شواهد…'):
            output = execute_analysis(project, selected['dataset'], selected['configuration'], provenance_id=selected['provenance'] or None, references_id=selected['references'] or None)
        st.session_state['active_output'] = str(output)
        st.success('تحلیل کامل شد و در تاریخچهٔ پروژه ثبت شد. از کاوشگر، نتیجه را باز کن.')


def _show_assets():
    project = active_project()
    if not project:
        st.info('ابتدا یک پروژه بساز یا باز کن.')
        return
    data = project.read()
    live_html(assets_markup(data))
    checks = project.verify_assets()
    broken = [r for r in checks if r['status'] != 'verified']
    if broken:
        st.error('بعضی فایل‌های پروژه حذف یا تغییر کرده‌اند؛ نسخهٔ اصلی را از خروجی پروژه بازیابی کنید.')
        st.dataframe(pd.DataFrame(broken), hide_index=True)
    else:
        st.caption('محتوای همهٔ فایل‌های ثبت‌شده با شناسهٔ ذخیره‌شده برابر است.')
    with st.form('workspace_import_form'):
        st.subheader('ثبت فایل در پروژه')
        kind = st.selectbox('نوع فایل', list(KIND_LABELS), format_func=KIND_LABELS.get, key='workspace_import_kind')
        upload = st.file_uploader('فایل', key='workspace_import_file')
        st.caption('فایل مدل در این گام فقط نگهداری می‌شود؛ امتیازدهی و آموزش جدید مربوط به گام ۶ است.')
        if st.form_submit_button('ثبت فایل', key='workspace_import'):
            if upload is None:
                st.warning('یک فایل انتخاب کن.')
            else:
                project.add_asset(upload.name, upload.getvalue(), kind)
                st.rerun()


def _show_runs():
    project = active_project()
    if not project:
        st.info('ابتدا یک پروژه بساز یا باز کن.')
        return
    data = project.read()
    live_html(runs_markup(data))
    for run in reversed(data['runs']):
        with st.expander('اجرای ' + run['run_id'][-8:] + ' · ' + STATUS_LABELS[run['status']]):
            origin = run.get('parameters', {}).get('execution_origin')
            if origin == 'packaged_reference_replay':
                st.caption('بازاجرای مرجعِ همراه بسته؛ روی محیط آماده‌سازی Linux اجرا شده است.')
            st.caption('شروع: ' + run['started_utc'] + ' · UTC')
            st.json({'inputs': run['input_assets'], 'parameters': run['parameters'], 'outputs': run['outputs']})
            if run['error']:
                st.error(run['error'])
            if run['status'] == 'running' and st.button('ثبت توقف این اجرا', key='workspace_interrupt_' + run['run_id']):
                project.finish_run(run['run_id'], status='interrupted', error='Stopped by user; no completed result claimed.')
                st.rerun()
    st.download_button('دریافت مشخصات و تاریخچهٔ پروژه', project.manifest_path.read_bytes(), file_name='project.tyrosar.json', mime='application/json', key='workspace_manifest_download')


def render_page(root, view):
    try:
        if view == 'overview':
            _show_home(root)
        elif view == 'projects':
            _show_projects(root)
        elif view == 'evaluation':
            from .evaluation_ui import show_evaluation
            show_evaluation(root)
        elif view == 'reference':
            from .reference_ui import show_reference
            show_reference(root)
        elif view == 'evidence':
            from .evidence_ui import show_evidence
            show_evidence(active_project(), root)
        elif view == 'models':
            from .model_ui import show_models
            show_models(active_project(), root)
        elif view == 'bank':
            from .bank_ui import show_bank
            show_bank(active_project(), root)
        elif view == 'roadmap':
            live_html(roadmap_markup())
        elif view == 'assets':
            _show_assets()
        elif view == 'runs':
            _show_runs()
    except (ProjectError, OSError, ValueError, RuntimeError) as error:
        st.error(str(error))


def analyze_uploaded_file(root, upload, provenance_upload=None):
    project = active_project()
    if not project:
        raise ProjectError('برای نگهداری این تحلیل، ابتدا از بخش پروژه‌ها یک پروژه بساز یا باز کن.')
    data = pd.read_csv(upload)
    if len(data) > 20000 or ('SMILES' in data and data.SMILES.nunique() > 5000):
        raise ProjectError('این نسخه تا ۲۰هزار ردیف و ۵هزار ساختار را در هر اجرا می‌پذیرد.')
    source = project.add_asset(upload.name, upload.getvalue(), 'dataset')
    provenance = project.add_asset(provenance_upload.name, provenance_upload.getvalue(), 'provenance') if provenance_upload else None
    configuration = project.add_asset('pilot_v1.yaml', (root / 'configs/pilot_v1.yaml').read_bytes(), 'configuration', source_label='bundled_scientific_policy')
    return execute_analysis(project, source['asset_id'], configuration['asset_id'], provenance_id=provenance['asset_id'] if provenance else None)
