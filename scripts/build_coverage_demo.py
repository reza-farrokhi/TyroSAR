"""Build a real-structure UI illustration; no new experimental activities are used."""
from pathlib import Path
from html import escape
import json,sys
import pandas as pd
import yaml
from rdkit import RDLogger
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'src'))
from tyrosar.decisions import DecisionPolicy,EvidenceDesigner,assess_panel,decision_html


def main():
    reference=json.loads((ROOT/'data/examples/coverage_panel_reference.json').read_text())
    evidence=pd.read_csv(ROOT/'results/pilot_v1/pair_evidence.csv').fillna('')
    activities=pd.read_csv(ROOT/'results/pilot_v1/activities.csv').fillna('')
    audit=json.loads((ROOT/'results/stage2/source_audit/source_table_checks.json').read_text())
    policy=DecisionPolicy(**yaml.safe_load((ROOT/'configs/decision_support_v0_3.yaml').read_text()))
    d=EvidenceDesigner(evidence,activities,reference['target_id'],reference['target_species'],
                       substrate=reference['substrate'],policy=policy,source_audit=audit)
    result=assess_panel(d,reference['parent_smiles'],pd.read_csv(ROOT/'data/examples/coverage_panel_example.csv'))
    result['manifest']['example_reference']=reference
    text=decision_html(result).decode()
    note='<p>این مثال برای نمایش تفاوت علت‌ها انتخاب شده است و ارزیابی تازهٔ عملکرد نیست. ساختارهای ورودی از مقالهٔ <a href="https://doi.org/'+escape(reference['publication_doi'],quote=True)+'">'+escape(reference['publication_doi'])+'</a> گرفته شده‌اند؛ مقادیر فعالیت آن مقاله وارد این مثال یا شواهد آموزش نشده‌اند. عددهای اثر در ادامه، فقط مشاهدات شواهد موجود نرم‌افزارند.</p>'
    text=text.replace('</h1>','</h1>'+note,1)
    (ROOT/'DEMO_Coverage_Explanations_FA.html').write_text(text)
    print(json.dumps(result['manifest']['diagnostics'],ensure_ascii=False,indent=2))


if __name__=='__main__':
    RDLogger.DisableLog('rdApp.warning');main()
