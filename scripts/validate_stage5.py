"""Software regression against the seen Stage 4 pilot; not a new activity validation.

Usage: python scripts/validate_stage5.py /path/to/Article3_Stage4_External_Validation_Pilot_v1.zip
Reads structures and purged source evidence, never external ground-truth activity.
"""
from __future__ import annotations
import argparse,ast
from datetime import datetime,timezone
from hashlib import sha256
import json
from pathlib import Path
import sys,tempfile,zipfile
import pandas as pd
import yaml
from rdkit import RDLogger
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from tyrosar import __version__
from tyrosar.decisions import DecisionPolicy,EvidenceDesigner,assess_panel,choose_shortlist

STAGE4_SHA='64b4fafc4c5a7871cc2f9386d64280c59441986f0637bac8e9ce338da09f7ebb'


def signature(path):return sha256(Path(path).read_bytes()).hexdigest()


def find_node(tree,path):
    current=tree
    for name in path.split('.'):
        current=next(n for n in current.body if isinstance(n,(ast.ClassDef,ast.FunctionDef)) and n.name==name)
    return current


def code_checks(old_source,new_source):
    old,new=ast.parse(old_source),ast.parse(new_source)
    rows=[]
    for path in ['DecisionPolicy','query_fragments','prepare_decision_evidence','EvidenceDesigner._summarize','choose_shortlist']:
        same=ast.dump(find_node(old,path),include_attributes=False)==ast.dump(find_node(new,path),include_attributes=False)
        rows.append(dict(component=path,scientific_logic_ast_equal=same))
    for path in ['EvidenceDesigner.generate','assess_panel']:
        a,b=find_node(old,path),find_node(new,path)
        # New function adds a local explanatory-module import and wraps only its return.
        assert isinstance(b.body[-2],ast.ImportFrom) and b.body[-2].module=='decision_diagnostics'
        same=ast.dump(ast.Module(body=a.body[:-1],type_ignores=[]),include_attributes=False)==ast.dump(ast.Module(body=b.body[:-2],type_ignores=[]),include_attributes=False)
        rows.append(dict(component=path+' before description-only return',scientific_logic_ast_equal=same))
    return rows


def run(stage4_zip,output):
    if signature(stage4_zip)!=STAGE4_SHA:raise ValueError('This regression requires the exact archived Stage 4 release.')
    output.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='tyrosar_regression_') as folder:
        work=Path(folder)
        with zipfile.ZipFile(stage4_zip) as z:
            for name in z.namelist():
                if Path(name).is_absolute() or '..' in Path(name).parts:raise ValueError('Unsafe archive path')
                z.extract(name,work)
        stage4=work/'Article3_Stage4_External_Validation_Pilot_v1'
        old_zip=stage4/'software/Article3_Tyrosinase_SAR_Prototype_v0_3_0.zip'
        proto=json.loads((stage4/'protocol/frozen_protocol.json').read_text())
        assert signature(old_zip)==proto['software_zip_sha256']
        with zipfile.ZipFile(old_zip) as z:
            old_source=z.read('Article3_Tyrosinase_SAR_v0_3_0/src/tyrosar/decisions.py').decode()
        unchanged=code_checks(old_source,(ROOT/'src/tyrosar/decisions.py').read_text())
        assert all(r['scientific_logic_ast_equal'] for r in unchanged)
        policy_path=ROOT/'configs/decision_support_v0_3.yaml'
        assert signature(policy_path)==proto['decision_policy_sha256']
        policy=DecisionPolicy(**yaml.safe_load(policy_path.read_text()))
        prep=json.loads((stage4/'validation/preparation_manifest.json').read_text())
        for name in ['prediction_inputs.csv','purged_development_evidence.csv','purged_development_activities.csv']:
            assert signature(stage4/'data'/name)==prep['files'][name]
        before=json.loads((stage4/'results/prediction_manifest.json').read_text())
        assert signature(stage4/'results/candidate_predictions.csv')==before['files']['candidate_predictions.csv']
        inputs=pd.read_csv(stage4/'data/prediction_inputs.csv').fillna('')
        evidence=pd.read_csv(stage4/'data/purged_development_evidence.csv').fillna('')
        activities=pd.read_csv(stage4/'data/purged_development_activities.csv').fillna('')
        audit=json.loads((ROOT/'results/stage2/source_audit/source_table_checks.json').read_text())
        d=EvidenceDesigner(evidence,activities,proto['scope']['target_id'],proto['scope']['target_species'],
                           substrate='L-DOPA',policy=policy,source_audit=audit)
        old=pd.read_csv(stage4/'results/candidate_predictions.csv').set_index(['query_id','candidate_id'])
        rows=[];query_count=0
        for assay,group in inputs.groupby('assay_context_id',sort=True):
            group=group.sort_values('compound_id')
            for parent in group.itertuples(index=False):
                candidates=group[group.measurement_id.ne(parent.measurement_id)]
                panel=candidates[['compound_id','SMILES']].rename(columns={'compound_id':'candidate_id'})
                result=assess_panel(d,parent.SMILES,panel)
                shortlist=set(choose_shortlist(result['panel'],proto['evaluation']['budget'],'support').candidate_id)
                assert result['manifest']['potency_prediction_claimed'] is False
                for r in result['panel'].itertuples(index=False):
                    previous=old.loc[(parent.measurement_id,r.candidate_id)]
                    same=(previous.v030_status==r.status and bool(previous.v030_favorable_decision)==bool(r.decision_eligible)
                          and previous.v030_reason==r.reason_fa and bool(previous.v030_selected)==(r.candidate_id in shortlist)
                          and previous.candidate_smiles==r.candidate_smiles)
                    rows.append(dict(query_id=parent.measurement_id,source_id=parent.source_id,cohort=parent.cohort,
                        evaluation_tier=parent.evaluation_tier,candidate_id=r.candidate_id,
                        legacy_status=r.status,legacy_decision_eligible=bool(r.decision_eligible),selected=r.candidate_id in shortlist,
                        legacy_scientific_fields_equal=same,diagnosis=r.diagnosis,
                        structurally_compatible=r.structurally_compatible,has_matching_rule=r.has_matching_rule,
                        blocker_codes=r.blocker_codes))
                query_count+=1
                print('Regression',query_count,'of',len(inputs),parent.source_id,parent.compound_id,flush=True)
        frame=pd.DataFrame(rows)
        frame.to_csv(output/'candidate_regression.csv',index=False)
        frame.groupby(['cohort','evaluation_tier','diagnosis']).size().reset_index(name='candidate_comparisons').to_csv(output/'coverage_by_cohort.csv',index=False)
        valid=frame.legacy_scientific_fields_equal.all() and not frame.diagnosis.eq('diagnostic_unavailable').any()
        summary=dict(executed_at_utc=datetime.now(timezone.utc).isoformat(),software_version=__version__,
            evaluation_type='software regression on previously seen Stage 4 inputs',new_external_activity_validation=False,
            new_source_measurements_added=False,scientific_policy_sha256=signature(policy_path),stage4_package_sha256=STAGE4_SHA,
            external_activity_truth_read=False,queries=query_count,candidate_comparisons=len(frame),
            scientific_field_differences=int((~frame.legacy_scientific_fields_equal).sum()),
            diagnosis_unavailable=int(frame.diagnosis.eq('diagnostic_unavailable').sum()),
            favorable_decisions=int(frame.legacy_decision_eligible.sum()),
            exact_behavior_preserved=bool(valid),code_checks=unchanged,
            original_reference_prediction_sha256=before['files']['candidate_predictions.csv'])
        (output/'regression_against_v030.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))
        print(json.dumps(summary,ensure_ascii=False,indent=2),flush=True)
        if not valid:raise SystemExit('Scientific behavior or explanatory scope differs; inspect regression output.')


if __name__=='__main__':
    RDLogger.DisableLog('rdApp.warning')
    p=argparse.ArgumentParser();p.add_argument('stage4_zip',type=Path);p.add_argument('--output',type=Path,default=ROOT/'validation/stage5')
    args=p.parse_args();run(args.stage4_zip,args.output)
