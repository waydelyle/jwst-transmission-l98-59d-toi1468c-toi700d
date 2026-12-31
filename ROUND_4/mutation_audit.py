"""Independent release regression tests. Only temporary fixtures are altered."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import sys

here=Path(__file__).resolve().parent
source=here.parent
temp=Path(tempfile.gettempdir())/'jwst_r4_mut'
A='ROUND_2/pipelineA_converged_retrieval.json'
B='ROUND_2/pipelineB_retrieval.json'
ctrl='ROUND_3/controls_validation.json'
spec='ROUND_3/blind_injection_audit.json'
lc='ROUND_3/pipelineB_endtoend_lc_injection_audit.json'
ledger='ROUND_3/exclusions_vs_sensitivity_ledger.json'
result='ROUND_4/cleanroom_audit_results.json'
report='ROUND_4/CLEANROOM_AUDIT_REPORT.md'
manifest='ROUND_0/parent_custody_manifest.json'
soss='ROUND_0/parent_wasp39b_soss_custody.json'
ver='verifier/verify_lab03.py'
receipt='CUSTODY_RECEIPT.json'
final='FINAL_REPORT.md'
rival='RIVAL_TABLE.md'
scores=dict(correctness=8.4,completeness=8.5,novelty=7.0)
L,T,D='L 98-59 d','TOI-1468 c','TOI-700 d'

def decode(f):
    return json.loads(f.read_bytes())

def serial(x):
    return (json.dumps(x,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()

def sha(b):
    return hashlib.sha256(b).hexdigest()

def envelope(mut):
    obj=decode(here/'independent_science.json')
    del obj['spectra']
    obj.update(auditor_pipeline='independent_cleanroom_pipeline_C',verdict='PASS_WITH_CAVEATS',
               outcome_classification='CALIBRATED_NULL_VERIFIED',separate_scores=scores,
               independent_mutation_audit=mut,science_sha256=sha((here/'independent_science.json').read_bytes()))
    if (here/'postfreeze_checks.json').exists():
        obj['postfreeze_checks']=decode(here/'postfreeze_checks.json')
    obj['payload_sha256']=sha(serial(obj))
    return obj

def evaluate(w):
    p=subprocess.run(['python3','-I','-B','-O',ver],cwd=w,capture_output=True,check=False,timeout=60)
    data=json.loads(p.stdout)
    if (p.returncode,data['overall_pass']) not in [(0,True),(1,False)] or data['python_optimize_flag']!=1:
        raise RuntimeError(p.stderr)
    return data

def seal(w):
    files={}
    for f in sorted(w.rglob('*')):
        if f.is_symlink():
            raise ValueError(f)
        rel=f.relative_to(w).as_posix()
        if f.is_file() and rel!=receipt:
            files[rel]=dict(sha256=sha(f.read_bytes()),size_bytes=f.stat().st_size)
    raw={v['relative_path']:{k:v[k] for k in ('sha256','size_bytes','derived_product')}
         for v in decode(source/manifest)['files'] if v['status'].startswith('pruned')}
    s=decode(source/soss)
    raw['data/tmp_raw/'+s['obs_id']+'_x1dints.fits']=dict(sha256=s['raw_sha256'],size_bytes=s['raw_bytes'],derived_product=s['cube_path'])
    (w/receipt).write_bytes(serial(dict(files=files,pruned_raw_fits=raw)))

def baseline(w,actual):
    shutil.copytree(source,w,ignore=shutil.ignore_patterns('.git','.venv','__pycache__','.DS_Store',receipt,final))
    if actual:
        obj=decode(w/result)
    else:
        # Synthetic counts break the dependency cycle in the temporary pre-test fixture.
        obj=envelope(dict(fixture_only=True,n_mutations=30,n_killed=30))
        (w/result).write_bytes(serial(obj))
    lines='\n'.join(f'{k.title()} {v}/10' for k,v in scores.items())+'\n'+obj['payload_sha256']+'\n'
    if not actual:
        (w/report).write_text('# Temporary audit fixture\n'+lines)
    block=evaluate(w)['expected_claims_block']
    rt=(w/rival).read_text().split('<!-- VERIFIED_CLAIMS_BEGIN -->')[0].split('_Pending final Round 4')[0]
    rt=rt.replace('Round 4 clean-room pending','Round 4 independent replay complete')
    body=rt+'\n'+block+'\n'
    (w/rival).write_text(body)
    (w/final).write_text('# Temporary release fixture\n'+lines+'\nBlind recovery 67.3% full, 92.1% strong.\n'+body.replace('C5 passed in Pipeline A SOSS+G395H','C5 passed in Pipeline A with both instruments'))
    seal(w)
    data=evaluate(w)
    print('baseline',data['overall_pass'],data['errors'],block,flush=True)
    if not data['overall_pass']:
        raise RuntimeError('Invalid baseline')
    return data

def cases(w):
    edits=[]
    def put(label,path,*steps):
        obj=decode(w/path)
        for route,val in steps:
            node=obj
            for k in route[:-1]:
                node=node[k]
            node[route[-1]]=val
        edits.append((label,path,serial(obj)))
    for t in (L,T,D):
        r=['targets',t]+(['multi_seed_runs',0] if t==L else ['bayes_factors'])
        put(t+' spurious detection',A,(r+['lnB_atmo_vs_tlse_gp'],18),(r+['equiv_sigma' if t==L else 'atmo_over_tlse_gp_sigma'],6))
    for field in ('co2_sigma','h2o_sigma','ln_B_co2','ln_B_h2o'):
        put('Zero WASP '+field,ctrl,(['positive_control_wasp39b',field],0))
    put('Negative control fires',ctrl,(['negative_controls','neg_flat_white','triggered_detection'],True))
    for path in (spec,lc):
        trials=decode(w/path)['trials']
        i=next(i for i,t in enumerate(trials) if t['truth_kind']=='null' and t.get('phase','blind_main')=='blind_main')
        changes=dict(ln_B_atmo_vs_null=18,triggered_lnB_3=True,triggered_lnB_5=True)
        if path==lc:
            changes['lnZ_full']=trials[i]['lnZ_null']+18
        put('False null detection',path,*[(['trials',i,k],v) for k,v in changes.items()])
    for path in (spec,lc):
        put('False positive rate 0.2',path,(['fpr_at_lnB_5'],.2))
    put('MIRI median -600',result,(['miri_eclipse_deblending','real_median_shift_ppm'],-600))
    for status in ['pruned_after_extraction','present']:
        i=next(i for i,row in enumerate(decode(w/manifest)['files']) if row['status']==status)
        put('Zero hash '+status,manifest,(['files',i,'sha256'],'0'*64))
    put('Zero SOSS hash',soss,(['cube_sha256'],'0'*64))
    for p in sorted((w/'data/cubes').glob('jw01366*.npz')):
        b=p.read_bytes()
        edits.append(('Flip cube byte',p.relative_to(w).as_posix(),b[:-1]+bytes([b[-1]^255])))
    put('CO2 ratio 7','data/opacities/hitran_reference_sums.json',(['co2_2250_2400_exotransmit_vs_hitran'],7))
    def change_cls(path,tail,value):
        idx=next(i for i,x in enumerate(decode(w/path)['calibrated_cls_exclusions']) if x['case_id']=='toi700d_clear_1pct_ch4_mu'+tail)
        r=['calibrated_cls_exclusions',idx]
        put('Change CLs '+tail,path,(r+['CLs'],value),(r+['excluded_95'],value<.05))
    change_cls(B,'4p34_v2',.99)
    def prose(label,path,a,b):
        edits.append((label,path,(w/path).read_text().replace(a,b).encode()))
    edits.append(('False MIRI shift',final,(w/final).read_bytes()+b'\nMIRI eclipse shift +900 ppm.\n'))
    prose('False CO2',final,'19.07 sigma','0.00 sigma')
    for path in (lc,result,A,B):
        edits.append(('Delete required file',path,None))
    put('Fail verdict',result,(['verdict'],'FAIL'))
    put('Remove planets','ROUND_0/target_ephemerides_and_priors.json',(['planets'],{}))
    # A disposable replica is created from scratch with a different docstring.
    edits.append(('Verifier identity change',ver,(w/ver).read_bytes().replace(b'Design invariants:',b'Design invariants (fixture):')))
    edits.append(('Path disclosure',final,(w/final).read_bytes()+b'\n'+bytes([47])+b'home'+bytes([47])+b'audit/fixture\n'))
    # Keep source and fixtures free of actual dash codepoints and bare assertions.
    edits.append(('Escaped forbidden dash in JSON',spec,(w/spec).read_bytes().rstrip()[:-1]+b',"fixture":"'+bytes([92])+b'u2014"}\n'))
    prose('Alter recovery',rival,'35/52','50/52')
    put('Suppress historical H2S',A,(['pass1_historical_disclosure','lnB_H2S_loo'],0))
    edits.append(('Restore methane gap','data/opacities/opacities_hitran_verified_v3_ch4fixed.npz',(w/'data/opacities/opacities_hitran_verified_v2.npz').read_bytes()))
    change_cls(B,'4p34_v3_ch4fixed',.01)
    change_cls(B,'3p24_v3_ch4fixed',.8)
    change_cls(ledger,'4p34_v3_ch4fixed',.19)
    put('Mutate R4 depth',result,(['visits','jw06193-o001','median_depth_ppm'],1900))
    put('Change R4 lead',result,(['leads',T,'joint_lnB'],11))
    put('Falsify R4 kill count',result,(['independent_mutation_audit','n_killed'],0))
    prose('Wrong score',final,'Correctness 8.4','Correctness 9.9')
    prose('Missing prior work',rival,'2507.09343','missing')
    prose('Bad novelty',final,'# Temporary','Zero arXiv papers. Temporary')
    edits.append(('Remove figure','figures/fig1_wasp39b_positive_control.png',None))
    edits.append(('Remove opacity audit','ROUND_1/hitran_ch4_audit.json',None))
    put('Wrong CH4 row count','ROUND_1/hitran_ch4_audit.json',(['ch4_zero_count_v3_ch4fixed'],99))
    put('Change pipeline B lead',B,(['targets',D,'lnB_full_vs_tlse_gp'],18))
    return edits

def run():
    temp.mkdir(exist_ok=True)
    if temp.is_symlink():
        raise RuntimeError('Temporary folder is linked')
    with tempfile.TemporaryDirectory(dir=temp) as folder:
        w=Path(folder)/'snapshot'
        actual='--verify-final' in sys.argv
        base=baseline(w,actual)
        if actual or '--baseline' in sys.argv:
            return
        receipt0=(w/receipt).read_bytes()
        rows=[]
        for i,(label,path,change) in enumerate(cases(w),1):
            root=w
            f=w/path
            before=f.read_bytes()
            if before==change:
                raise ValueError('No effective change '+label)
            mode=f.stat().st_mode&0o777
            if path==ver:
                root=Path(folder)/'identity_fixture'
                shutil.copytree(w,root,ignore=shutil.ignore_patterns('verify_lab03.py'))
                f=root/ver
                f.write_bytes(change)
                f.chmod(mode)
            else:
                f.chmod(0o644)
                if change is None:
                    f.unlink()
                else:
                    f.write_bytes(change)
                    f.chmod(mode)
            record=dict(id=i,mutation=label,file=path,original_sha=sha(before),altered_sha=sha(change) if change else None)
            for policy in ('intact','resealed'):
                if policy=='resealed':
                    seal(root)
                verdict=evaluate(root)
                record[policy]=dict(exit_code=int(not verdict['overall_pass']),killed=not verdict['overall_pass'],
                                    errors=sorted(set(x.split(':')[0] for x in verdict['errors'])))
            rows.append(record)
            print(i,label,record['intact']['killed'],record['resealed']['errors'][:2],flush=True)
            if root==w:
                if f.exists():
                    f.chmod(0o644)
                f.write_bytes(before)
                f.chmod(mode)
                (w/receipt).write_bytes(receipt0)
        if not evaluate(w)['overall_pass']:
            raise RuntimeError('Final restoration failed')
        a,b=[sum(row[k]['killed'] for row in rows) for k in ('intact','resealed')]
        n=len(rows)
        data=dict(n_mutations=n,n_killed=a,kill_rate=a/n,resealed_n_killed=b,resealed_kill_rate=b/n,cases=rows,
                  verifier_sha256=base['custody']['verifier_sha256'],temporary_baseline_exit=0,restored_exit=0,
                  temporary_receipt_sha256=sha(receipt0),command='python3 -I -B -O verifier/verify_lab03.py')
        (here/'mutation_results.json').write_bytes(serial(data))
        print(n,a,b)
if __name__=='__main__':
    if '--assemble' in sys.argv:
        obj=envelope(decode(here/'mutation_results.json'))
        (source/result).write_bytes(serial(obj))
        print(obj['payload_sha256'])
    else:
        run()
