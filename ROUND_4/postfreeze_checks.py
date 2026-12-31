"""Post-freeze comparison. No pipeline code is imported."""
import json
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.special import log_ndtr
from scipy.linalg import solve_triangular

here=Path(__file__).resolve().parent
base=here.parent
def read(name):
    return json.loads((base/name).read_bytes())
def check(ok,why):
    if not ok:
        raise ValueError(why)
out={}
frozen=(here/'independent_science.json').read_bytes()
check(sha256(frozen).hexdigest()=='de27b68cb507a627326371824858957e65eab499bac8c210a5dd84d5be714bed','freeze')
sci=json.loads(frozen)
s=read('ROUND_0/parent_wasp39b_soss_custody.json')
files=read('ROUND_0/parent_custody_manifest.json')['files']
cube={Path(v['relative_path']).name.split('_')[0]:v['sha256'] for v in files if v['status']=='present'}
cube[s['obs_id'].split('_')[0]]=s['cube_sha256']
check(cube=={k:v['sha256'] for k,v in sci['cubes'].items()},'cube custody')
out['matched_cube_hashes']=len(cube)
out['pruned_bytes']=sum(v['size_bytes'] for v in files if v['status'].startswith('pruned'))+s['raw_bytes']
a=read('ROUND_2/pipelineA_converged_retrieval.json')
b=read('ROUND_2/pipelineB_retrieval.json')
rows=b['calibrated_cls_exclusions']
j=read('ROUND_3/exclusions_vs_sensitivity_ledger.json')
check(all(all(x[k]==y[k] for k in ['case_id','target','CLs','n_sims','excluded_95']) for x,y in zip(rows,j['calibrated_cls_exclusions'],strict=True)),'ledger')
check(all(x['n_sims']==20000 and (x['CLs']<.05)==x['excluded_95'] and abs(x['p_sb']/x['p_b']-x['CLs'])<1e-5 for x in rows),'CLs')
out['ledger']=dict(rows=len(rows),excluded=sum(x['excluded_95'] for x in rows),posthoc=[x['case_id'] for x in rows if x['added_after_first_results']])
runs=a['targets']['L 98-59 d']['multi_seed_runs']
out['A_L98_seed_lnB']=[round(r['lnZ_full_atmo_tlse_gp']-r['lnZ_null_tlse_gp'],4) for r in runs]
for kind,name in [('spectral','blind_injection_audit'),('lightcurve','pipelineB_endtoend_lc_injection_audit')]:
    trials=read('ROUND_3/'+name+'.json')['trials']
    check(all((r['ln_B_atmo_vs_null']>=5)==r['triggered_lnB_5'] for r in trials),kind)
    if kind=='lightcurve':
        out['largest_LC_internal_lnB_difference']=max(abs(r['lnZ_full']-r['lnZ_null']-r['ln_B_atmo_vs_null']) for r in trials)
    def rate(sub):
        return [sum(r['ln_B_atmo_vs_null']>=5 for r in sub),len(sub)]
    out[kind]=dict(null=rate([r for r in trials if r['truth_kind']=='null']),
                   strong=rate([r for r in trials if r['is_strong_injection']]),
                   requested=rate([r for r in trials if r.get('is_requested_grid',r['truth_kind']!='null')]),
                   blind_positives=rate([r for r in trials if r['truth_kind']=='injection' and r.get('phase','blind_main')=='blind_main']),
                   supplement=rate([r for r in trials if r.get('phase')=='post_unblinding_supplement']))
# Match B's nominal composition and cloud pressure, using the independent
# extraction, fixed noise hyperparameters and a Gaussian lower-tail ratio.
s=sci['spectra']['jw06193-o001']
w,y,e=np.array([s[k] for k in ('wave_um','depth_ppm','err_ppm')])
segment=np.array(s['segment'])
edges=np.array(s['edges_um'])
q=np.sqrt(3)*abs(w[:,None]-w)/.07
C=np.diag(e**2)+45**2*(1+q)*np.exp(-q)*(segment[:,None]==segment)
star=dict(np.load(base/'data/opacities/stellar_btsettl_templates.npz'))
wave=star['wave_um']
def rebin(v):
    return np.array([v[(wave>=l)&(wave<h)].mean() for l,h in edges])
contam=np.stack([rebin(.02559**2*1e6*(1/(1+f*(star['T'+str(t)].astype(float)/star['T3400']-1))-1))
                 for t in (2800,3200,3600,3800) for f in (0,.03,.1,.25)],1)
out['matched_composition_fixed_noise']={}
for version in ['v2','v3_ch4fixed']:
    z=dict(np.load(base/f'data/opacities/opacities_hitran_verified_{version}.npz'))
    for tag in ['4p34','3p24']:
        row=next(v for v in rows if v['case_id']=='toi700d_clear_1pct_ch4_mu'+tag+'_v3_ch4fixed')
        mix=row['mixing_ratios']
        sigma=sum(mix[k]*z['sigma_'+k+'_m2'][:,3,2].astype(float) for k in ['H2O','CH4'])+8e-32*(wave/.5)**-4
        h=8314.46*268.8/(row['mu']*9.81*1.58/1.145**2)
        rp=1.145*6371000
        height=h*np.log1p(1.781*sigma*1e6*np.sqrt(2*np.pi*rp*h)/(1.380649e-23*268.8))
        signal=rebin(1e6*height*(2*rp+height)/(.4104*695700000)**2)
        for label,g in [('full',w>0),('trimmed',(w>=.85)&(w<=2.45))]:
            chol=np.linalg.cholesky(C[g][:,g])
            def white(v):
                return solve_triangular(chol,v[g],lower=True)
            X=white((segment[:,None]==np.unique(segment[g])).astype(float))
            def proj(v):
                a=white(v)
                return a-X@np.linalg.lstsq(X,a,rcond=None)[0]
            r=proj(y[:,None]-contam)
            data=r[:,np.argmin((r*r).sum(0))]
            m=proj(signal)
            k=np.linalg.norm(m)
            observed=data@m/k
            out['matched_composition_fixed_noise'][version+'/'+tag+'/'+label]=dict(
                CLs=np.exp(log_ndtr(observed-k)-log_ndtr(observed)),expected_sigma=k,
                observed_sigma=observed,range_ppm=np.ptp(signal[g]))
print(json.dumps(out,indent=2))
(here/'postfreeze_checks.json').write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
