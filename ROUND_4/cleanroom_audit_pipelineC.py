"""Standalone replay from cube arrays, line tables and orbital elements."""
import os
for key in ('OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import solve_triangular
from scipy.special import logsumexp, log_ndtr

here=Path(__file__).parent
base=here.parent
op=base/'data/opacities'
priors=json.loads((base/'ROUND_0/target_ephemerides_and_priors.json').read_text())['planets']
L,T,D,W='L 98-59 d','TOI-1468 c','TOI-700 d','WASP-39 b'
def check(ok,why):
    if not ok:
        raise ValueError(why)
def mid(d,t,phase=0):
    p=d['pl_orbper']
    return d['pl_tranmid']+p*(np.rint((t.mean()-d['pl_tranmid'])/p-phase)+phase)

def shape(t,d,dt,duration,w):
    # Fraction of planet disc occulting a linear limb-darkened star.
    # Integrate mu over planet-centred annuli, tabulate vs separation.
    k,b=d['pl_ratror'],d['pl_imppar']
    z=np.linspace(b,1+k,700)[:,None]
    r=(np.arange(100)+.5)*k/100
    arc=np.arccos(np.clip((r*r+z*z-1)/(2*r*z),-1,1))
    # angular quadrature on visible part of each ring
    geom=2*r*arc/(np.pi*k*100)
    mu=sum(np.sqrt(np.maximum(0,1-z*z-r*r+2*r*z*np.cos(arc*(i+.5)/12))) for i in range(12))/12
    u=np.clip((.48 if d['pl_name']==W else .40)/np.asarray(w)**.83,.055,.65)
    return (z.ravel(),geom.sum(1),(mu*geom).sum(1),u)

def curve(t,d,dt,duration,table):
    z,a,m,u=table
    q=np.sqrt(z[0]**2+(z[-1]**2-z[0]**2)*(2*(t-dt)/duration)**2)
    return (np.interp(q,z,a)[:,None]*(1-u)+np.interp(q,z,m)[:,None]*u)/(1-u/3)

def solve(X,y):
    a=np.linalg.pinv(X)
    c=a@y
    return c,y-X@c,a

def extract(file,out):
    z=dict(np.load(file,allow_pickle=False))
    obs=file.name.split('_')[0]
    meta=json.loads(str(z['meta_json']))
    name=meta['target']
    d=priors[name]
    check(meta['obs_id'].startswith(obs),obs)
    info=out['cubes'][obs]=dict(sha256=sha256(file.read_bytes()).hexdigest(),target=name,arrays={})
    bins=[]
    for group in sorted(k[:-4] for k in z if k.endswith('__wave')):
        n,t,mjd,w,f,e,g=[z[group+k] for k in ('int_num','time_bjd','time_mjd','wave','flux','err','good_ch')]
        check(n.shape==mjd.shape==t.shape and w.shape==g.shape and f.shape==e.shape==(len(n),len(w)),group)
        check(all(np.all(np.diff(x)>0) for x in [n,t,mjd,w]) and g.dtype==bool and g.any(),group)
        check(np.isfinite(f[:,g]).mean()>.9 and (e[:,g]>0).mean()>.9,group)
        info['arrays'][group]=dict(shape=list(f.shape),good=int(g.sum()),median_good_flux=float(np.nanmedian(f[:,g])))
        if group.startswith('NRS1'):
            j=np.where(abs(w-3.018)<.01)[0]
            q=np.nanmedian(e[:,j],0)
            ix=j[q.argmax()]
            info['err_spike']=dict(um=w[ix],factor=float(q.max()/np.median(q)),masked=bool(not g[ix]))
            check(q.max()>1e5*np.median(q) and not g[ix],obs)
        if obs=='jw04098-o001' or 'ord3' in group:
            continue
        mir='MIR' in group
        g=g & (w>=5.1 if mir else w>=.65) & (w<11.9 if mir else w<5.18)
        if 'NIS' in group:
            g &= w<2.8
        width=.25 if mir else .04
        index=np.floor(w/width).astype(int)
        for i in np.unique(index[g]):
            sel=(index==i)&g
            if sel.sum()<3:
                continue
            y=f[:,sel].astype(float)
            s=e[:,sel].astype(float)
            centre=np.nanmedian(y,0)
            weight=(centre/np.nanmedian(s,0).clip(1e-12))**2
            good=np.isfinite(y)&(centre>0)&(s>0)&(abs(y-centre)<10*s+.05*abs(centre))
            if (good@weight).min()<=0:
                continue
            flux=(np.where(good,y/centre,0)@weight)/(good@weight)
            bins.append((i*width,(i+1)*width,w[sel].mean(),group,flux))
    if not bins:
        return
    lo,hi,w,groups,Y=map(np.array,zip(*bins))
    t=(t-mid(d,t))*1440
    x=(t-t.mean())/np.ptp(t)
    Y=(Y.T-1)*1e6
    trend=[np.ones(len(t)),x]
    if mir:
        trend.extend([x*x,np.exp(-(t-t.min())/40),np.exp(-(t-t.min())/8)])
        b=priors['TOI-1468 b']
        tb=(mid(b,z[group+'time_bjd'],.5)-mid(d,z[group+'time_bjd']))*1440
        durb=b['pl_trandur']*60
        tab=shape(t,b,tb,durb,8)
        eclipse=curve(t,b,tb,durb,(*tab[:3],0.))[:,0]
        trend.append(-eclipse)
    dur=d['pl_trandur']*60
    tab=shape(t,d,0,dur,w)
    rms=np.median(abs(np.diff(Y,axis=0)),0)
    white=np.average(Y,axis=1,weights=rms**-2)
    wt=(*tab[:3],np.average(tab[-1],weights=rms**-2))
    def loss(param):
        dt,h=param
        transit=curve(t,d,dt,h,wt)[:,0]
        coeff,res,_=solve(np.array(trend+[-transit]).T,white)
        return np.mean(np.minimum(res**2, (4*np.median(rms))**2))+min(coeff[-1],0)**2
    start=min(range(-40,41,2),key=lambda dt:loss([dt,dur]))
    dt,h=minimize(loss,[start,dur],method='Nelder-Mead',bounds=[(-55,55),(.78*dur,1.22*dur)]).x
    profiles=curve(t,d,dt,h,tab)
    def fit(y,prof,design):
        X=np.array(design+[-prof]).T
        keep=np.ones(len(t),bool)
        for _ in range(3):
            c,r,a=solve(X[keep],y[keep])
            keep=abs(y-X@c)<6*1.483*np.median(abs(r))
        c,r,a=solve(X[keep],y[keep])
        noise=np.std(r,ddof=X.shape[1])
        u=max(3,round(5/np.median(np.diff(t))))
        block=r[:len(r)//u*u].reshape(-1,u).mean(1)
        beta=max(1,np.std(block,ddof=1)*np.sqrt(u)/noise)
        return c[-1]/(1+c[0]*1e-6),np.linalg.norm(a[-1])*noise*beta
    depth,err=np.array([fit(y,p,trend) for y,p in zip(Y.T,profiles.T)]).T
    out['visits'][obs]=dict(median_depth_ppm=np.median(depth),median_err_ppm=np.median(err),dt_min=dt,duration_min=h,n_bins=len(w),target=name)
    if mir:
        omitted=np.array([fit(y,p,trend[:-1])[0] for y,p in zip(Y.T,profiles.T)])
        delta=depth-omitted
        def overlap(c,l):
            return max(0,min(c+l/2,tb+durb/2)-max(c-l/2,tb-durb/2))
        out['miri_eclipse_deblending']=dict(overlap_min=overlap(0,dur),fitted_overlap_min=overlap(dt,h),b_mid_min=tb,
            real_median_shift_ppm=np.median(delta),real_weighted_mean_shift_ppm=np.average(delta,weights=err**-2),max_abs_shift_ppm=max(abs(delta)),per_bin_shift_ppm=delta.tolist())
    out['spectra'][obs]=dict(wave_um=w.tolist(),depth_ppm=depth.tolist(),err_ppm=err.tolist(),segment=groups.tolist(),edges_um=np.c_[lo,hi].tolist())
    print(obs,out['visits'][obs],flush=True)
    return lo,hi,w,groups,depth,err

def load_opacity():
    ref=json.loads((op/'hitran_reference_sums.json').read_text())['archived_hitran_sources']
    tables={}
    results={}
    for label,pattern in [('Exo_Transmit','*exotransmit*'),('v2','*v2.npz'),('v3_ch4fixed','*v3_ch4fixed.npz')]:
        file=next(op.glob(pattern))
        z=tables[label]=dict(np.load(file))
        nu=1e4/z['wave_um']
        missing=(z['sigma_CH4_m2']==0).sum((1,2))
        full=missing==120
        info=results[label]=dict(sha256=sha256(file.read_bytes()).hexdigest(),zero_rows=int(full.sum()),
            partial_rows=int(((missing>0)&~full).sum()),partial_cells=int(missing[~full].sum()),
            severe_partial=[[x,int(n)] for x,n in zip(z['wave_um'],missing) if 100<n<120],bands={})
        if full.any():
            info['gap_um']=z['wave_um'][full][[0,-1]].tolist()
        for a in ref:
            g=(nu>=a['numin_cm1'])&(nu<=a['numax_cm1'])
            for pressure in [1,10]:
                sigma=z['sigma_'+a['species']+'_m2'][g,:,2][:,np.flatnonzero(z["P_grid_Pa"]==pressure*1e5)[0]].astype(float)
                area=-np.trapezoid(1e4*sigma,nu[g])
                source='exotransmit' if label=='Exo_Transmit' else 'v2'
                target=a[f'{source}_area_{pressure}bar_300K_cm_per_mol']
                info['bands'][a['band']+'_'+str(pressure)+'bar']=dict(integral=area,
                    ratio=area/a['sum_S_296K_cm_per_mol'],relative_archive_error=area/target-1)
    check(results['v2']['zero_rows']==265 and results['v3_ch4fixed']['zero_rows']==0,'CH4 rows')
    return results,tables

def meanlog(x,axis=0):
    return logsumexp(x,axis=axis)-np.log(np.shape(x)[axis])

def retrieve(name,visits,grid):
    d=priors[name]
    wav=grid['wave_um']
    nist=dict(np.load(op/'opacities_dms_dmds_nist.npz'))
    star=dict(np.load(op/'stellar_btsettl_templates.npz'))
    check(np.array_equal(wav,nist['wave_um']) and np.array_equal(wav,star['wave_um']),'grids')
    temp=d['pl_eqt']
    rp=d['pl_rade']*6371000
    rs=d['st_rad']*695700000
    gravity=9.81*d['pl_bmasse']/d['pl_rade']**2
    species='H2O CH4 CO2 CO O3 NH3 SO2 H2S DMS DMDS'.split()
    sigma={}
    for gas in species:
        key='sigma_'+gas+'_m2'
        sigma[gas]=(nist[key] if key in nist else grid[key][:,3,np.argmin(abs(grid['T_grid_K']-temp))]).astype(float)
    def atm(mix,mu,cloud_pa):
        H=8314.46*temp/(mu*gravity)
        absorption=sum(sigma[k]*v for k,v in mix.items())+8e-32*(wav/.5)**-4
        slant=cloud_pa*np.sqrt(2*np.pi*rp*H)/(1.380649e-23*temp)
        z=H*np.log1p(1.781*slant*absorption)
        return 1e6*z*(2*rp+z)/rs**2
    models=[np.zeros_like(wav)]
    labels=['null']
    if name!=W:
        for fam in species+['H2S+SO2','CH4+CO2+H2O']:
            for mu in [2.35,4.34,10,18,32]:
                for abundance in [1e-6,1e-4,1e-3]:
                    for p in [100,3000,1e5]:
                        models.append(atm({k:abundance for k in fam.split('+')},mu,p))
                        labels.append(fam)
    else:
        for h in [.0003,.003,.03]:
            for c in [1e-5,.0001,.001,.01]:
                for p in [30,300,3000,3e4]:
                    for mu in [2.35,3.2,4.5]:
                        v=atm(dict(H2O=h,CO2=c,CO=.001,SO2=1e-5),mu,p)
                        models.extend([v,.35*v,.65*v,.85*v])
                        labels.extend(['uniform']+['patchy']*3)
    nmodel=len(models)
    tests=[]
    if name==D:
        for mu in [4.34,3.24]:
            for mode in ["CH4","CH4+H2O+CO2","trace_CH4"]:
                for pressure in [1e4,1e5]:
                    mix={'CH4':(mu-2.3)/(16-2.3)} if mode=='CH4' else dict(CH4=.005,H2O=.01,CO2=.001)
                    if mode=="trace_CH4":
                        mix={"CH4":.001}
                    models.append(atm(mix,mu,pressure))
                    tests.append(f'{mu}/{mode}/{pressure:g}Pa')
    labels=np.array(labels)
    models=np.stack(models,axis=1)
    if name==W:
        contrast=[(5500,0),(4000,.01),(4000,.04)]
        ph=5500
    else:
        contrast=[(3400,0)]+[(s,f) for s in [2800,3200,3600,3800] for f in [.03,.1,.25]]
        ph=3400
    stellar=np.stack([d['pl_ratror']**2*1e6*(1/(1+f*(star['T'+str(s)].astype(float)/star['T'+str(ph)]-1))-1)
                      for s,f in contrast],axis=1)
    joint=0
    white=0
    gp_only=0
    local={}
    for obs,(lo,hi,w,seg,y,err) in visits.items():
        select=(wav[None,:]>=lo[:,None])&(wav[None,:]<hi[:,None])
        def binmean(A):
            return np.array([A[row].mean(0) for row in select])
        v=binmean(models)
        s=binmean(stellar)
        X=(seg[:,None]==np.unique(seg)).astype(float)
        if name==W:
            for gas,l,r in [('CO2',3.93,4.72),('H2O',1.12,1.72)]:
                mask=(w>l)&(w<r)
                if not mask.any():
                    continue
                profile=binmean(atm({gas:.001},2.5,1000))[mask]
                A=np.c_[np.ones(mask.sum()),w[mask],profile]/err[mask,None]
                inv=np.linalg.pinv(A)
                local[gas]=(inv@(y[mask]/err[mask]))[-1]/np.linalg.norm(inv[-1])
        dist=abs(w[:,None]-w)
        configs=[(0,1)]+[(a,l) for a in [15,45,120,350,900] for l in [.07,.25,.8]]
        ll=[]
        for amp,length in configs:
            q=np.sqrt(3)*dist/length
            cov=np.diag(err**2)+amp**2*(1+q)*np.exp(-q)*(seg[:,None]==seg)
            chol=np.linalg.cholesky(cov)
            def whiten(A):
                return solve_triangular(chol,A,lower=True)
            Q,R=np.linalg.qr(whiten(X))
            def residual(A):
                z=whiten(A)
                return z-Q@(Q.T@z)
            r=residual(y[:,None]-s)
            a=residual(v)
            volume=np.log(np.diag(chol)).sum()+np.log(abs(np.diag(R))).sum()
            lik=r.T@a-.5*((r*r).sum(0)[:,None]+(a*a).sum(0))-volume
            ll.append(meanlog(lik))
        joint=joint+meanlog(ll)
        gp_only+=meanlog(ll[1:])[0]
        white=white+ll[0]
        if name==D:
            # Conditional matched-filter lower-tail CLs with fixed null MAP noise and TLSE.
            chosen=np.argmax(np.array(ll)[:,0])
            amp,length=configs[chosen]
            q=np.sqrt(3)*dist/length
            chol=np.linalg.cholesky(np.diag(err**2)+amp**2*(1+q)*np.exp(-q)*(seg[:,None]==seg))
            Q,R=np.linalg.qr(whiten(X))
            r=residual(y[:,None]-s)
            data=r[:,np.argmin((r*r).sum(0))]
            a=residual(v[:,nmodel:])
            norm=np.linalg.norm(a,axis=0)
            z=data@a/norm
            cls={k:dict(CLs=np.exp(log_ndtr(i-j)-log_ndtr(i)),expected_sigma=j,observed_sigma=i) for k,i,j in zip(tests,z,norm)}
    family={str(k):meanlog(joint[:nmodel][labels==k])-joint[0] for k in np.unique(labels[1:])}
    if name==W:
        return dict(local_co2_sigma=local['CO2'],local_h2o_sigma=local['H2O'],
                    global_uniform_lnB=family['uniform'],global_patchy_lnB=family['patchy'])
    report=dict(joint_lnB=meanlog(list(family.values())),family_lnB=family,max_family_lnB=max(family.values()),
                gp_vs_white_lnB=gp_only-white[0])
    if name==D:
        report.update(CLs=cls,null_map_gp=[amp,length])
    if name==L:
        x,y=[v for k,v in visits.items() if 'NRS' in v[3][0]]
        check(np.array_equal(x[0],y[0]),'common pixels')
        report.update(v1_v2_centered_r=np.corrcoef(x[4],y[4])[0,1])
        def centred(v):
            return np.concatenate([v[4][v[3]==g]-np.mean(v[4][v[3]==g]) for g in np.unique(v[3])])
        report["within_detector_r"]=np.corrcoef(centred(x),centred(y))[0,1]
    return report

def main():
    out=dict(cubes={},visits={},spectra={},leads={})
    spectra={n:{} for n in (L,T,D,W)}
    for file in sorted((base/'data/cubes').glob('*.npz')):
        v=extract(file,out)
        if v is not None:
            key=file.name.split('_')[0]
            spectra[out['visits'][key]['target']][key]=v
    check(len(out['cubes'])==10 and len(out['visits'])==9,'cubes')
    def flux(key):
        return out['cubes'][key]['arrays']['NIS_ord1__']['median_good_flux']
    ratio=flux('jw04098-o001')/flux('jw01201-o311')
    check(ratio<.03,'flux')
    out['excluded_visit_jw04098_o001']=dict(order1_good_flux_ratio=ratio,comparison='jw01201-o311',reason='order 1 flux collapse')
    out['opacity_audit'],tables=load_opacity()
    for name,vis in spectra.items():
        fit=retrieve(name,vis,tables['v3_ch4fixed'])
        if name==D:
            fit['v2_vs_v3_ch4']={'v2':retrieve(name,vis,tables['v2']),'v3_ch4fixed':fit.copy()}
        if name==W:
            out['wasp39b_control']=fit
        else:
            out['leads'][name]=fit
        print(name,fit)
    data=(json.dumps(out,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
    (here/'independent_science.json').write_bytes(data)
    print(sha256(data).hexdigest())
if __name__=='__main__':
    main()
