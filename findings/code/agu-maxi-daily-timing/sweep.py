"""MAXI/GSC first, BAT follow-up. Run from this directory; cache/ is disposable."""
import csv
import hashlib
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar
from scipy.stats import rankdata, spearmanr

ROOT = 'https://sakamotoagu.mydns.jp/bat_gsc_trans_mon/'
C = Path('cache')
C.mkdir(exist_ok=True)


def get(path, url, header):
    if not path.exists():
        r = requests.get(url, timeout=35)
        r.raise_for_status()
        assert r.content.startswith(header), url
        path.write_bytes(r.content)
    return path


def fetch(name):
    try:
        return get(C / (name+'.txt'), ROOT+name+'/bat_gsc_'+name+'_1day.txt', b'#MJD GSC_ch1')
    except Exception as ex:
        print('failed', name, ex, flush=True)


def roster():
    idx = get(C/'agussl', ROOT, b'<html>')
    rows = re.findall(r'name=([A-Za-z0-9.+_-]+)>[^<]+</th><th>([0-9.]+)</th><th>([-0-9.]+)</th><th>(T?)</th>', idx.read_text())
    names = {k:(float(x),float(y),flag) for k,x,y,flag in rows}
    print('roster',len(rows), len(names), 'unique',hashlib.sha256(idx.read_bytes()).hexdigest(),flush=True)
    assert len(rows) == idx.read_text().count('1_Day.php?name=')
    with ThreadPoolExecutor(4) as pool:
        files = list(pool.map(fetch,names))
    print('downloads',sum(bool(x) for x in files),flush=True)
    return names


START, SPLIT, STOP = 55058, 57802, 60546
NFFT, NCTRL, NSIM = 32768, 16, 100000
K = np.arange(int(np.ceil(NFFT/300)),int(NFFT/2.03)+1)


def clean(t,y,e,lo,hi):
    ok = (t>=lo) & (t<hi) & (e>0) & np.isfinite(y+e)
    t,y,e = t[ok],y[ok],e[ok]
    if len(t)<351:
        return t,y,e
    y = y-median_filter(y,size=351)
    floor = max(np.median(e)*0.5,1.4826*np.median(abs(y)))
    e = np.hypot(e,floor)
    return t,np.clip(y,-6*e,6*e),e


def merge(a,b):
    return tuple(np.r_[x,y] for x,y in zip(a,b))


def search(data):
    # Exact generalized LS normal equations via zero-padded FFT on integer-day offsets.
    t,y,e = data
    i=(t-t[0]).astype(int)
    assert np.all(i == t-t[0])
    w=e**-2
    w/=sum(w)
    W=np.fft.fft(np.bincount(i,w),NFFT)
    c,s=W[K].real,-W[K].imag
    cc,ss=(1+W[2*K].real)/2-c*c,(1-W[2*K].real)/2-s*s
    cs=-W[2*K].imag/2-c*s
    det=cc*ss-cs*cs
    def peaks(z):
        v=z*e
        v-=w@v
        m=np.fft.rfft(np.bincount(i,v*w),NFFT)[K]
        a,b=m.real,-m.imag
        p=(ss*a*a+cc*b*b-2*cs*a*b)/det/(w@(v*v))
        for keep in (K>NFFT/21,K<=NFFT/21):
            q=np.where(keep,p,-np.inf)
            for _ in range(2):
                j=q.argmax()
                yield K[j]/NFFT,p[j]
                q[abs(K-K[j])<1.5*NFFT/(SPLIT-START)]=-np.inf
    return peaks,1/(K[np.argmax(abs(W[K]))]/NFFT)


def fit(data,f,ref=None):
    t,y,e=data
    z=np.exp(2j*np.pi*f*(t-START))
    X=np.column_stack((np.ones(len(t)),z.real,z.imag))/e[:,None]
    v=y/e
    inv=np.linalg.inv(X.T@X)
    b=inv@(X.T@v)
    cov=inv[1:,1:]*np.var(v-X@b)
    h=b[1:]
    if ref is None:
        return h,np.sqrt(h@np.linalg.solve(cov,h))
    score=ref@h/np.sqrt(ref@cov@ref)
    angle=np.degrees(np.arccos(np.clip(ref@h/np.linalg.norm(ref)/np.linalg.norm(h),-1,1)))
    return score,angle


def phase(data,f,h,rng):
    t,y,e=data
    bins=np.floor((t-START)/365.25)
    ph=[]
    # Annual Fourier components after centering each year separately.
    for b in np.unique(bins):
        j=bins==b
        if j.sum()<90: continue
        w=e[j]**-2
        v=y[j]-np.average(y[j],weights=w)
        ph.append(np.average(v*np.exp(2j*np.pi*f*(t[j]-START)),weights=w))
    direction=complex(*h)/np.linalg.norm(h)
    obs=np.real(np.array(ph)*direction.conjugate())
    trial=np.cos(rng.uniform(0,2*np.pi,(NSIM,len(ph))))@np.abs(ph)
    return len(ph),int(sum(obs>0)),(1+np.count_nonzero(trial>=sum(obs)))/(NSIM+1)


def refine(data,f):
    t,y,e=data
    # Independent implementation; refine only *after* evaluating the held-out prediction.
    def peak(j):
        ls=LombScargle(t[j]-START,y[j],e[j])
        res=minimize_scalar(lambda d:-ls.power(f+d/5488,method='cython'),bounds=(-0.8,0.8),method='bounded')
        return 1/(f+res.x/5488)
    bins=np.floor((t-START)/365.25)
    jk=[peak(bins!=b) for b in np.unique(bins) if sum(bins==b)>=90]
    return peak(slice(None)),np.std(jk)*np.sqrt(len(jk)-1)


def window(data,f):
    t,_,e=data
    z=np.exp(2j*np.pi*f*t)
    return abs(z.mean()),abs(np.average(z,weights=e**-2))


def shuffle(data,rng):
    t,y,e=data
    groups=np.array_split(y/e,max(1,len(t)//30))
    return t,np.concatenate([groups[k] for k in rng.permutation(len(groups))])*e,e


def dump(name,rows):
    with open(name,'w',newline='') as file:
        w=csv.DictWriter(file,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:f'{v:.10g}' if isinstance(v,float) else v for k,v in r.items()})


def run(names):
    inputs,results,controls=[],[],[]
    hashes=set()
    max_error=0
    for idx,(name,(ra,dec,flag)) in enumerate(names.items()):
        path=C/(name+'.txt')
        record=dict(source=name,ra=ra,dec=dec,crowd=flag)
        inputs.append(record)
        if not path.exists():
            record['status']='missing'
            continue
        d=np.loadtxt(path,usecols=range(9))
        t=d[:,0]
        assert np.all(np.diff(t)==1) and t[0]%1==0.5,name
        ghash=hashlib.sha256(d[:,3:5].tobytes()).hexdigest()
        def epochs(col):
            return [clean(t,d[:,col],d[:,col+1],l,h) for l,h in ((START,SPLIT),(SPLIT,STOP))]
        a,b=epochs(3)
        ba,bb=epochs(7)
        record.update(sha256=hashlib.sha256(path.read_bytes()).hexdigest(),rows=len(d),start=t[0],end=t[-1],
                      train=len(a[0]),test=len(b[0]),bat1=len(ba[0]),bat2=len(bb[0]))
        if min(len(a[0]),len(b[0]),len(ba[0]),len(bb[0]))<500 or ghash in hashes:
            record['status']='duplicate' if ghash in hashes else 'short'
            continue
        hashes.add(ghash)
        record['status']='tested'
        ab=merge(a,b)
        peaks,record['weight_peak_d']=search(a)
        record['max_gap']=max(np.diff(ab[0]))
        record['median_flux']=np.median(d[d[:,4]>0,3])
        rng=np.random.default_rng(93041+idx)
        direct=LombScargle(a[0]-START,a[1],a[2])
        for n in range(NCTRL+1):
            u,v=(a,b) if n==0 else (shuffle(a,rng),shuffle(b,rng))
            for k,(f,p) in enumerate(peaks(u[1]/u[2])):
                h,s1=fit(u,f)
                s2,angle=fit(v,f,h)
                passed=int(s1>=6 and s2>=4 and angle<=45)
                if n and not passed: continue
                r=dict(source=name,band='short' if k<2 else 'long',rank=k%2+1,period=1/f,power=p,
                       score1=s1,projection=s2,angle=angle,passed=passed)
                if passed:
                    r['nyears'],r['positive'],r['p_rot']=phase(v,f,h,np.random.default_rng(341+1000*idx+10*n+k))
                if n:
                    r['null']=n
                    controls.append(r)
                    continue
                max_error=max(max_error,abs(p-direct.power(f,method='cython')))
                r['window'],r['weight']=window(ab,f)
                r['year_harm']=int(round(365.25*f)) if abs(365.25*f-round(365.25*f))<365.25/2744 else 0
                r['bat1'],r['bat1_angle']=fit(ba,f,h)
                r['bat2'],r['bat2_angle']=fit(bb,f,h)
                if passed:
                    r['period_all'],r['jk_se']=refine(ab,f)
                    r['soft'],_=fit(merge(*epochs(1)),f,h)
                    r['hard'],_=fit(merge(*epochs(5)),f,h)
                    print(name,' '.join(f'{x:.5g}' for x in (1/f,s1,s2,r['bat1'],r['bat2'],r['p_rot'],r['period_all'],r['jk_se'])),flush=True)
                results.append(r)
    for r in results+controls:
        if r['passed']:
            r['p_bonf']=min(1,r['p_rot']*len(results))
    dump('inputs.csv',inputs)
    dump('peaks.csv',results)
    dump('controls.csv',controls)
    tested=[r for r in inputs if r['status']=='tested']
    print('max power discrepancy from Astropy',max_error,'frequencies per source',len(K))
    print('total daily rows',sum(r['rows'] for r in tested),'BAT valid',sum(r['bat1']+r['bat2'] for r in tested))
    print('weight peaks 70-74d',sum(70<r['weight_peak_d']<74 for r in tested))
    hits=[r for r in results if r['passed']]
    print('sources passing',len(set(r['source'] for r in hits)),
          'after adjustment',len(set(r['source'] for r in hits if r['p_bonf']<.05)))
    print('ISS-like hits',sum(min(abs(k*r['period_all']-72.3) for k in (1,2,3))<1 for r in hits))
    for r in hits:
        if r['source'] in ('SMC_X-1','H_1538-522') and r['rank']==1 and r['band']=='short':
            p=r['period_all']
            print('folded 2f daily alias',p,1/abs(2/p-1))
    print('tested',len(results)//4,'peaks',len(results),'MAXI points',sum(q['train']+q['test'] for q in inputs if q['status']=='tested'))
    for rows in [results,controls]:
        print('passes',sum(r['passed'] for r in rows),'Bonferroni',sum(r.get('p_bonf',1)<0.05 for r in rows))


# Independent time-label audit. These four tiles have sources close to tile centre.
TILES={'Cen_X-3':717,'SMC_X-1':744,'OAO_1657-415':646,'Cyg_X-3':139}


def raw_day(args):
    name,pixel,day,x,y=args
    info=dict(source=name,tile=pixel,day=day)
    path=C/f'mx{day}_{pixel}.evt.gz'
    base='https://heasarc.gsfc.nasa.gov/FTP/maxi/data/obs/'
    url=base+f'MJD{day//1000*1000}/MJD{day}/events/gsc_low/mx_mjd{day}_gsc_low_{pixel}.evt.gz'
    try:
        get(path,url,b'\x1f\x8b')
    except requests.HTTPError as ex:
        info['status']=ex.response.status_code
        return info
    with fits.open(path) as hd:
        h,d=hd[1].header,hd[1].data
        # MJD-OBS is the observation start within the day, not midnight.
        assert int(h['MJD-OBS'])==day and h['TIMESYS']=='TT',path
        time=h['MJDREFI']+h['MJDREFF']+d['TIME']/86400
        assert np.all((day-0.01<time)&(time<day+1.01)) and np.all(d['HPXIDX']==pixel),path
        ok=(d['PI']>=80)&(d['PI']<200)&(d['QUAL_PI']==0)&(d['QUAL_POS']==0)
        ra,dec=np.deg2rad([d['RA'][ok].astype(float),d['DEC'][ok].astype(float)])
        a,b=np.deg2rad([x,y])
        sep=np.rad2deg(np.arccos(np.sin(dec)*np.sin(b)+np.cos(dec)*np.cos(b)*np.cos(ra-a)))
        info.update(status=200,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),total=len(d),
                    on=np.count_nonzero(sep<1.05),off=np.count_nonzero((sep>1.6)&(sep<2.2)))
    return info


def events(names):
    rng=np.random.default_rng(40831)
    days=np.r_[rng.choice(np.arange(START+30,SPLIT-30),48,replace=False),
               rng.choice(np.arange(SPLIT+30,STOP-30),48,replace=False)]
    # Fresh, non-overlapping trial dates after looking at the first sample.
    rng=np.random.default_rng(33677)
    test=np.r_[rng.choice(np.setdiff1d(np.arange(START+30,SPLIT-30),days),32,replace=False),
               rng.choice(np.setdiff1d(np.arange(SPLIT+30,STOP-30),days),32,replace=False)]
    todo=[(k,p,d,*names[k][:2]) for k,p in TILES.items() for d in sorted(np.r_[days,test])]
    with ThreadPoolExecutor(4) as pool:
        data=list(pool.map(raw_day,todo))
    for q in data:
        q['sample']='fresh' if q['day'] in test else 'initial'
    dump('events.csv',data)
    print(len(data),'event requests',sum(q['status']==200 for q in data),'OK')
    print('event rows',sum(q.get('total',0) for q in data))
    audit(data)


def audit(data):
    rows=[]
    for name,shift in zip(TILES,[5,4,4,0]):
        m,e=np.loadtxt(C/(name+'.txt'),usecols=[3,4]).T
        m[e<=0]=np.nan
        for sample in ['initial','fresh','combined']:
            good=[q for q in data if q['source']==name and q['status']==200 and q['off']>15
                  and sample in (q['sample'],'combined')]
            days=np.array([q['day'] for q in good])
            contrast=np.array([q['on']/q['off'] for q in good])-(1.05**2/(2.2**2-1.6**2))
            ref=m[days-START]
            for lag in range(-12,13):
                new=m[days-START+lag]
                ok=np.isfinite(new+ref)
                def corr(j,flux):
                    return spearmanr(contrast[j],flux[j]).statistic
                a,b=corr(ok,ref),corr(ok,new)
                r=dict(source=name,sample=sample,lag=lag,n=ok.sum(),rho_zero=a,rho_lag=b,delta=b-a)
                rows.append(r)
                if lag==shift:
                    years=(days-START)//365
                    diffs=[]
                    for yr in np.unique(years[ok]):
                        j=ok&(years!=yr)
                        diffs.append(corr(j,new)-corr(j,ref))
                    r['delta_jk']=np.std(diffs)*np.sqrt(len(diffs)-1)
                    # Diagnostic with a symmetric annual-difference null. Hypotheses
                    # post hoc; not independent of the plotted AGU data.
                    def z(v):
                        ranks=rankdata(v[ok])
                        return (ranks-ranks.mean())/ranks.std()
                    contrib=z(contrast)*(z(new)-z(ref))/ok.sum()
                    null=np.array([0.])
                    for yr in np.unique(years[ok]):
                        val=contrib[years[ok]==yr].sum()
                        null=np.r_[null-val,null+val]
                    r['p_sign']=np.mean(null>=b-a-1e-10)
                    print(name,sample,lag,ok.sum(),np.round([a,b,b-a,r['delta_jk']],3))
    dump('aperture_lag.csv',rows)


def lagscan(t,x,y):
    out={}
    for label,live in [('early',(t>=START)&(t<SPLIT)),('late',(t>=SPLIT)&(t<STOP))]:
        i=np.flatnonzero(live)[15:-15]
        r=[]
        for shift in range(-12,13):
            a,b=x[i+shift],y[i]
            ok=np.isfinite(a+b)
            r.append(np.corrcoef(a[ok],b[ok])[0,1] if ok.sum()>=50 else -1)
        out[label+'_lag']=int(np.argmax(r))-12
        out[label+'_r']=max(r)
        out[label+'_r0']=r[12]
        out[label+'_fixed']=r[out['early_lag']+12]
    return out


def filtered(x,e):
    return np.where((e>0)&(e<3*np.nanmedian(e[e>0])),x,np.nan)


BAT='https://swift.gsfc.nasa.gov/results/transients/'
# key: BAT name, values: position (Swift monitor roster) for the off-centre tests
NEIGHBORS={'weak/IGRJ11435-6109':(176.001,-61.127),'weak/H1145-619':(177.,-62.207),
           'EXO1657-419':(255.200,-41.6731),'4U1700-377':(255.987,-37.844)}
MATCH={
    '1E_1145.1-6141':['weak/1E1145.1-6141','weak/H1145-619','weak/IGRJ11435-6109'],
    'GX_349+2':['GX349p2','4U1700-377'],
    'XTE_J1701-407':['weak/XTEJ1701-407','EXO1657-419'],
    'Cen_X-3':['CenX-3'],'SMC_X-1':['SMCX-1'],'Cyg_X-3':['CygX-3'],
    'OAO_1657-415':['EXO1657-419'],'Vela_X-1':['VelaX-1'],'GX_301-2':['GX301-2'],
    '2S_0114+650':['weak/3A0114p650'],'1A_0535+262':['1A0535p262'],
    'GRO_J1008-57':['GROJ1008-57'],'H_1538-522':['H1538-522'],'XTE_J1855-026':['weak/XTEJ1855-026']}


def followup(names):
    lags,swift,targets=[],[],[]
    with open('peaks.csv') as file:
        peaks=list(csv.DictReader(file))
    for name in dict.fromkeys(r['source'] for r in peaks):
        d=np.loadtxt(C/(name+'.txt'),usecols=range(9))
        t=d[:,0]
        hard=filtered(d[:,5],d[:,6])
        bat=filtered(d[:,7],d[:,8])
        lags.append(dict(source=name,**lagscan(t,hard,bat)))
        if name=='Cyg_X-3':
            f=1/253.37226827430294 # previously selected BAT peak, not a blind test
            for j in [1,3,5,7]:
                a,b=[clean(t,d[:,j],d[:,j+1],l,u) for l,u in [(START,SPLIT),(SPLIT,STOP)]]
                h,s=fit(a,f)
                proj,angle=fit(b,f,h)
                n,pos,p=phase(b,f,h,np.random.default_rng(909))
                targets.append(dict(source=name,band={1:'GSC2-4',3:'GSC4-10',5:'GSC10-20',7:'BAT14-24'}[j],
                                    days=1/f,score=s,projection=proj,angle=angle,years=n,positive=pos,p_rot=p))
        for batname in MATCH.get(name,[]):
            fname=batname.split('/')[-1]+'.txt'
            path=Path('../bat_daily')/fname
            if not path.exists():
                path=get(C/('swift_'+fname),BAT+batname+'.lc.txt',b'# Swift-BAT daily')
            tt,y,e,q=np.loadtxt(path,usecols=[0,1,2,7]).T
            e[(q!=0)|(tt>61333)]=0
            assert np.all(tt==tt.astype(int)) and np.all(np.diff(tt)>0)
            paired=np.full(len(t),np.nan)
            ii=tt.astype(int)-int(t[0])
            take=(ii>=0)&(ii<len(t))
            paired[ii[take]]=filtered(y,e)[take]
            if name in TILES:
                for label,series in [('AGU-BAT',bat),('AGU-GSC',hard)]:
                    lags.append(dict(source=name+':'+label+' vs NASA',**lagscan(t,series,paired)))
            tt+=0.5 # treat official integer daily labels as UT date, compare at mid-bin
            all_bat=clean(tt,y,e,53414,61334)
            for r in peaks:
                if r['source']!=name or not r['p_bonf'] or float(r['p_bonf'])>=.05: continue
                if abs(float(r['period'])-72)<1: continue
                f=1/float(r['period'])
                h,_=fit(clean(t,d[:,3],d[:,4],START,SPLIT),f)
                info=dict(maxi_name=name,bat_name=batname,maxi_period=float(r['period_all']),
                          frozen_period=1/f,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),n=len(all_bat[0]))
                if batname in NEIGHBORS:
                    a,b=np.deg2rad(names[name][:2]);x,z=np.deg2rad(NEIGHBORS[batname])
                    info['distance_deg']=np.rad2deg(np.arccos(np.sin(b)*np.sin(z)+np.cos(b)*np.cos(z)*np.cos(a-x)))
                for label,l,u in [('pre',53414,START),('early',START,SPLIT),('late',SPLIT,STOP),('post',STOP,61334)]:
                    dat=clean(tt,y,e,l,u)
                    info[label+'_score']=fit(dat,f)[1]
                    info[label+'_projection'],info[label+'_angle']=fit(dat,f,h)
                info['score_all']=fit(all_bat,f)[1]
                if info['score_all']>=6:
                    info['period_bat'],info['jk_bat']=refine(all_bat,f)
                swift.append(info)
    dump('swift.csv',swift)
    dump('cygx3.csv',targets)
    dump('lags.csv',lags)
    strong=[r for r in lags if ':' not in r['source'] and min(r['early_r'],r['late_r'])>.25]
    print('lag exploratory',len(strong),'same nonzero',sum(r['early_lag']==r['late_lag']!=0 for r in strong))
    print('GSC starts',len(lags)-2*len(TILES),'BAT rechecks',len(swift))


if __name__ == '__main__':
    names = roster()
    if '--events' in sys.argv:
        events(names)
    else:
        run(names)
        followup(names)
