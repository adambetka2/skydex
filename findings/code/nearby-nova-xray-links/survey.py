#!/usr/bin/env python3
"""Historical optical novae versus 5XMM and CSC. Run from this directory."""
import re
import hashlib
import warnings
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.table import Table
from astropy.time import Time
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.spatial import cKDTree
from scipy.stats import chi2

CACHE = Path('cache')
CACHE.mkdir(exist_ok=True)
HOSTS = dict(M81=(148.888,69.065,0.55),M33=(23.462,30.66,0.9),M31=(10.685,41.269,1.8))
HASH = {}


def fetch(key,url,params=None):
    path = CACHE/key
    if not path.exists():
        r = requests.get(url,params=params,timeout=100)
        r.raise_for_status()
        if key.endswith('.vot') and not (b'QUERY_STATUS' in r.content and b'OVERFLOW' not in r.content and b'value="ERROR"' not in r.content):
            raise ValueError(r.text[:800])
        path.write_bytes(r.content)
    data = path.read_bytes()
    HASH[key] = hashlib.sha256(data).hexdigest()
    return data


def tap(key,q):
    data=fetch(key+'.vot','https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync',
               dict(QUERY=q,LANG='ADQL',REQUEST='doQuery',MAXREC=150000))
    return Table.read(BytesIO(data),format='votable').to_pandas().drop(columns='__row',errors='ignore')


def optical(host):
    html = fetch(host+'.html', f'https://www.mpe.mpg.de/~m31novae/opt/{host.lower()}/{host}_table.html')
    rows = [[re.sub(r'<[^>]+>|\s+','',c) for c in re.findall(r'<td[^>]*>(.*?)</td>',r,re.S)]
            for r in html.decode('latin1').split('<tr>')[2:]]
    assert len(rows) == {'M31':1257,'M33':62,'M81':249}[host]
    xrefs = {host+'N '+r[0]:r[17].strip(',') for r in rows}
    if host == 'M81':
        # The first character of M81N 2017-03a RA is an 'o' instead of zero.
        # M81N 2020-02a: missing decimal; MPE alias PNV J09554842+6907325.
        coords = [r[1].replace('o9:', '09:').replace(':4842+',':48.42+').split('+') for r in rows]
        ra,dec = zip(*coords)
        c=SkyCoord(list(ra),list(dec),unit=('hourangle','deg'))
        df = pd.DataFrame(dict(name=[host+'N '+r[0] for r in rows],jd=[float(r[4]) for r in rows],
                               ra_deg=c.ra.deg,dec_deg=c.dec.deg))
    else:
        dat=fetch('sdsu.csv' if host=='M31' else 'm33.csv',f'https://ashafter.sdsu.edu/{host.lower()}_nova_table.csv')
        df=pd.read_csv(BytesIO(dat))
    opt=df.loc[df.jd.between(2449718.5,2460676.49999),['name','jd','ra_deg','dec_deg']].copy()
    opt['mpe_xref']=opt.name.map(xrefs).fillna('n/a')
    opt['mjd']=opt.jd-2400000.5
    assert opt.name.is_unique and not opt.isna().any().any()
    opt['host']=host
    ra,dec,r=HOSTS[host]
    sep=SkyCoord(opt.ra_deg,opt.dec_deg,unit='deg').separation(SkyCoord(ra,dec,unit='deg'))
    return opt[sep.deg<r-0.02].sort_values('jd').reset_index(drop=True)


def xray(host,table):
    ra,dec,r=HOSTS[host]
    cols = ('name,ra,dec,error_ellipse_r0,significance,hardness_ratio_ms,hardness_ratio_hs,var_flag,conf_flag,acis_time,hrc_time'
            if table=='csc' else 'srcid,name,ra,dec,error_radius,n_contrib,obsid,time,dist_nn,sum_flag,ep_hr1,ep_hr2,ep_cts,ep_1_flux,ep_1_flux_error,ep_2_flux,ep_2_flux_error,'+
            ','.join(f'{c}_1_rate,{c}_1_rate_error,{c}_1_exposure' for c in ['pn','m1','m2']))
    q=f"select {cols} from {table} where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{dec},{r}))"
    x=tap(host+'-'+table,q)
    print(host,table,len(x))
    assert 100<len(x)<150000
    if table=='csc':
        assert x.name.is_unique
        return x.sort_values('name').reset_index(drop=True)
    s=x[x.n_contrib.notna()].copy().sort_values('srcid').reset_index(drop=True)
    v=x[x.n_contrib.isna()].copy().sort_values(['srcid','time']).reset_index(drop=True)
    assert s.srcid.is_unique and not v.duplicated(['srcid','obsid']).any()
    assert v.groupby('srcid').size().to_dict()==s.set_index('srcid').n_contrib.to_dict()
    return s,v


def load():
    opt={h:optical(h) for h in HOSTS}
    with ThreadPoolExecutor(3) as pool:
        tasks={(h,t):pool.submit(xray,h,t) for t in ['xmmstack','csc'] for h in HOSTS}
        for h in HOSTS:
            yield h,opt[h],tasks[h,'csc'].result(),*tasks[h,'xmmstack'].result()


N=1000
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'


def pairs(opt,x,rad):
    # Trial 0 is unshifted; match all pairs (not just the nearest).
    rng=np.random.default_rng(122026)
    theta=np.r_[0,rng.uniform(0,360,N)][:,None]*u.deg
    radius=np.r_[0,np.sqrt(rng.uniform(15**2,45**2,N))][:,None]*u.arcsec
    fields=opt.directional_offset_by(theta,radius)
    i,j,d,_=search_around_sky(fields.flatten(),SkyCoord(x.ra,x.dec,unit='deg'),rad*u.arcsec)
    return pd.DataFrame(dict(trial=i//len(opt),i=i%len(opt),j=j,arcsec=d.arcsec))


def classify(pairs,o,s,v,direction):
    # Exploratory rule formalized AFTER inspection. Flip chronology for negative control.
    p=pairs[['i','j']].drop_duplicates().copy()
    p['mjd']=o.mjd.to_numpy()[p.i]
    p['srcid']=s.srcid.to_numpy()[p.j]
    z=p.merge(v[['srcid','time','obsid','sum_flag','ep_hr1','ep_hr2','ep_1_flux','ep_1_flux_error','sn']],on='srcid')
    z['day']=direction*(z.time-z.mjd)
    pre=z[z.day<0].groupby(['i','j']).sn.max().rename('max_pre_sn')
    soft=z[z.day.between(90,3652.5)&(z.sn>=3)&(z.ep_hr1<0)]
    peak=soft.sort_values(['sn','time']).drop_duplicates(['i','j'],keep='last')
    nsoft=soft.groupby(['i','j']).size().rename('soft_visits')
    p=p.join(pre,on=['i','j']).join(nsoft,on=['i','j']).merge(peak.drop(columns=['mjd','srcid']),how='left',on=['i','j'])
    p['soft_visits']=p.soft_visits.fillna(0).astype(int)
    p['strong']=(p.sn>=5)&(p.ep_hr2<=-0.5)
    p['repeat']=p.strong&(p.soft_visits>=2)
    p['quiet_before']=p['repeat']&(p.max_pre_sn<3)
    return pairs.merge(p.drop(columns=['srcid','mjd']),on=['i','j'])


def survey():
    table=fetch('henze.tsv',VIZ+'?-source=J/A+A/563/A2/table9&-out.max=unlimited').decode()
    known={'M31N '+n for n in re.findall(r'^(\d{4}-\d{2}[a-z])\t',table,re.M)}
    assert len(known)==79
    ctr=[];optical_rows=[];cx=[];xm=[];visits=[]
    for h,o,c,s,v in load():
        opt=SkyCoord(o.ra_deg,o.dec_deg,unit='deg')
        o['henze14']=o.name.isin(known)
        o['other_opt_as']=opt.match_to_catalog_sky(opt,nthneighbor=2)[1].arcsec
        v['sn']=v.ep_1_flux/v.ep_1_flux_error.where(v.ep_1_flux_error>0)
        for t,cat,rs in [('CSC',c,[0.25,0.5,1,2,3]),('5XMM',s,[1,2,4,6])]:
            o[t+'_nearest_as']=opt.match_to_catalog_sky(SkyCoord(cat.ra,cat.dec,unit='deg'))[1].arcsec
            ps=pairs(opt,cat,rs[-1]); masks={'position':np.ones(len(ps),dtype=bool)}
            if t=='CSC':
                very_soft=(c.hardness_ratio_hs<-.9)&(c.hardness_ratio_ms<-.9)
                masks['very_soft']=very_soft.to_numpy()[ps.j]
            if t=='5XMM':
                rev=classify(ps[ps.trial==0],o,s,v,-1)
                ps=classify(ps,o,s,v,1)
                masks.update(soft=ps.soft_visits>0,strong=ps.strong,repeat=ps['repeat'],quiet_before=ps.quiet_before)
            for r in rs:
                for cut,keep in masks.items():
                    w=ps[(ps.arcsec<=r)&keep]; real=w[w.trial==0];ctrl=w[w.trial>0]
                    reverse=''
                    if t=='5XMM':
                        ok=rev.arcsec<=r
                        if cut=='soft':ok &= rev.soft_visits>0
                        elif cut!='position':ok &= rev[cut]
                        reverse=ok.sum()
                    ctr.append(dict(host=h,novae=len(o),catalog=t,sources=len(cat),radius_as=r,cut=cut,
                        real_pairs=len(real),real_novae=real.i.nunique(),real_sources=real.j.nunique(),
                        henze_novae=o.henze14.iloc[real.i.unique()].sum(),reverse_pairs=reverse,
                        trials=N,shift_nonempty=ctrl.trial.nunique(),shift_pairs=len(ctrl)))
            real=ps[ps.trial==0].sort_values(['i','arcsec'])
            left=o.iloc[real.i].reset_index(drop=True)
            right=cat.iloc[real.j].reset_index(drop=True).rename(columns={'name':'xray'})
            if t=='5XMM':
                for col in ['strong','repeat','quiet_before']:
                    o[col]=o.index.isin(real.loc[real[col],'i'])
                right=right[['srcid','xray','ra','dec','error_radius','dist_nn','n_contrib','sum_flag']].rename(columns={'sum_flag':'stack_flag'})
                if h!='M31':
                    a=v[v.srcid.isin(right.srcid)].merge(pd.concat([left[['name','mjd']],right[['srcid']]],axis=1),on='srcid',suffixes=('_xray','_opt'))
                    a['day']=a.time-a.mjd
                    a['date']=Time(a.time.to_numpy(),format='mjd').isot
                    visits.append(a.sort_values(['name_opt','time']))
            joined=pd.concat([left,real.drop(columns=['i','j','trial']).reset_index(drop=True),right],axis=1)
            (cx if t=='CSC' else xm).append(joined)
        print(h,'sources and visits:',len(s),len(v),v.obsid.nunique(),Time([v.time.min(),v.time.max()],format='mjd').iso)
        optical_rows.append(o)
    opt=pd.concat(optical_rows)
    print('Henze14 in optical list:',opt.henze14.sum())
    print('known with CSC or 5XMM position:',sum(opt.henze14&((opt.CSC_nearest_as<=3)|(opt['5XMM_nearest_as']<=6))))
    opt.to_csv('optical.csv',index=False)
    pd.concat(cx).to_csv('csc.csv',index=False)
    all_xmm=pd.concat(xm)
    all_xmm.to_csv('xmm.csv',index=False)
    pd.concat(visits).to_csv('visits.csv',index=False)
    controls=pd.DataFrame(ctr)
    controls.to_csv('controls.csv',index=False)
    print(controls[controls.radius_as.isin([3,6])].to_string(index=False))
    print(all_xmm.loc[all_xmm.strong,['name','arcsec','xray','obsid','day','sn','soft_visits','max_pre_sn','quiet_before','henze14']].to_string(index=False))
    return opt.set_index('name')


M31='M31N 2012-08a'
M81='M81N 2020-03b'
M33='M33N 2019-01a'
LATE='0904390101'
CORE={'0870900101','0870900201','0831590401','0831590201',LATE}
PPS='https://heasarc.gsfc.nasa.gov/FTP/xmm/data/rev0/{}/PPS/'


def pps(key):
    fetch(key,PPS.format(key[1:11])+key)
    return CACHE/key


def closeup(target,obsid,cam,band,pos,mjd,comparison):
    prefix='P'+obsid+cam
    data,h=fits.getdata(pps(prefix+f'IMAGE_{band}000.FTZ'),header=True)
    exp,he=fits.getdata(pps(prefix+f'EXPMAP{band}000.FTZ'),header=True)
    assert h['OBS_ID']==he['OBS_ID']==obsid and data.shape==exp.shape
    assert ['200:500','500:1000','1000:2000'][band-1] in h['SLCTEXPR']
    w=WCS(h); a,b=w.world_to_pixel(pos)
    assert np.allclose((a,b),WCS(he).world_to_pixel(pos))
    assert np.isclose(abs(w.wcs.cdelt[0])*3600,4)
    day=Time(h['DATE-OBS']).mjd-mjd
    y,x=np.indices(data.shape)
    r=np.hypot(x-a,y-b)*4
    src=r<15;ann=(r>=25)&(r<40)
    def exposure(sel):return exp[sel].astype(float).sum()
    row=dict(target=target,obsid=obsid,date=h['DATE-OBS'],day=day,cam=cam,filter=h['FILTER'],band=band,
             coverage='none',phase='before' if day<0 else 'late' if obsid==LATE else 'active')
    if not exposure(src)>0 or not exposure(ann)>0:return row
    alpha=exposure(src)/exposure(ann)
    on=data[src].sum();off=data[ann].sum()
    med=np.median(exp[src]);net=on-off*alpha;err=np.sqrt(on+off*alpha**2)
    row.update(coverage='partial' if np.min(exp[src])<0.5*np.max(exp[src]) else 'good',
               on=on,off=off,bg=off*alpha,net=net,net_error=err,core8=data[r<8].sum(),
               core8_bg=off*exposure(r<8)/exposure(ann),median_s=med,mean_s=exp[src].mean(),
               center_s=exp[int(round(float(b))),int(round(float(a)))])
    if med>0:
        row.update(rate_ks=net*1000/med,rate_error=err*1000/med,
                   gross95_ks=0.5*chi2.ppf(.95,2*(on+1))*1000/med)
    if comparison is not None and obsid in CORE:
        # Persistent soft source ~81 arcsec away as a separate recovery check.
        c,d=w.world_to_pixel(comparison)
        rc=np.hypot(x-c,y-d)*4
        out=(rc>=25)&(rc<40)
        if exposure(out)>0 and exposure(rc<15)>0:
            row.update(comparison_on=data[rc<15].sum(),comparison_bg=data[out].sum()*exposure(rc<15)/exposure(out))
    return row


def pn_check(target,obsid,cam,pos,mjd):
    # Separate reduction: stricter flags, no PPS optimized flare-GTI, unbinned positions.
    path=pps(f'P{obsid}{cam}PIEVLI0000.FTZ')
    d,h=fits.getdata(path,1,header=True)
    assert h['OBS_ID']==obsid and h['INSTRUME']=='EPN' and d.names[5:7]==['X','Y']
    w=WCS(h,keysel=['pixel'],colsel=[6,7]); scale=abs(w.wcs.cdelt[0])*3600
    assert np.isclose(scale,0.05)
    a,b=w.all_world2pix([[pos.ra.deg,pos.dec.deg]],1)[0]
    mask=(d['PI']>200)&(d['PI']<=500)&(d['FLAG']==0)&(d['PATTERN']==0)&(d['RAWY']>12)
    e=d[mask];x=(e['X']-a)*scale;y=(e['Y']-b)*scale
    r=np.hypot(x,y);src=r<15;ann=(r>=25)&(r<40)
    first=e['TIME']<(h['TSTART']+h['TSTOP'])/2
    area=15**2/(40**2-25**2)
    # Alternative flare veto, independent of the pipeline GTI and soft light curve.
    # Complete 100 s bins only; report counts, not exposure-corrected rates.
    edges=np.arange(h['TSTART'],h['TSTOP'],100.)
    hard=(d['PI']>10000)&(d['PI']<=12000)&(d['PATTERN']==0)&(d['FLAG']==0)
    quiet=np.histogram(d['TIME'][hard],bins=edges)[0]<40
    b=np.searchsorted(edges,e['TIME'],side='right')-1
    screened=(b>=0)&(b<len(quiet))&quiet[b.clip(0,len(quiet)-1)]
    offset=[int((np.hypot(x-45*np.sin(t),y-45*np.cos(t))<15).sum()) for t in np.arange(8)*np.pi/4]
    return dict(target=target,obsid=obsid,day=Time(h['DATE-OBS']).mjd-mjd,date=h['DATE-OBS'],
                on=src.sum(),off=ann.sum(),bg=ann.sum()*area,
                quiet_bins=quiet.sum(),total_bins=len(quiet),screen_on=(src&screened).sum(),
                screen_bg=(ann&screened).sum()*area,screen_core8=((r<8)&screened).sum(),
                first=(src&first).sum(),first_bg=(ann&first).sum()*area,
                second=(src&~first).sum(),second_bg=(ann&~first).sum()*area,
                core8=(r<8).sum(),raw_pixels=len(set(zip(e['RAWX'][src],e['RAWY'][src],e['CCDNR'][src]))),
                median_eV=np.median(e['PI'][src]),mean_east_as=-x[src].mean(),mean_north_as=y[src].mean(),
                max_of_8=max(offset),offset_counts=' '.join(map(str,offset)))


def follow(opt):
    warnings.filterwarnings('ignore',category=FITSFixedWarning)
    visits=pd.read_csv('visits.csv',dtype={'obsid':str})
    x=pd.read_csv('xmm.csv').set_index('name')
    comparison=SkyCoord(x.at['M81N 2001-01g','ra'],x.at['M81N 2001-01g','dec'],unit='deg')
    assert set(opt.index[opt.quiet_before])=={M81,M33}
    # One later XMM pointing not in the discovery catalog; test at fixed optical coords.
    late=tap('M81-late',"select obsid,name,ra,dec,time,mos1_time,mos2_time,pn_time,pn_mode,mos2_mode,mos1_mode,pps_flag,status,public_date from xmmmaster where time>60000 and 1=contains(point('ICRS',ra,dec),circle('ICRS',149.04367,69.04092,0.25))")
    assert LATE in set(late.DataLinkID) and LATE not in set(visits.obsid)
    jobs=[];pn=[]
    for name in [M81,M33]:
        o=opt.loc[name];pos=SkyCoord(o.ra_deg,o.dec_deg,unit='deg')
        ids=visits.loc[visits.name_opt==name,'obsid'].tolist()
        if name==M81:ids.append(LATE)
        else:ids=[obs for obs in ids if obs in CORE or obs in ('0650510201','0800350101','0800350201')]
        for obs in ids:
            listing=fetch(obs+'.html',PPS.format(obs)).decode()
            cams=sorted(set(re.findall(r'P'+obs+r'((?:PN|M[12])[US]\d{3})IMAGE_1000.FTZ',listing)))
            assert cams
            for cam in cams:
                for band in ([1,2,3] if obs in CORE else [1]):
                    jobs.append((name,obs,cam,band,pos,o.mjd,comparison if name==M81 else None))
                if obs in CORE and cam.startswith('PN'):pn.append((name,obs,cam,pos,o.mjd))
    with ThreadPoolExecutor(3) as pool:
        images=pd.DataFrame(pool.map(lambda args:closeup(*args),jobs))
    images.to_csv('images.csv',index=False)
    pn_rows=pd.DataFrame([pn_check(*args) for args in pn])
    pn_rows.to_csv('pn_events.csv',index=False)
    print(pn_rows.to_string(index=False))
    z=images[images.coverage!='none'].copy();z['camera']=z.cam.str[:2]
    sums=z.groupby(['target','phase','band','camera'])[['on','bg','core8','core8_bg']].sum()
    print(sums.round(2).to_string())
    print(z[(z.target==M81)&(z.camera=='PN')&(z.band==1)&(z.day>0)][['obsid','on','bg','net','median_s','rate_ks','rate_error','gross95_ks','comparison_on','comparison_bg']].to_string(index=False))
    combined=z.groupby(['target','phase','band'])[['on','bg','core8','core8_bg']].sum()
    print(combined.round(2).to_string())


def acis(opt):
    # Complementary CSC arm, not subject to the 90-day 5XMM threshold.
    csc=pd.read_csv('csc.csv')
    very_soft=csc[(csc.hardness_ratio_ms<-.9)&(csc.hardness_ratio_hs<-.9)&(csc.arcsec<=1)]
    print(very_soft[['name','xray','arcsec']].to_string(index=False))
    source=very_soft.loc[very_soft.name==M31,'xray'].item()
    assoc=tap('M31-201208-assoc',f"select detect_stack_id,region_id,match_type from cscassoc where name='{source}'")
    unique=assoc[assoc.match_type=='U'].iloc[0]
    query=f"select obsid from cscstobas where detect_stack_id='{unique.detect_stack_id}' and region_id={unique.region_id}"
    ids=tap('M31-201208-obs',query)
    assert 14196 in set(ids.obsid)
    cat=xray('M31','csc');sky=SkyCoord(cat.ra,cat.dec,unit='deg')
    # All ACIS visits within 9 arcmin in the near-outburst window; add three earlier stack members.
    log=tap('M31-window',"select obsid,time,exposure,detector from chanmaster where time between 56100 and 56600 and 1=contains(point('ICRS',ra,dec),circle('ICRS',10.74621,41.26994,0.15)) order by time")
    obsids=[13835,13836,13837]+log[log.detector.str.startswith('ACIS')].DataLinkID.astype(int).tolist()+[26421]
    out=[]
    for obs in obsids:
        target=M81 if obs==26421 else M31
        o=opt.loc[target];pos=SkyCoord(o.ra_deg,o.dec_deg,unit='deg')
        url=f'https://cxc.cfa.harvard.edu/cdaftp/byobsid/{obs%10}/{obs}/primary/'
        listing=fetch(f'acis{obs}.html',url).decode()
        files=sorted(set(re.findall(r'acisf\d+N\d+(?:_e[12])?_evt2.fits.gz',listing)))
        assert files
        for key in files:
            fetch(key,url+key)
            with fits.open(CACHE/key) as hd:
                evt=hd[1];d,h=evt.data,evt.header
                assert evt.verify_checksum()==1 and h['OBS_ID']==str(obs) and d.names[10:12]==['x','y']
                w=WCS(h,keysel=['pixel'],colsel=[11,12]);scale=abs(w.wcs.cdelt[0])*3600
                assert np.isclose(scale,.492)
                a,b=w.all_world2pix([[pos.ra.deg,pos.dec.deg]],1)[0]
                x=(d['x']-a)*scale;y=(d['y']-b)*scale;r=np.hypot(x,y)
                src=r<2;ann=(r>=4)&(r<10);soft=(d['energy']>=300)&(d['energy']<1000)
                hard=(d['energy']>=1000)&(d['energy']<7000);inside=src&soft
                # Smaller annulus avoids the center of a bright source 10.6 arcsec away.
                inner=(r>=3)&(r<7)
                first=d['time']<(h['TSTART']+h['TSTOP'])/2
                near=soft&(r<15)
                ctr=[int((np.hypot(x[near]-12*np.sin(t),y[near]-12*np.cos(t))<2).sum()) for t in np.arange(12)*np.pi/6]
                row=dict(target=target,file=key,obsid=obs,date=h['DATE-OBS'],day=Time(h['DATE-OBS']).mjd-o.mjd,
                         grating=h['GRATING'],live_s=h['EXPOSURE'],nearest_as=r.min(),soft=inside.sum(),
                         soft_ann=(soft&ann).sum(),hard=(src&hard).sum(),hard_ann=(ann&hard).sum(),
                         soft_ann3_7=(soft&inner).sum(),hard_ann3_7=(hard&inner).sum(),
                         soft_core1=(soft&(r<1)).sum(),hard_core1=(hard&(r<1)).sum(),
                         first=(first&inside).sum(),second=(~first&inside).sum(),offset_counts=' '.join(map(str,ctr)))
                if inside.any():
                    row.update(east_as=-x[inside].mean(),north_as=y[inside].mean(),median_eV=np.median(d['energy'][inside]),
                               span_chipx=np.ptp(d['chipx'][inside]),span_chipy=np.ptp(d['chipy'][inside]))
                if obs==14196 and '_e2_' in key:
                    # Blind density peaks on ACIS-S3; no nova coordinates supplied to the finder.
                    mask=soft&(d['ccd_id']==7);xy=np.c_[d['x'][mask],d['y'][mask]]
                    tree=cKDTree(xy);ns=tree.query_ball_point(xy,2/scale,return_length=True)
                    peaks=[]
                    for k in np.argsort(-ns):
                        if ns[k]<20:break
                        if all(np.linalg.norm(xy[k]-p)>5/scale for p in peaks):
                            peaks.append(xy[tree.query_ball_point(xy[k],2/scale)].mean(axis=0))
                    centers=SkyCoord(w.all_pix2world(peaks,1),unit='deg')
                    row.update(blind_peaks=len(peaks),blind_as=pos.separation(centers).arcsec.min(),
                               second_CSC_as=np.sort(pos.separation(sky).arcsec)[1])
                    print('Blind recovery',row)
                out.append(row)
    a=pd.DataFrame(out);a.to_csv('acis.csv',index=False)
    print(a.groupby(['target','grating','obsid'])[['live_s','soft','soft_ann','hard','hard_ann']].sum().round(1))


def neighbors(name,o):
    # Compare public catalogs at the optical location, keeping non-X-ray interlopers too.
    host=name.split('N ')[0];ra,dec=o.ra_deg,o.dec_deg
    center=SkyCoord(ra,dec,unit='deg')
    rows=[]
    def collect(catalog,identifier,r,d,info):
        sep=center.separation(SkyCoord(float(r),float(d),unit='deg')).arcsec
        rows.append(dict(target=name,catalog=catalog,identifier=identifier,ra=r,dec=d,arcsec=sep,info=info.rstrip()))
    for key,source,cols in [('Gaia','I/355/gaiadr3','Source,RA_ICRS,DE_ICRS,Gmag,Plx,pmRA,pmDE'),
                            ('4XMM','IX/69/xmm4d13s','4XMM,RA_ICRS,DE_ICRS,HR1,HR2,S,Nd')]:
        raw=fetch(host+'-'+key+'.tsv',VIZ,{'-source':source,'-c':f'{ra:.9f}+{dec:.9f}',
                     '-c.rs':'30','-out':cols,'-out.add':'_r','-out.max':'unlimited'}).decode()
        assert '#Name: '+source in raw and '#ERROR' not in raw
        for line in raw.splitlines():
            if re.match(r'^\s*\d+\.\d+\t',line):
                _,ident,r,d,*details=[x.strip() for x in line.split('\t')]
                collect(key,ident,r,d,'; '.join(details))
    for key,url in [('SIMBAD','https://simbad.cfa.harvard.edu/simbad/sim-tap/sync'),('NED','https://ned.ipac.caltech.edu/tap/sync')]:
        base=('SELECT TOP 250 b.main_id,b.ra,b.dec,b.otype,r.bibcode,r.title FROM basic AS b LEFT JOIN has_ref AS h ON b.oid=h.oidref LEFT JOIN ref AS r ON h.oidbibref=r.oidbib' if key=='SIMBAD' else 'SELECT TOP 250 b.prefname,b.ra,b.dec FROM NEDTAP.objdir AS b')
        q=base+f" WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra:.9f},{dec:.9f},0.003))"
        raw=fetch(host+'-'+key+'.csv',url,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
        assert b'ERROR' not in raw and b'ra,dec' in raw[:80],raw[:550]
        table=pd.read_csv(BytesIO(raw)).fillna('')
        assert 0<len(table)<250
        for ident,r,d,*details in table.itertuples(index=False,name=None):
            collect(key,ident,r,d,'; '.join(details))
    return rows


def known_checks(opt):
    with ThreadPoolExecutor(3) as pool:
        tasks=[pool.submit(neighbors,name,opt.loc[name]) for name in [M31,M33,M81]]
        refs=pd.DataFrame([row for task in tasks for row in task.result()])
    refs=refs.sort_values(['target','catalog','arcsec','info'])
    refs.to_csv('neighbors.csv',index=False)
    print(refs.groupby(['target','catalog']).head(1)[['target','catalog','identifier','arcsec']].to_string(index=False))


if __name__=='__main__':
    opt=survey()
    follow(opt)
    acis(opt)
    known_checks(opt)
    Path('inputs.sha256').write_text(''.join(f'{HASH[k]}  cache/{k}\n' for k in sorted(HASH)))
