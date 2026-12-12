"""Recompute the headline numbers from data.json. Needs numpy only."""
import json,os
import numpy as np
d=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'data.json')))
def fit(t,y,w,P,hs):
    A=np.array([np.ones_like(t)]+[f(2*np.pi*h*t/P) for h in hs for f in (np.cos,np.sin)]).T
    c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; return c,y-A@c
t,v,e=np.array(d['rv']['rows']).T
P=min(np.arange(230,232,.01),key=lambda p:((fit(t,v,1/e,p,[1])[1]/e)**2).sum()); c,r=fit(t,v,1/e,P,[1])
print(f"Giant's velocity: period {P:.2f} d, half-range {np.hypot(c[1],c[2]):.2f} km/s, chi2 {((r/e)**2).sum():.1f} for {len(t)} points (circular fit)")
tg,g,_=np.array(d['gaia_g']['rows']).T; w=np.ones_like(g)
P2=min(1/np.linspace(1/900,1/20,20000),key=lambda p:(fit(tg,g,w,p,[1])[1]**2).sum()); cg,rg=fit(tg,g,w,P2,[1])
print(f"Gaia brightness: best period {P2:.1f} d (half the orbit is {P/2:.1f}), explains {100*(1-rg.var()/g.var()):.0f}% of the variance")
p=np.linspace(0,1,20000)*P; vm=c[1]*np.cos(2*np.pi*p/P)+c[2]*np.sin(2*np.pi*p/P); c2,_=fit(tg,g,w,P,[2]); gm=c2[1]*np.cos(4*np.pi*p/P)+c2[2]*np.sin(4*np.pi*p/P)
conj=p[:-1][np.diff(np.sign(vm))!=0]; dim=p[1:-1][(gm[1:-1]>gm[:-2])&(gm[1:-1]>gm[2:])]
print('Stars lined up on days',np.round(conj,1),'; faintest on days',np.round(dim,1))
h,y,ey=np.array(d['tess_fold']['rows']).T; n=abs(h)<.5; o=(abs(h)>2)&(abs(h)<4)
print(f"Eclipse: {np.mean(y[o])-np.mean(y[n]):.2f} ppt deep, every {d['tess_period_days']:.7f} d")
m1,f=.826,1.072; m2=min(np.arange(.5,5,.001),key=lambda m:abs(m**3/(m1+m)**2-f)); print(f"Companion mass if it gives no light, for a {m1} solar-mass giant: {m2:.2f}")
