"""Read the replica summaries (no simulator required) and recompute the tables."""
from pathlib import Path
import csv
import math
import numpy as np
root = Path(__file__).resolve().parent

def targets():
    # Independent midpoint Haar quadrature for the heat-kernel disk and complement.
    t = (np.arange(1024)+.5)*np.pi/1024
    k = np.arange(1.,43.)[:,None]
    def sums(time, power):
        return (k**power*np.sin(k*t)*np.exp(-time*(k*k-1)/8)).sum(axis=0)
    weight = sums(2,1)*sums(6,-1)
    w = np.cos(t)
    mean, second = (np.dot(weight,w**i)/weight.sum() for i in (1,2))
    assert abs(mean-.4855092691277426)<1e-14
    return mean, second-mean**2, second

def read(key):
    a=np.loadtxt(root/'runs'/(key+'.tsv'))
    hz=128 if key.endswith(('fine', 'refine')) else 64
    assert a.shape==(72 if key.endswith('-fine') else 36,4+hz*3//2)
    assert np.isfinite(a).all()
    return a,hz

def strip(c,hz,h=.125):
    steps=int(h*hz)
    assert steps%2==0 and (c.shape[-1]-1)%steps==0
    # Integrate the piecewise linear interpolant. Adjacent strips share an endpoint.
    return (.5*(c[...,1:]+c[...,:-1])).reshape(*c.shape[:-1],-1,steps).sum(-1)/hz

def ratio(w):
    with np.errstate(divide='ignore',invalid='ignore'):
        z=np.where(w>0, w, np.nan)
        return 8*np.log(z[...,:-1]/z[...,1:])

def summary(key,B=10000):
    a,hz = read(key)
    w=strip(a[:,3:],hz)
    avg=w.mean(0)
    # Resample whole chains separately for each initialization.
    rng=np.random.default_rng(9731)
    k=len(a)//2
    f=rng.multinomial(k,[1/k]*k,size=(2,B))
    boot=(f[0]@w[::2]+f[1]@w[1::2])/len(a)
    br=ratio(boot)
    fraction=np.isfinite(br).mean(0)
    lo,hi=np.full(br.shape[1],np.nan),np.full(br.shape[1],np.nan)
    ok=fraction==1
    lo[ok],hi[ok]=np.quantile(br[:,ok],[.025,.975],axis=0)
    return avg,boot.std(0,ddof=1),ratio(avg),lo,hi,fraction

def write():
    mean,var,second=targets()
    print('SU2 stationary targets',mean,var,second)
    with (root/'diagnostics.csv').open('w',newline='') as diag,(root/'strip-rates.csv').open('w',newline='') as strips:
        dw,sw=csv.writer(diag),csv.writer(strips)
        dw.writerow('run chains acceptance W W_se W_identity_start W_Haar_start centered_second centered_second_se dirichlet dirichlet_se dirichlet_exact'.split())
        sw.writerow('run k strip_weight bootstrap_se next_strip_rate low95 high95 positive_pair_fraction'.split())
        for p in sorted((root/'runs').glob('*.tsv')):
            key=p.stem
            a,hz=read(key)
            m=int(key.split('-')[0])
            d=a.mean(0)
            e=a.std(0,ddof=1)/np.sqrt(len(a))
            target=m*(1-second)/2
            dw.writerow([key,len(a),d[0],d[1],e[1],a[::2,1].mean(),a[1::2,1].mean(),d[3],e[3],d[2],e[2],target])
            w,sd,r,lo,hi,valid=summary(key)
            for j in range(len(w)):
                sw.writerow([key,j,w[j],sd[j]]+([r[j],lo[j],hi[j],valid[j]] if j<len(r) else ['']*4))
            print(key, 'mean, var, energy/target',d[1],d[3],d[2]/target,'rates',r[:5].round(3))
            if hz==128:
                print(np.column_stack([w[:-1],sd[:-1],r,lo,hi,valid]))
                print('quadrature 1/64',ratio(strip(a.mean(0)[3::2],64)))
                print('initialization',ratio(strip(a[::2,3:].mean(0),128)),ratio(strip(a[1::2,3:].mean(0),128)))
if __name__=='__main__':
    write()
