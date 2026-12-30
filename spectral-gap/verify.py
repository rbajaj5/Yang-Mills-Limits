"""Recheck the outputs, synthetic control, kernel and paper geometry."""
import math
from pathlib import Path
import numpy as np
import mpmath as mp
from analyze import targets, summary, read, strip, ratio, root
from frozen_control import strips, rates
from compact_bound import bounds, check_constants

def kernel_check():
    # Independent high-precision SU(2) heat-kernel Fourier sum versus image formula.
    mp.mp.dps=110
    for m in [4,6,8]:
        d=mp.mpf(8)/(m*m)
        def images(t):
            r=(2*mp.pi-t)/t*mp.exp(-8*mp.pi*(mp.pi-t)/d) if t>mp.pi/2 else 0
            return t/mp.sin(t)*mp.exp(-2*t*t/d)*(1-r)
        def series(t):
            return sum(j*mp.sin(j*t)*mp.exp(-d*j*j/8) for j in range(1,172))/mp.sin(t)
        for frac in ['0.0001','0.1','0.43','0.51','0.75','0.9','0.99']:
            t=mp.pi*mp.mpf(frac)
            factor=mp.sqrt(8*mp.pi/d)*2/d
            assert abs(series(t)/(images(t)*factor)-1)<mp.mpf('1e-24')

def check():
    mean,var,second=targets()
    assert abs(var-.124250207988202)<1e-12
    kernel_check()
    assert len(list((root/'runs').glob('*.tsv')))==12
    for p in sorted((root/'runs').glob('*.tsv')):
        a,hz=read(p.stem)
        assert 0.9<a[:,0].mean()<=1
        for j,v in [(1,mean),(3,var)]:
            assert abs(a[:,j].mean()-v)<4*a[:,j].std(ddof=1)/math.sqrt(len(a))
    mp.iv.dps=40
    check_constants(mp.iv)
    b=bounds(8,mp.iv)
    assert b['gap_upper']<mp.iv.mpf('2.27e-12')
    assert b['integral_lower']>mp.iv.mpf('6.03e9')
    for m in (4,6,8):
        _,r=strips(m)
        np.testing.assert_allclose(r[:,-1],[rates(m),2*rates(m),0],atol=.0002)
        assert (np.diff(r,axis=1)<1e-11).all()
    # Known one-mode spectrum. Trapezoid weights share a common scale factor.
    for rate in [1.,3.25,7.]:
        test=np.exp(-rate*np.arange(193)/128)
        np.testing.assert_allclose(ratio(strip(test,128)),rate,atol=1e-12)
    a,hz=read('8-2048-fine')
    c=a.mean(0)[3:]
    w,_,r,lo,hi,v=summary('8-2048-fine')
    assert np.all(np.diff(r[:6])<0)
    assert np.all(v[:7]==1)
    assert np.allclose(w,strip(c,hz))
    for k in range(6):
        x=np.linspace(0,150,17)
        y=102*c[16*k:16*k+17]/c[0]
        area=np.trapezoid(y,x)
        assert abs(area-150*102*w[k]*8/c[0])<1e-9
        print('strip',k,'area mm^2',round(area,3),'ideal mg',round(area*.08,3))
    print('verified')
if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Run without -O to keep checks enabled.")
    check()
