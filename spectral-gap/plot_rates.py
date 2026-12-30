"""Rebuild the comparison plot from the recorded per-chain covariance data."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from analyze import summary

def draw():
    paper, ink, grey = '#FAFAF5', '#17323B', '#53666D'
    fig = plt.figure(figsize=(10, 5.65), facecolor=paper)
    ax = fig.add_axes([.095,.24,.86,.50],facecolor=paper)
    fig.text(.05,.905,'How quickly does the SU(2) loop forget its starting value?',
             size=17, weight='bold',color=ink)
    fig.text(.05,.835,'8 × 8 torus   ·   Total heat area 8   ·   Quarter-area square   ·   Strip width 1/8',
             size=12.5,color=grey)
    pairs=np.arange(7)
    for key, label, color, dx, mk in [
        ('8-2048-fine','72 chains   ·   step 1/2048','#166A70',-.055,'o'),
        ('8-4096-refine','36 chains   ·   step 1/4096','#7967AA',.055,'D')]:
        _,_,r,low,high,valid=summary(key)
        assert np.all(valid[:7]==1)
        ax.errorbar(pairs+dx, r[:7], yerr=[(r-low)[:7],(high-r)[:7]],
                    label=label, color=color, marker=mk, ms=6, capsize=4, lw=1.65)
    ax.set(xticks=pairs,xticklabels=[f'{k} / {k+1}' for k in pairs],
           ylim=(0,10),yticks=np.arange(0,11,2),xlim=(-.38,6.38))
    ax.legend(frameon=False,loc='upper right',labelcolor=ink,fontsize=11)
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#D8E0DA')
    ax.set_xlabel('Adjacent strip pair',fontsize=12,color=ink,labelpad=9)
    ax.set_ylabel('Effective decay rate',fontsize=12,color=ink,labelpad=8)
    ax.tick_params(labelsize=11,colors=grey,length=0,pad=6)
    fig.text(.05,.052,'Bars show pointwise 95% bootstrap intervals. The tail is too noisy to identify the spectral gap.',
             size=11,color=grey)
    fig.savefig(Path(__file__).with_name('rates.png'),dpi=170)
    plt.close(fig)

if __name__=='__main__':
    draw()
