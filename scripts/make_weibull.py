"""Draws the figure weibull.pdf (limiting adoption frontiers for supplier lower-tail exponents 0.5, 1, 2, 3)
and prints two checks. Needs NumPy, SciPy and Matplotlib."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import gammainc, gamma
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from math import exp, sqrt, pi

def phi(z): return exp(-z*z/2)/sqrt(2*pi)
def frontier(alpha,kappa,b=0):
    beta=1+1/alpha
    scale=beta*kappa**(-1/alpha)
    def vals(h):
        lo=max(-12,b-h)
        def terms(z):
            w=max(0,(z-b+h)/scale)
            a=w**alpha
            prob=-np.expm1(-a)
            mom=scale*gamma(1+1/alpha)*gammainc(1+1/alpha,a)
            return prob,(z-b)*prob-mom
        p=quad(lambda z:phi(z)*terms(z)[0],lo,12,epsabs=1e-10,epsrel=1e-8,limit=150)[0]
        v=quad(lambda z:phi(z)*terms(z)[1],lo,12,epsabs=1e-10,epsrel=1e-8,limit=150)[0]
        return p,v
    if b+scale*gamma(1+1/alpha)<=0: return 1.
    h=1.
    while vals(h)[1]>0: h*=2
    h=brentq(lambda h:vals(h)[1],0,h,xtol=1e-10)
    return vals(h)[0]

alphas=[.5,1,2,3]
kappas=np.geomspace(.035,60,125)
fig,ax=plt.subplots(figsize=(7.25,4.0))
for alpha in alphas:
    ax.plot(kappas,[frontier(alpha,k) for k in kappas],lw=2,label=fr'$\alpha={alpha:g}$')
ax.set_xscale('log'); ax.set_ylim(0,1.025); ax.set_xlim(kappas[0],kappas[-1]); ax.set_xlabel(r'Normalized competition $\kappa=ar_Ns_N^\alpha$'); ax.set_ylabel('Optimal limiting adoption'); ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1)); ax.grid(True,alpha=.18); ax.legend(loc='lower right',frameon=False,ncol=2); ax.spines[['top','right']].set_visible(False); fig.tight_layout(); fig.savefig('weibull.pdf',bbox_inches='tight'); plt.close(fig)
print('Checks, alpha=1 (normalization kappa = (r/sqrt(N))/sqrt(3)):')
for ratio in [.1,.5,1,2,5,10,20]: print(ratio,frontier(1,ratio/sqrt(3)))
for alpha in [.5,1,2,3,4]: print('alpha',alpha,'muV',(1+1/alpha)*gamma(1+1/alpha))
