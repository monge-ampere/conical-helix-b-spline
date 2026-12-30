"""Independent cubic conical-helix experiment, not a kernel implementation.
All routines in this file use binary64. Use enclose.py for rational bounds.
"""
from dataclasses import dataclass
from itertools import product
import math
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import solveh_banded

@dataclass(frozen=True)
class Case:
    R: float
    S: float
    H: float
    end: float
    eps: float
    start: float = 0.
    sign: int = 1

    def __post_init__(self):
        if (not all(math.isfinite(x) for x in (self.R,self.S,self.H,self.start,self.end,self.eps))
                or self.start >= self.end or self.eps <= 0 or abs(self.sign) != 1
                or min(self.rho(self.start),self.rho(self.end)) <= 0):
            raise ValueError('Require finite data, increasing turns, positive radius and tolerance.')

    def rho(self,t):
        return self.R + self.S*t

    def magnitude(self,t,k=4):
        w = 2*math.pi
        return w**(k-1)*np.hypot(w*self.rho(t),k*self.S)

    def exact(self,t,k=0):
        t = np.asarray(t,dtype=float)
        w = 2*np.pi*self.sign
        a = 1j*w
        phase = np.exp(a*(t-np.rint(t)))
        xy = self.rho(t)*a**k
        if k:
            xy += k*self.S*a**(k-1)
        xy = xy*phase
        z = self.H*t if k==0 else np.full_like(t,self.H if k==1 else 0.)
        return np.stack([xy.real,xy.imag,z],axis=-1)

    def grid(self, fraction=1., max_spans=1000000):
        if not 0 < fraction <= 1:
            raise ValueError('Bad budget')
        x,stop = (self.end,self.start) if self.S>0 else (self.start,self.end)
        nodes = [x]
        eta = self.eps*fraction
        while x!=stop:
            if len(nodes)>max_spans:
                raise OverflowError('Grid exceeds budget')
            m = self.magnitude(x)
            h = (384*eta/m)**0.25
            if not math.isfinite(h) or h <= 0:
                raise ArithmeticError('Step not representable')
            y = stop if abs(x-stop) <= h else x+math.copysign(h,stop-x)
            if abs(y-x)>abs(stop-x):
                y = stop
            for _ in range(16):
                if y==x:
                    raise ArithmeticError('Lost a parameter interval')
                if abs(y-x)**4*m/384 <= eta:
                    break
                y = math.nextafter(y,x)
            else:
                raise ArithmeticError('Cannot satisfy the local criterion')
            nodes.append(y)
            x = y
        return np.array(nodes[::-1] if self.S>0 else nodes)

def knots(t,D):
    counts = np.ones(len(t),dtype=int)
    counts[0] = counts[-1] = 4
    for j in D:
        if not 0<j<len(t)-1:
            raise ValueError('Only internal knots may be doubled')
        counts[j] = 2
    return np.repeat(t,counts)

def hermite(c,t):
    P,V = c.exact(t),c.exact(t,1)
    dv = np.diff(t)[:,None]/3
    q = np.empty((2*len(t),3))
    q[0],q[-1] = P[0],P[-1]
    q[1:-1:2] = P[:-1]+dv*V[:-1]
    q[2:-1:2] = P[1:]-dv*V[1:]
    return BSpline(knots(t,range(1,len(t)-1)),q,3,extrapolate=False)

def gauss(t):
    x,w = np.polynomial.legendre.leggauss(4)
    half = np.diff(t)[:,None]/2
    return (t[:-1,None]+half*(1+x)).ravel(),(w*half).ravel()

def fit(c,t,D=(),dense=False):
    """BJ clamping, free control points, 4 Gauss nodes per interval."""
    T = knots(t,D)
    Q = np.zeros((len(T)-4,3))
    Q[0],Q[-1] = c.exact(t[[0,-1]])
    Q[1] = Q[0]+np.diff(t[:2])[0]/3*c.exact(t[0],1)
    Q[-2] = Q[-1]-np.diff(t[-2:])[0]/3*c.exact(t[-1],1)
    if len(Q)>4:
        u,w = gauss(t)
        A = BSpline.design_matrix(u,T,3)
        Y = c.exact(u)-A@Q
        Af = A[:,2:-2].tocsr()
        if dense:  # independent small-case cross-check
            Q[2:-2] = np.linalg.lstsq(Af.toarray()*np.sqrt(w[:,None]),
                                      Y*np.sqrt(w[:,None]),rcond=None)[0]
        else:
            gram = (Af.T@Af.multiply(w[:,None])).tocsc()
            rhs = Af.T@(w[:,None]*Y)
            n = len(rhs)
            band = np.zeros((min(4,n),n))
            for i in range(len(band)):
                band[i,:n-i] = gram.diagonal(-i)
            Q[2:-2] = solveh_banded(band,rhs,lower=True)
    return BSpline(T,Q,3,extrapolate=False)

def error(c,b,u):
    return np.linalg.norm(b(u)-c.exact(u),axis=-1)

def objective(c,t,b):
    x,w = gauss(t)
    return float(w@error(c,b,x)**2)

def sample(c,t,b,points=129):
    x = np.linspace(t[:-1],t[1:],points,axis=1)
    r = error(c,b,x)/c.eps
    i,j = np.unravel_index(r.argmax(),r.shape)
    return float(r[i,j]),float(x[i,j])

def score(c,t,b):
    r = error(c,b,t)
    m = error(c,b,t[:-1]+np.diff(t)/2)
    return np.maximum(np.maximum(r[1:],r[:-1]),m)/c.eps

def plan(q,tau=.9):
    """Lexicographic DP. Internal knots 1..N-1. None = infeasible."""
    risky = np.asarray(q)>tau
    N = len(q)
    if N==0:
        raise ValueError('Empty grid')
    cost = {0:(0,0,0.)}
    prev = []
    for j in range(1,N):
        step,back = {},{}
        for x in (0,1):
            options = [((a+x,b+x*y,d-x*(q[j-1]+q[j])),y)
                       for y,(a,b,d) in cost.items() if x+y>=risky[j-1]]
            if options:
                step[x],back[x] = min(options)
        cost = step
        prev.append(back)
    end = [(v,x) for x,v in cost.items() if x>=risky[-1]]
    if not end:
        return None
    _,x = min(end)
    doubles = []
    for j in range(N-1,0,-1):
        if x:
            doubles.append(j)
        x = prev[j-1][x]
    return tuple(doubles[::-1])

def bounds(c,b,lo,hi):
    """Vectorized real-arithmetic formulas evaluated in ordinary floating point."""
    h = (hi-lo)[:,None]
    p0,p1 = b(lo)-c.exact(lo),b(hi)-c.exact(hi)
    d0,d1 = b(lo,nu=1)-c.exact(lo,1),b(hi,nu=1)-c.exact(hi,1)
    z = np.stack([p0,p0+h*d0/3,p1-h*d1/3,p1],axis=1)
    norm = lambda v: np.linalg.norm(v,axis=-1)
    mx = hi if c.S>0 else lo
    u4 = np.minimum(norm(z).max(axis=1),
                    np.maximum(norm(p0),norm(p1))+h[:,0]/4*np.maximum(norm(d0),norm(d1)))
    u4 += c.magnitude(mx)*h[:,0]**4/384
    E = np.array([[10,0,0,0],[4,6,0,0],[1,6,3,0],
                  [0,3,6,1],[0,0,6,4],[0,0,0,10]])/10
    p = -(E@z)
    mid = lo+h[:,0]/2
    m4 = h**4*c.exact(mid,4)/240
    m5 = h**5*c.exact(mid,5)/2400
    p[:,2] += m4-m5
    p[:,3] += m4+m5
    u6 = norm(p).max(axis=1)+c.magnitude(mx,6)*h[:,0]**6/23040
    return u4,u6

def adaptive(c,t,b,mode='U4',limit=10):
    lo,hi = t[:-1],t[1:]
    high = 0.
    for d in range(limit+1):
        m = lo+(hi-lo)/2
        lower = np.max(error(c,b,np.r_[lo,hi,m]))/c.eps
        if lower>1:
            return 'sample-fail',float(lower),d
        x,y = bounds(c,b,lo,hi)
        a = (x if mode=='U4' else np.minimum(x,y))/c.eps
        split = a>1
        high = max(high,float(np.max(a[~split],initial=0)))
        if not np.any(split):
            return 'numeric-pass',high,d
        lo,hi = np.r_[lo[split],m[split]],np.r_[m[split],hi[split]]
    return 'unresolved',float(np.max(a)),limit

CASES = {
    'fine256':Case(10,2,10,3,1e-6),
    'fine525':Case(10,3,10,3,6.28e-8),
    'coarse9':Case(10,3,10,3,1),
    'coarse5':Case(10,3,10,3,10),
    'reverse':Case(1,245.5158302770365,2.9256093475052616,1.3426966611748554,13.2007251150374),
    'alternate':Case(1,3.944496642671229,.1432890468818901,1.189826644494222,.06143290860888407),
    'ten':Case(10,10,10,10,1e-8),
    'inward':Case(12,-2,0,3,.0004,.1,-1)
}

if __name__=='__main__':
    for name,c in CASES.items():
        t=c.grid()
        b=fit(c,t)
        q=score(c,t,b)
        print(name,'N',len(t)-1,'all simple',sample(c,t,b),adaptive(c,t,b))
        if len(t)<=12:
            print('grid',t,'q',q,'D',plan(q))
            for D in ([plan(q)] if name.startswith('coarse') else
                      [(4,),(1,4)] if name=='reverse' else [(2,4)]):
                s=fit(c,t,D)
                print(D,'J',objective(c,t,s),'peak',sample(c,t,s,10001),adaptive(c,t,s))

