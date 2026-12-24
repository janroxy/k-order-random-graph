"""Orbit order is edge, wedge, triangle, star, path, wedge+edge, two and three matching."""
import csv
from math import comb, log, prod
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE / ".work"
ORB = ("K2", "P3", "K3", "K13", "P4", "P3+K2", "2K2", "3K2")
E = np.array([1, 2, 3, 3, 3, 3, 2, 3])
V = np.array([2, 3, 3, 4, 4, 5, 4, 6])
AUT = np.array([2, 2, 6, 6, 2, 4, 8, 48])
W = np.array([0, 1, 3, 3, 2, 1, 0, 0])
DIS = E*(E-1)//2-W
TRI = np.array([0, 0, 1, 0, 0, 0, 0, 0])
DESIGNS = {
    "D1": (-.6, .5, 0, 0, 0, 0, 0),
    "D2": (.8, 0, -.5, .1, 0, 0, 0),
    "D3": (-.8, 0, 0, 0, 0, 2, -4),
    "D4": (1.6, 0, 0, 0, 0, 0, 0),
    "D5": (-1, 0, 0, 0, 0, 8, 0),
    # Every orbit nonzero, including both kinds of disconnected triples.
    "CX": (.19, -.22, .16, -.11, .26, -.8, 1.1),
}


def phi2(beta, x):
    return -2*np.sum(beta*E/AUT*x**(E-1))


def parameters(name, rho):
    b = np.array((0.,)+DESIGNS[name])
    b[0] = phi2(b, rho) - log(rho/(1-rho))
    return b


def alpha(b):
    return float(np.sum(abs(b)*E*(E-1)/AUT)/2)


def D(b, p):
    return np.sum(b[1:]*W[1:]/AUT[1:]*p**(E[1:]-2))


def tau(b, p):
    return 1/(1+2*p*(1-p)*D(b, p))


def predictions(b, p):
    """Free-law limits derived in G2. Values outside D are extrapolations."""
    q = p*(1-p)
    h = -2*q*np.sum((E[1:]-1)*E[1:]*b[1:]/AUT[1:]*p**(E[1:]-2))
    t = tau(b,p)
    a = -2*q*D(b,p)
    c = -6*q*np.sum(TRI*b/AUT*p**(E-3))
    adj = q*(t-1)
    dis = 2*(q/(1-h)-q-2*adj)
    v_loss = V*(V-1)//2-1
    field = np.sum(2*b/AUT * (E*v_loss*p**(E-1)
                                - (E-2)*W*adj*p**(E-3)
                                - (E-3)*TRI*c*q*q*p**(E-4)))
    shift = (q*field+(1-2*p)*(2*a*a*t+q*c*c)/2)/(1-h)
    return dict(phi_prime=h, tau=t, adj_limit=adj, dis_limit=dis,
                mean_limit=shift, mean_abs_limit=abs(shift),
                qplus_limit=2*q*((1-p)*h-p)**2/(1-h),
                qminus_limit=2*q*(1-p-p*h)**2/(1-h))


def targets(b, n, m):
    N = comb(n, 2)
    p = m/N
    q = p*(1-p)
    t = tau(b, p)
    return N*(n-2)*p*p-2*N*q*q*D(b, p)*t, np.sqrt(N*n)*q*t


def connected(b, n, m):
    _, w, t, h, z, u, v, r = b
    return np.array([w-v/n+(m-2)*(u-r/n)/n**2, t-3*u/n**2+2*r/n**3,
                     h-3*u/n+2*r/n**2, z-2*u/n+r/n**2])


def falling(n, k):
    return prod(range(n-k+1, n+1))


def bounds(b, n):
    def bound(s, multiplicity, aut):
        return sum(abs(x)*aut*k*falling(n-s, int(v-s))/(4*a*n**int(v-2))
                   for x, k, v, a in zip(b, multiplicity, V, AUT) if k)
    return bound(3, W, 2), bound(4, DIS, 8)


def majorant(b):
    return np.sum(abs(b)*W/AUT)/2, 2*np.sum(abs(b)*DIS/AUT)


def johnson(n, r, s):
    """Coefficients of I,A1,A2 in the resolvent; r,s are actual off-diagonal entries."""
    N = comb(n, 2)
    u = 1/(1-2*(n-2)*r-comb(n-2, 2)*s)
    v = 1/(1-(n-4)*r+(n-3)*s)
    w = 1/(1+2*r-s)
    def val(k):
        return (u-w)/N+(v-w)*(k-4/n)/(n-2)
    return w+val(2), val(1), val(0)


def write(name, rows):
    with open(HERE/name, "w", newline="") as out:
        writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
