"""Translate arXiv:2506.15159v1 and arXiv:1310.4526v2, with exact arithmetic."""
from fractions import Fraction


def differences(p, b, n):
    """Polynomial identities after clearing denominators. Inputs can be SymPy symbols."""
    q = p*(1-p)
    target = 1+b*q
    N = n*(n-1)/2

    # Fang et al. (1.1), (1.6), (1.7). Injective Hom(P3,G)=2W.
    # Their complement probability is 1-p, and s=1, e=2 for P3.
    a = -b/2
    den = 1-2*(1-p)*a*p
    sigma_num = N*n*p**2*(1-p)**2
    mu_num = N*(n-2)*p**2*den + 2*N*(1-p)**2*a*p**2
    # I3 sample variance has (n-1)*s^2 = 2*(W+M)-n*((n-1)*p)^2.
    s_num = 2*(mu_num+N*p*den)-n*((n-1)*p)**2*den

    # Mukherjee and Xu (1.1),(1.2),(1.7). n*omega1=-(n-1)*b
    # matches the W term exactly, theta tends to -b/4.
    t, theta = 2*p-1, -b/4
    num = 1-t**2
    mx_den = 1-theta*num
    return {
        "FLSW denominator": den-target,
        "FLSW variance / target = (n-1)/n":
            2*sigma_num*target**2 - (n-1)*n**2*q**2*den**2,
        "FLSW s^2 center / (n*q) = 1/target":
            s_num*target - n*(n-1)*q*den,
        "MX degree variance / (4*q) = 1/target":
            num*target - 4*q*mx_den,
        "MX CLT variance / (4*q)^2 = 2/target^2":
            2*num**2*target**2 - 2*(4*q)**2*mx_den**2,
    }


def check():
    # Degrees in p,b,n after clearing are at most 8,2,3 respectively.
    # Exact interpolation on a Cartesian grid also certifies each zero polynomial
    # on offline machines without SymPy. No floating point substitutions.
    for i in range(1, 10):
        for j in (-2, 0, 1):
            for k in range(5, 9):
                for name, diff in differences(*map(Fraction, (Fraction(i, 10), j, k))).items():
                    assert diff == 0, (name, diff)
    try:
        import sympy as sp
    except ModuleNotFoundError as e:
        if e.name != "sympy":
            raise
        return "Exact rational interpolation passed. SymPy unavailable"
    p, b, n = sp.symbols("rho beta_w n")
    for name, diff in differences(p, b, n).items():
        assert sp.expand(diff) == 0, name
    # Independently substitute into the unmodified ratios and take limits.
    omega1 = -b*(n-1)/n
    omega2 = -sp.Symbol("beta_1")-omega1/(n-1)
    assert sp.simplify(omega2+omega1/(n-1)+sp.Symbol("beta_1")) == 0
    q, t = p*(1-p), 2*p-1
    mx = (1-t**2)/(1-omega1*(1-t**2)/4)
    fang = n**2*(n-1)*p**2*(1-p)**2/(2*(1-2*(1-p)*(-b/2)*p)**2)
    assert sp.simplify(sp.limit(mx/(4*q), n, sp.oo)-1/(1+b*q)) == 0
    assert sp.simplify(sp.limit(fang/n**3, n, sp.oo)-q**2/(2*(1+b*q)**2)) == 0
    return f"SymPy {sp.__version__} and exact rational interpolation passed"


if __name__ == "__main__":
    print(check())
