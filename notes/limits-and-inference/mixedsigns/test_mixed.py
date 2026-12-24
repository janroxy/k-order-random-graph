from itertools import combinations
import unittest
import numpy as np
from scipy.special import expit
from model import E, V, AUT, W, DIS, bounds, falling, johnson, majorant, parameters, predictions, alpha
from exact import copies, all_counts, influences
import simulate


class MixedTests(unittest.TestCase):
    def test_independent_limit(self):
        for p in (.3,.5):
            q = p*(1-p)
            b = np.zeros(len(E))
            b[0] = np.log((1-p)/p)
            result = predictions(b, p)
            for key in ("adj_limit", "dis_limit", "mean_limit", "phi_prime"):
                self.assertAlmostEqual(result[key], 0)
            self.assertAlmostEqual(result["qplus_limit"], 2*q*p**2)
            self.assertAlmostEqual(result["qminus_limit"], 2*q*(1-p)**2)

    def test_johnson(self):
        for n in (5,6,7):
            A = np.array(list(combinations(range(n), 2)))
            U = np.zeros((len(A), n))
            U[np.arange(len(A))[:, None], A] = 1
            I = np.eye(len(A))
            A1 = U@U.T-2*I
            A2 = 1-I-A1
            np.testing.assert_array_equal(A1@A1, 2*(n-2)*I+(n-2)*A1+4*A2)
            for x,y in ((.05,.02),(.02,0),(0,.03),(-.03,.01)):
                coeff = johnson(n,x,y)
                R = sum(z*m for z,m in zip(coeff,(I,A1,A2)))
                np.testing.assert_allclose(R, np.linalg.inv(I-x*A1-y*A2), atol=1e-14)
                if x>0:
                    self.assertGreater(coeff[0],1)

    def test_copies(self):
        for n in (5,6,7):
            edges, groups = copies(n)
            for j, masks in enumerate(groups):
                v = int(V[j])
                self.assertEqual(len(masks)*AUT[j], falling(n,v))
                for i, e in enumerate(edges):
                    hit = [m for m in masks if m >> i & 1]
                    self.assertEqual(len(hit)*AUT[j],2*E[j]*falling(n-2,v-2))
                    for f in range(i):
                        adj = bool(set(e)&set(edges[f]))
                        s, c = (3,2*W[j]) if adj else (4,8*DIS[j])
                        expected = c*falling(n-s,v-s) if c else 0
                        self.assertEqual(sum(m>>f & 1 for m in hit)*AUT[j],expected)

    def test_bounds_and_fields(self):
        if not (simulate.WORK/"kernels.so").exists():
            simulate.compile_lib()
        lib = simulate.load()
        n = 5
        edges, _, counts = all_counts(n)
        N = len(edges)
        for name in ("D1","D2","D3","D4","D5","CX"):
            b = parameters(name,.3)
            energy = (b*n**(2.-V))@counts
            C, A = influences(energy, edges, n)
            u,v = bounds(b,n)
            a,d = majorant(b)
            self.assertAlmostEqual(2*a+d/2,alpha(b))
            self.assertLessEqual(u,a/n+1e-15)
            self.assertLessEqual(v,d/n**2+1e-15)
            self.assertLessEqual(np.max(C-np.where(A,u,v)),1e-13)
            for k in range(1<<N):
                bits = 1 << np.arange(N)
                state = ((k & bits)>0).astype(np.uint8)
                p = expit(energy[k & ~bits]-energy[k | bits])
                obs = simulate.free(lib,n,state,b,0,-1,1,1)[0]
                ref = [counts[0,k], counts[1,k], (p@(1-state))/N, ((1-p)@state)/N]
                if max(abs(obs-ref)) > 2e-14:
                    self.fail((k,name,obs,ref))

    def test_three_matching_fields(self):
        # A three-edge matching first exists at n=6. Include the extreme
        # graphs and a reproducible selection of intermediate graphs.
        if not (simulate.WORK/"kernels.so").exists():
            simulate.compile_lib()
        lib = simulate.load()
        n = 6
        edges, _, counts = all_counts(n)
        N = len(edges)
        bits = 1 << np.arange(N)
        rng = np.random.default_rng(81469)
        masks = np.r_[0, (1 << N)-1, rng.choice(1 << N, 512, replace=False)]
        for name in ("D3", "CX"):
            b = parameters(name,.5)
            energy = (b*n**(2.-V))@counts
            for k in masks:
                state = ((k & bits)>0).astype(np.uint8)
                p = expit(energy[k & ~bits]-energy[k | bits])
                obs = simulate.free(lib,n,state,b,0,-1,1,1)[0]
                ref = [counts[0,k], counts[1,k], (p@(1-state))/N, ((1-p)@state)/N]
                if max(abs(obs-ref)) > 2e-14:
                    self.fail((k,name,obs,ref))

    def test_regression_identities(self):
        # The proof pair is distinct from the Metropolis sampler.
        n = 5
        edges, _, counts = all_counts(n)
        N = len(edges)
        A = np.array([[int(len(set(e)&set(f))==1) for f in edges] for e in edges])
        k = np.arange(1 << N)
        bits = 1 << np.arange(N)
        Y = ((k[:,None]&bits)>0).astype(float)
        M, W = counts[:2]
        p = .3
        X = Y-p
        R = X@A
        U = W-2*p*(n-2)*M+N*(n-2)*p*p
        np.testing.assert_allclose(U, (X*R).sum(1)/2, atol=1e-12)
        np.testing.assert_allclose((R**2).sum(1), (2*n-8)*(X**2).sum(1)
                                   +2*(n-6)*U+4*X.sum(1)**2, atol=1e-12)
        for name in ("D1","D2","D3","D4","D5","CX"):
            energy = (parameters(name,p)*n**(2.-V))@counts
            mass = np.exp(-energy)
            pi = expit(energy[k[:,None]&~bits]-energy[k[:,None]|bits])
            up = (1-Y)*pi/N
            down = Y*(1-pi)/N
            Qp, Qm = up.sum(1), down.sum(1)
            pp = (up*Qp[k[:,None]|bits]).sum(1)
            mm = (down*Qm[k[:,None]&~bits]).sum(1)
            # Verify the two-increase identity at every point-mass test.
            left = np.bincount(M, mass*pp)
            left = np.convolve(left, [1,-2,1])
            right = np.bincount(M, mass*(mm-2*Qp*Qm+pp), minlength=N+3)
            np.testing.assert_allclose(left, right, atol=2e-12)
            for e in range(N):
                for f in range(N):
                    if e == f:
                        continue
                    src = k[(Y[:,e]==1)&(Y[:,f]==0)]
                    middle = src ^ bits[e]
                    end = middle | bits[f]
                    np.testing.assert_allclose(mass[src]*down[src,e]*up[middle,f],
                                               mass[end]*down[end,f]*up[middle,e],rtol=2e-14)
                    np.testing.assert_allclose(U[end]-U[src],
                                               R[src,f]-R[src,e]-A[e,f],atol=2e-12)

    def test_conditional_kernel(self):
        if not (simulate.WORK/"kernels.so").exists():
            simulate.compile_lib()
        lib = simulate.load()
        _, _, counts = all_counts(6)
        for name in ("D1","D2","D3","D4","D5","CX"):
            b = parameters(name,.5)
            state = np.array([0,1,0]*5, dtype=np.uint8)
            coeff = np.r_[simulate.connected(b,6,5),0.,0.]
            for seed in range(12):
                data,_ = simulate.sampler.sample(lib,6,state,coeff,seed,0,10,1)
                k = sum(int(t)<<i for i,t in enumerate(state))
                used = data[0]>=0
                np.testing.assert_array_equal(data[0,used], counts[:6,k][used])


if __name__ == "__main__":
    unittest.main()
