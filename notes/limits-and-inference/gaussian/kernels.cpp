// Simple undirected graphs. Input/output order is numpy.triu_indices(n,1).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

using i64 = int64_t;
struct Edge { uint16_t u, v; };

struct Random {
    std::mt19937_64 gen;
    explicit Random(uint64_t seed) : gen(seed) {}
    double uniform() { return (gen() >> 11) * 0x1.0p-53; }
    // Multiply-and-reject to avoid modulo bias.
    uint32_t index(uint32_t size) {
        uint64_t z = (gen() >> 32) * size;
        if (uint32_t(z) < size) {
            uint32_t threshold = (-size) % size;
            while (uint32_t(z) < threshold) z = (gen() >> 32) * size;
        }
        return z >> 32;
    }
};

inline i64 choose2(int d) { return d * (d - 1LL) / 2; }

// Insert a missing uv. Paths with uv in the middle have d_u*d_v choices,
// paths extending either end have sum_{x~u or x~v}(d_x-1) choices with
// multiplicity. Each common neighbor spoils one choice in each of 3 roles.
struct Counts {
    i64 w=0, t=0, h=0, p=0;
    i64 separate(i64 m) const { return (m-2)*w - 3*h - 2*p - 3*t; }
    Counts operator-(Counts b) const { return {w-b.w,t-b.t,h-b.h,p-b.p}; }
    void add(Counts b) { w+=b.w; t+=b.t; h+=b.h; p+=b.p; }
};

template<bool triangle, bool star, bool path>
struct Graph {
    int n;
    std::vector<int16_t> d, a;
    explicit Graph(int n) : n(n), d(n), a(triangle ? n*n : 0) {}
    void change(Edge e, int s) {
        d[e.u]+=s;
        d[e.v]+=s;
        if (triangle) a[n*e.u+e.v]=a[n*e.v+e.u]=(s>0);
    }
    Counts insert_cost(Edge e) const {
        int u=e.u, v=e.v, x=d[u], y=d[v];
        Counts z;
        z.w=x+y;
        if (star) z.h=choose2(x)+choose2(y);
        if (triangle) {
            const int16_t *r=&a[n*u], *s=&a[n*v];
            int common=0, sum=0;
            for (int j=0; j<n; ++j) {
                common+=r[j]*s[j];
                if (path) sum+=(r[j]+s[j])*d[j];
            }
            z.t=common;
            if (path) z.p=x*y+sum-x-y-3*common;
        }
        return z;
    }
};

// b = beta_P3, beta_K3, beta_K13, beta_P4, beta_P3+K2, beta_2K2.
// At fixed m the matching contributes only -beta_2K2 W/n^2 plus a constant.
template<bool triangle, bool star, bool path>
double swaps(int n, uint8_t *state, const double *b, uint64_t seed,
             int burn, int stride, int draws, i64 *out) {
    Random rng(seed);
    Graph<triangle,star,path> g(n);
    std::vector<Edge> yes, no;
    Counts total;
    int k=0;
    for (int u=0; u<n; ++u) for (int v=u+1; v<n; ++v) {
        Edge e{uint16_t(u),uint16_t(v)};
        if (state[k++]) {
            yes.push_back(e);
            total.add(g.insert_cost(e));
            g.change(e,1);
        } else no.push_back(e);
    }
    const int m=yes.size();
    double inv=1.0/n, bw=(b[0]-b[5]*inv)*inv;
    std::vector<double> accept(4*n+1);
    for (int i=-2*n; i<=2*n; ++i) accept[i+2*n]=std::exp(-bw*i);
    i64 accepted=0;
    for (int iter=-1; iter<draws; ++iter) {
        for (int j=0; j<(iter<0 ? burn : stride); ++j) {
            Edge &old=yes[rng.index(m)], &next=no[rng.index(no.size())];
            // Evaluate both changes on the graph with old removed. This
            // also handles proposals with one shared endpoint.
            g.change(old,-1);
            Counts delta=g.insert_cost(next)-g.insert_cost(old);
            double prob;
            if constexpr (!triangle && !star) prob=accept[delta.w+2*n];
            else {
                double df=bw*delta.w + inv*(b[1]*delta.t + inv*(b[2]*delta.h+
                          b[3]*delta.p + inv*b[4]*delta.separate(m)));
                prob=std::exp(-df);
            }
            if (rng.uniform()<prob) {
                total.add(delta);
                std::swap(old,next);
                if (iter>=0) ++accepted;
            }
            g.change(old,1);
        }
        if (iter>=0) {
            *out++=m;
            *out++=total.w;
            *out++=triangle ? total.t : -1;
            *out++=star ? total.h : -1;
            *out++=path ? total.p : -1;
            *out++=path ? total.separate(m) : -1;
        }
    }
    std::fill(state,state+n*(n-1)/2,0);
    for (auto e:yes) state[e.u*(2*n-1-e.u)/2+e.v-e.u-1]=1;
    return double(accepted)/(i64(stride)*draws);
}

extern "C" double kawasaki(int n, uint8_t *state, const double *b, uint64_t seed,
                           int burn, int stride, int draws, i64 *out) {
    if (b[3] || b[4]) return swaps<true,true,true>(n,state,b,seed,burn,stride,draws,out);
    if (b[1] && b[2]) return swaps<true,true,false>(n,state,b,seed,burn,stride,draws,out);
    if (b[1]) return swaps<true,false,false>(n,state,b,seed,burn,stride,draws,out);
    if (b[2]) return swaps<false,true,false>(n,state,b,seed,burn,stride,draws,out);
    return swaps<false,false,false>(n,state,b,seed,burn,stride,draws,out);
}

// One lexicographic scan of heat-bath updates preserves the Gibbs law.
// Given all other edges, the counts through uv are 1, r and M_without-r.
extern "C" double glauber(int n, uint8_t *state, const double *b, uint64_t seed,
                          int burn, int stride, int draws, i64 *out) {
    Random rng(seed);
    std::vector<int> d(n);
    int m=0, k=0;
    i64 w=0, flips=0;
    for (int u=0; u<n; ++u) for (int v=u+1; v<n; ++v)
        if (state[k++]) {
            w+=d[u]+d[v];
            ++d[u]; ++d[v]; ++m;
        }
    for (int iter=-1; iter<draws; ++iter) {
        for (int scan=0; scan<(iter<0 ? burn : stride); ++scan) {
            k=0;
            for (int u=0; u<n; ++u) for (int v=u+1; v<n; ++v) {
                int prev=state[k], r=d[u]+d[v]-2*prev;
                double df=b[0]+b[1]*r/n+b[2]*(m-prev-r)/(n*n);
                int y=rng.uniform()<1/(1+std::exp(df));
                int s=y-prev;
                state[k++]=y;
                m+=s; w+=r*s; d[u]+=s; d[v]+=s;
                if (iter>=0) flips+=(s!=0);
            }
        }
        if (iter>=0) {
            *out++=m;
            *out++=w;
        }
    }
    return double(flips)/(i64(stride)*draws*choose2(n));
}
