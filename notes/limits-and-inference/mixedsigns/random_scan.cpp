// Reuse the earlier graph, local counts, RNG and Kawasaki routine unchanged.
#include "../gaussian/kernels.cpp"

template<bool tri, bool path>
struct Chain {
    Graph<tri,path,path> g;
    std::vector<Edge> ids;
    std::vector<uint8_t> present;
    double b[8];
    int m=0;
    i64 w=0;
    Chain(int n, const uint8_t* state, const double* beta):g(n) {
        const int v[]={2,3,3,4,4,5,4,6};
        for(int i=0;i<8;i++) b[i]=beta[i]*std::pow(double(n),2-v[i]);
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
            Edge e{uint16_t(i),uint16_t(j)};
            bool in=state[ids.size()];
            ids.push_back(e);
            present.push_back(in);
            if(in) {w+=g.d[i]+g.d[j]; g.change(e,1); m++;}
        }
    }
    // With e absent, adding it changes N_3K2 by the last bracket.
    double prob(Counts z) const {
        double f=b[0]+b[1]*z.w+b[6]*(m-z.w);
        if constexpr(tri) f+=b[2]*z.t;
        if constexpr(path) {
            f+=b[3]*z.h+b[4]*z.p+b[5]*(w+z.separate(m+1))
              +b[7]*(choose2(m)-w-(m-1)*z.w+2*z.t+2*z.h+z.p);
        }
        return 1/(1+std::exp(f));
    }
    double update(int k, Random* rng) {
        Edge e=ids[k];
        bool old=present[k];
        if(old) {
            g.change(e,-1); m--;
            w-=g.d[e.u]+g.d[e.v];
        }
        Counts z=g.insert_cost(e);
        double p=prob(z);
        bool in=rng ? rng->uniform()<p : old;
        if(in) {w+=z.w; g.change(e,1); m++;}
        present[k]=in;
        return old ? p-1 : p;
    }
    void run(uint64_t seed,int burn,int samples,int every,double* out) {
        Random rng(seed);
        int N=ids.size();
        for(int i=std::min(-burn,0);i<samples;i++){
            // Negative burn is reserved for the deterministic field unit test.
            if(burn>=0) for(int j=0;j<N;j++) update(rng.index(N),&rng);
            if(i<0) continue;
            *out++=m; *out++=w;
            double up=0, down=0;
            if(i%every==0) for(int j=0;j<N;j++) {
                double d=update(j,nullptr);
                up+=std::max(0.,d); down+=std::max(0.,-d);
            }
            *out++=up/N; *out++=down/N;
        }
    }
};

extern "C" void scan(int n,const uint8_t* state,const double* b,uint64_t seed,
                     int burn,int draws,int every,double* out) {
    if(b[3] || b[4] || b[5] || b[7])
        Chain<true,true>(n,state,b).run(seed,burn,draws,every,out);
    else if(b[2]) Chain<true,false>(n,state,b).run(seed,burn,draws,every,out);
    else Chain<false,false>(n,state,b).run(seed,burn,draws,every,out);
}
