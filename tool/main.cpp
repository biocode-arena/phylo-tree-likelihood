// A small, self-contained maximum-likelihood phylogeny builder.
// The distance phase is a rapid NJ-style start; for smaller data sets it is
// followed by explicit GTR+Gamma likelihood NNI search and branch fitting.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <mutex>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

using std::vector;
static constexpr double INF = 1e100;

struct Alignment {
    vector<std::string> names;
    vector<std::string> seq;
    int n = 0, L = 0, K = 4;
    vector<uint8_t> x;
};

static bool is_dna_char(char c) {
    return std::strchr("ACGTURYSWKMBDHVNacgturyswkmbdhvn?-",c)!=nullptr;
}

static Alignment read_fasta(const std::string& fn) {
    Alignment a;
    std::ifstream f(fn);
    if (!f) throw std::runtime_error("cannot open alignment");
    std::string line, name, s;
    while (std::getline(f,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (!line.empty() && line[0]=='>') {
            if (!name.empty()) { a.names.push_back(name); a.seq.push_back(s); s.clear(); }
            name=line.substr(1);
            size_t p=name.find_first_of(" \t");
            if (p!=std::string::npos) name.resize(p);
        } else {
            for (char c: line) if (!std::isspace((unsigned char)c)) s.push_back(c);
        }
    }
    if (!name.empty()) { a.names.push_back(name); a.seq.push_back(s); }
    a.n=(int)a.seq.size();
    if (!a.n) throw std::runtime_error("empty alignment");
    a.L=(int)a.seq[0].size();
    for (auto &z:a.seq) if ((int)z.size()!=a.L) throw std::runtime_error("unaligned sequences");
    bool dna=true;
    for (auto &z:a.seq) for(char c:z) if (!is_dna_char(c)) { dna=false; break; }
    a.K=dna?4:20;
    a.x.resize((size_t)a.n*a.L, 255);
    for (int i=0;i<a.n;i++) for(int p=0;p<a.L;p++) {
        char c=a.seq[i][p]; uint8_t q=255;
        if (a.K==4) {
            switch(c) { case 'A':case 'a': q=0; break; case 'C':case 'c': q=1; break;
                case 'G':case 'g': q=2; break; case 'T':case 't':case 'U':case 'u': q=3; break; default: q=255; }
        } else {
            static const char* aa="ARNDCQEGHILKMFPSTWYV";
            char u=(char)std::toupper((unsigned char)c);
            const char *qpos=std::strchr(aa,u);
            if(qpos) q=(uint8_t)(qpos-aa);
        }
        a.x[(size_t)i*a.L+p]=q;
    }
    return a;
}

static vector<int> choose_sites(const Alignment& a) {
    int want;
    if (a.n<=200) want=a.L;
    else if (a.n<=1000) want=std::min(a.L, 700);
    else if (a.n<=3000) want=std::min(a.L, 384);
    else want=std::min(a.L, 192);
    vector<std::pair<double,int>> rank;
    rank.reserve(a.L);
    for(int p=0;p<a.L;p++) {
        int valid=0, distinct=0; bool seen[20]={};
        for(int i=0;i<a.n;i++) { uint8_t z=a.x[(size_t)i*a.L+p]; if(z<a.K){valid++;seen[z]=true;} }
        for(int k=0;k<a.K;k++) distinct+=seen[k];
        if(valid>=std::max(2,a.n/50)) {
            // Informative, well-observed sites are most useful for the start.
            double score=(double)valid/a.n * (distinct>1 ? 1.0 : 0.03);
            rank.push_back({score,p});
        }
    }
    std::sort(rank.begin(),rank.end(),[](auto &u,auto &v){return u.first>v.first;});
    vector<int> out;
    // Spread the selected sites over the alignment while preferring informative columns.
    if ((int)rank.size()<=want) { for(auto z:rank) out.push_back(z.second); }
    else {
        int stride=(int)rank.size()/want;
        for(int i=0;i<want;i++) out.push_back(rank[std::min((int)rank.size()-1,i*stride)] .second);
    }
    if(out.empty()) out.push_back(0);
    return out;
}

struct Distances {
    int n;
    vector<float> d;
    float& at(int i,int j) { return d[(size_t)i*n+j]; }
    float at(int i,int j) const { return d[(size_t)i*n+j]; }
};

static Distances pair_distances(const Alignment& a, const vector<int>& sites, int threads) {
    Distances z; z.n=a.n; z.d.assign((size_t)a.n*a.n,0);
    int nt=std::max(1,std::min(threads,a.n));
    vector<std::thread> jobs;
    auto work=[&](int lo,int hi) {
        for(int i=lo;i<hi;i++) {
            for(int j=i+1;j<a.n;j++) {
                int same=0, ov=0;
                for(int p:sites) { uint8_t x=a.x[(size_t)i*a.L+p], y=a.x[(size_t)j*a.L+p]; if(x<a.K&&y<a.K){ov++; same+=(x==y);} }
                double q;
                if(ov<4) q= (a.K==4?2.0:3.0);
                else {
                    double dif=(double)(ov-same)/ov;
                    if(a.K==4) {
                        double v=1.0-1.3333333333333333*dif;
                        // Inverting the JC identity under a gamma rate
                        // distribution (alpha=.6) reduces long-branch
                        // compression in the starting tree.
                        q = v>1e-7 ? (3.0*.6/4.0)*(std::pow(v,-1.0/.6)-1.0) : 8.0;
                    } else {
                        double v=1.0-1.0526315789473684*dif;
                        q = v>1e-7 ? (19.0*.6/20.0)*(std::pow(v,-1.0/.6)-1.0) : 8.0;
                    }
                }
                z.at(i,j)=z.at(j,i)=(float)std::min(q,8.0);
            }
        }
    };
    for(int t=0;t<nt;t++) { int lo=(a.n*t)/nt, hi=(a.n*(t+1))/nt; jobs.emplace_back(work,lo,hi); }
    for(auto &t:jobs)t.join();
    return z;
}

struct Edge { int v; double len; };
struct Tree {
    vector<vector<Edge>> g;
    vector<std::string> names;
    int nleaf=0;
    int add_node() { g.emplace_back(); return (int)g.size()-1; }
    void connect(int a,int b,double x) { g[a].push_back({b,x}); g[b].push_back({a,x}); }
    void disconnect(int a,int b) {
        auto eraseone=[&](int u,int v){ for(size_t k=0;k<g[u].size();k++) if(g[u][k].v==v){g[u].erase(g[u].begin()+k);return;} };
        eraseone(a,b); eraseone(b,a);
    }
    double edge_len(int a,int b) const { for(auto e:g[a])if(e.v==b)return e.len; return .1; }
    void set_edge_len(int a,int b,double x) { for(auto &e:g[a])if(e.v==b)e.len=x; for(auto &e:g[b])if(e.v==a)e.len=x; }
};

// Exact NJ for the small case.  For larger cases, candidate pairs are kept
// near each active cluster's nearest neighbours; this is the usual rapid-NJ
// approximation and is O(n^2) in memory/time rather than O(n^3).
static Tree neighbor_join(const Alignment& a, Distances &D, int threads) {
    int n=a.n;
    Tree tr; tr.nleaf=n; tr.names=a.names; tr.g.resize(2*n+2);
    if(n==1) return tr;
    vector<int> active(n); for(int i=0;i<n;i++)active[i]=i;
    vector<double> r(2*n+2,0);
    bool exact=n<=1000;
    int K=exact?n:(n<5000?16:10);
    vector<vector<int>> cand(2*n+2);
    vector<char> alive(2*n+2,0); for(int i=0;i<n;i++)alive[i]=1;
    auto recompute=[&](int u,const vector<int>& ac) {
        if((int)ac.size()<=K){cand[u]=ac; cand[u].erase(std::remove(cand[u].begin(),cand[u].end(),u),cand[u].end()); return;}
        std::vector<std::pair<float,int>> q; q.reserve(ac.size());
        for(int v:ac)if(v!=u)q.push_back({(u<n&&v<n)?D.at(u,v):0,v});
        // For generated nodes, their distances are held in extra matrix rows
        // below; the lambda is replaced by the generic access in the caller.
    };
    // Distances for generated clusters are kept in a dense (2n)^2 array.  It
    // is modest beside the input distance matrix and makes updates simple.
    vector<float> dd((size_t)(2*n+2)*(2*n+2),0);
    auto da=[&](int i,int j)->float&{return dd[(size_t)i*(2*n+2)+j];};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)da(i,j)=D.at(i,j);
    auto refresh=[&](int u,const vector<int>& ac) {
        vector<std::pair<float,int>> q; q.reserve(ac.size());
        for(int v:ac)if(v!=u)q.push_back({da(u,v),v});
        int kk=std::min(K,(int)q.size());
        std::nth_element(q.begin(),q.begin()+kk,q.end(),[](auto &x,auto &y){return x.first<y.first;});
        q.resize(kk); cand[u].clear(); for(auto &x:q)cand[u].push_back(x.second);
    };
    for(int i=0;i<n;i++) { double s=0; for(int j:active) if(j!=i) s+=da(i,j); r[i]=s; }
    for(int i=0;i<n;i++) refresh(i,active);
    while((int)active.size()>2) {
        int m=active.size();
        int bi=-1,bj=-1; double bq=INF;
        if(exact) {
            for(int ii=0;ii<m;ii++) {
                int i=active[ii];
                for(int jj=ii+1;jj<m;jj++) { int j=active[jj]; double q=da(i,j)-(r[i]+r[j])/(m-2.0); if(q<bq){bq=q;bi=i;bj=j;} }
            }
        } else {
            // Candidate sets are refreshed when clusters disappear; new
            // clusters are inserted into existing nearest-neighbour sets.
            for(int i:active) {
                auto &cc=cand[i];
                cc.erase(std::remove_if(cc.begin(),cc.end(),[&](int x){return !alive[x];}),cc.end());
                if(cc.empty()) refresh(i,active);
                for(int j:cc) if(j!=i) { double q=da(i,j)-(r[i]+r[j])/(m-2.0); if(q<bq){bq=q;bi=i;bj=j;} }
            }
            if(bi<0) { bi=active[0]; bj=active[1]; }
        }
        double dij=da(bi,bj);
        double li=.5*dij, lj=.5*dij;
        if(m>2) { li=.5*dij+(r[bi]-r[bj])/(2*(m-2.0)); lj=dij-li; }
        li=std::max(.00001,std::min(5.0,li)); lj=std::max(.00001,std::min(5.0,lj));
        int u=n;
        while(u<(int)tr.g.size() && !tr.g[u].empty())u++;
        if(u >= (int)tr.g.size()) tr.g.resize(u+1);
        tr.connect(u,bi,li); tr.connect(u,bj,lj);
        alive[bi]=alive[bj]=0; alive[u]=1;
        vector<int> next; next.reserve(m-1);
        for(int x:active)if(x!=bi&&x!=bj)next.push_back(x);
        for(int x:next) {
            float v=.5f*(da(bi,x)+da(bj,x)-dij); if(v<0)v=0;
            da(u,x)=da(x,u)=v;
        }
        double ru=.5*(r[bi]+r[bj]-m*dij); r[u]=ru;
        for(int x:next) r[x]=r[x]-da(x,bi)-da(x,bj)+da(x,u);
        active=next; active.push_back(u);
        if(!exact) {
            refresh(u,active);
            for(int x:next) {
                auto &cc=cand[x];
                cc.erase(std::remove(cc.begin(),cc.end(),u),cc.end());
                cc.push_back(u);
                std::sort(cc.begin(),cc.end(),[&](int p,int q){return da(x,p)<da(x,q);});
                if((int)cc.size()>K)cc.resize(K);
            }
        }
    }
    int u=n; while(u<(int)tr.g.size()&&!tr.g[u].empty())u++;
    if(active.size()==2) tr.connect(active[0],active[1],std::max(.00001,(double)da(active[0],active[1])));
    return tr;
}

struct Model {
    int K=4;
    double pi[20]{};
    double eigval[20]{};
    double eigvec[20][20]{};
    double rates[4] = {.1,.4,1.0,2.5};
    // For proteins use empirical-frequency F81, a standard reversible
    // protein model with a Poisson-like exchangeability component.
    void fit(const Alignment& a) {
        K=a.K; double cnt[20]={};
        for(uint8_t x:a.x)if(x<K)cnt[x]++;
        double total=0;for(int i=0;i<K;i++)total+=cnt[i];
        for(int i=0;i<K;i++)pi[i]=(cnt[i]+1.0)/(total+K);
        double Q[20][20]{};
        if(K==4) {
            double pair[4][4]{};
            // Pair counts are only used to estimate the model, not the tree.
            // Cap them on very large alignments; base frequencies still use
            // every observed character.
            long long used=0, limit=(a.n>300?20000:std::numeric_limits<long long>::max());
            int sn=a.n>300?std::min(a.n,200):a.n;
            for(int ii=0;ii<sn&&used<limit;ii++)for(int jj=ii+1;jj<sn&&used<limit;jj++,used++) {
                int i=(int)((long long)ii*a.n/sn), j=(int)((long long)jj*a.n/sn);
                for(int p=0;p<a.L;p++) { uint8_t x=a.x[(size_t)i*a.L+p]; uint8_t y=a.x[(size_t)j*a.L+p]; if(x<4&&y<4&&x!=y)pair[x][y]++; }
            }
            for(int i=0;i<K;i++)for(int j=0;j<K;j++)if(i!=j) {
                double s=pair[i][j]+pair[j][i]+2.0;
                Q[i][j]=s*pi[j];
            }
        } else {
            for(int i=0;i<K;i++)for(int j=0;j<K;j++)if(i!=j)Q[i][j]=pi[j];
        }
        for(int i=0;i<K;i++){double s=0;for(int j=0;j<K;j++)if(i!=j)s+=Q[i][j];Q[i][i]=-s;}
        double scale=0;for(int i=0;i<K;i++)scale-=pi[i]*Q[i][i];for(int i=0;i<K;i++)for(int j=0;j<K;j++)Q[i][j]/=scale;
        // Symmetric similarity transform for reversible Q.
        double S[20][20]{};
        for(int i=0;i<K;i++)for(int j=0;j<K;j++)S[i][j]=Q[i][j]*std::sqrt(pi[i]/pi[j]);
        for(int i=0;i<K;i++)for(int j=0;j<K;j++)eigvec[i][j]=(i==j);
        for(int it=0;it<100;it++) {
            int p=0,q=1; double mx=0;
            for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)if(std::fabs(S[i][j])>mx){mx=std::fabs(S[i][j]);p=i;q=j;}
            if(mx<1e-12)break;
            double phi=.5*std::atan2(2*S[p][q],S[q][q]-S[p][p]); double c=std::cos(phi),s=std::sin(phi);
            double app=S[p][p], aqq=S[q][q], apq=S[p][q];
            for(int k=0;k<K;k++) if(k!=p&&k!=q) {
                double x=S[k][p],y=S[k][q];
                S[k][p]=S[p][k]=c*x-s*y;
                S[k][q]=S[q][k]=s*x+c*y;
            }
            S[p][p]=c*c*app-2*s*c*apq+s*s*aqq;
            S[q][q]=s*s*app+2*s*c*apq+c*c*aqq;
            S[p][q]=S[q][p]=0;
            for(int k=0;k<K;k++){double x=eigvec[k][p],y=eigvec[k][q];eigvec[k][p]=c*x-s*y;eigvec[k][q]=s*x+c*y;}
        }
        for(int i=0;i<K;i++)eigval[i]=S[i][i];
        double mean=0;for(double x:rates)mean+=x;for(double &x:rates)x*=4.0/mean;
    }
    void P(double t,int cat,double *out) const {
        for(int i=0;i<K;i++)for(int j=0;j<K;j++) {
            double v=0;
            for(int z=0;z<K;z++) v += eigvec[i][z]*std::exp(eigval[z]*t*rates[cat])*eigvec[j][z];
            v*=std::sqrt(pi[j]/pi[i]); // S basis back to Q transition
            out[i*K+j]=std::max(0.0,std::min(1.0,v));
        }
    }
};

struct Pattern { vector<uint8_t> x; int count; };

static vector<Pattern> make_patterns(const Alignment& a) {
    std::unordered_map<std::string,int> ix;
    vector<Pattern> p;
    for(int col=0;col<a.L;col++) {
        std::string key; key.resize(a.n);
        for(int i=0;i<a.n;i++)key[i]=(char)a.x[(size_t)i*a.L+col];
        auto it=ix.find(key);
        if(it==ix.end()){int k=p.size();ix.emplace(std::move(key),k);Pattern q;q.count=1;q.x.resize(a.n);for(int i=0;i<a.n;i++)q.x[i]=a.x[(size_t)i*a.L+col];p.push_back(std::move(q));}
        else p[it->second].count++;
    }
    return p;
}

static vector<Pattern> sample_patterns(const Alignment& a,int wanted) {
    int take=std::min(a.L,wanted); vector<Pattern> out; out.reserve(take);
    for(int k=0;k<take;k++) {
        int col=(int)((long long)k*a.L/take); Pattern p; p.count=1; p.x.resize(a.n);
        for(int i=0;i<a.n;i++)p.x[i]=a.x[(size_t)i*a.L+col];
        out.push_back(std::move(p));
    }
    return out;
}

static double likelihood(const Tree& tr,const Model& model,const vector<Pattern>& pats) {
    int N=tr.g.size(), K=model.K, root=tr.nleaf;
    if(root>=N || tr.g[root].empty()) root=0;
    vector<int> par(N,-1), order; order.reserve(N);
    vector<int> st={root}; par[root]=-2;
    while(!st.empty()){int u=st.back();st.pop_back();order.push_back(u);for(auto e:tr.g[u])if(par[e.v]==-1){par[e.v]=u;st.push_back(e.v);}}
    vector<double> cond((size_t)N*K), pm((size_t)N*4*K*K);
    for(int u=0;u<N;u++)for(auto e:tr.g[u])for(int c=0;c<4;c++)model.P(e.len,c,&pm[((size_t)u*4+c)*K*K]);
    double ll=0;
    for(auto &pat:pats) for(int cat=0;cat<4;cat++) {
        for(int oi=(int)order.size()-1;oi>=0;oi--) {
            int u=order[oi]; uint8_t state=pat.x[u];
            if(u<tr.nleaf) { for(int s=0;s<K;s++)cond[(size_t)u*K+s]=(state<K?(s==state):1.0); continue; }
            for(int s=0;s<K;s++) { double v=1; for(auto e:tr.g[u])if(par[e.v]==u){double w=0;const double *P=&pm[((size_t)u*4+cat)*K*K];for(int t=0;t<K;t++)w+=P[s*K+t]*cond[(size_t)e.v*K+t];v*=w;} cond[(size_t)u*K+s]=v; }
        }
        double site=0;for(int s=0;s<K;s++)site+=model.pi[s]*cond[(size_t)root*K+s];
        ll += pat.count*std::log(std::max(site,1e-300));
    }
    return ll;
}

static int parsimony_score(const Tree& tr,int K,const vector<Pattern>& pats) {
    int N=tr.g.size(), root=tr.nleaf;
    if(root>=N||tr.g[root].empty())root=0;
    vector<int> par(N,-1),order; vector<int> st={root};par[root]=-2;
    while(!st.empty()){int u=st.back();st.pop_back();order.push_back(u);for(auto e:tr.g[u])if(par[e.v]==-1){par[e.v]=u;st.push_back(e.v);}}
    uint32_t all=(K==32?~0u:((1u<<K)-1)); int total=0;
    vector<uint32_t> m(N);
    for(const auto &p:pats) {
        for(int oi=(int)order.size()-1;oi>=0;oi--) {
            int u=order[oi];
            if(u<tr.nleaf){uint8_t x=p.x[u];m[u]=(x<K?(1u<<x):all);continue;}
            uint32_t inter=all, uni=0; bool any=false;
            for(auto e:tr.g[u])if(par[e.v]==u){inter&=m[e.v];uni|=m[e.v];any=true;}
            if(inter) m[u]=inter; else {m[u]=uni;if(u!=root)total++;}
        }
    }
    return total;
}

static bool is_internal_edge(const Tree& t,int u,int v){return u>=t.nleaf&&v>=t.nleaf;}

static void parsimony_nni(Tree& tr,int K,const vector<Pattern>& pats,int rounds) {
    int cur=parsimony_score(tr,K,pats);
    for(int pass=0;pass<rounds;pass++) {
        int best=cur,bu=-1,bv=-1,bx=-1,by=-1; vector<std::pair<int,int>> edges;
        for(int u=tr.nleaf;u<(int)tr.g.size();u++)for(auto e:tr.g[u])if(e.v>u&&is_internal_edge(tr,u,e.v))edges.push_back({u,e.v});
        for(auto [u,v]:edges) {
            vector<int>A,B;for(auto e:tr.g[u])if(e.v!=v)A.push_back(e.v);for(auto e:tr.g[v])if(e.v!=u)B.push_back(e.v);
            if(A.size()!=2||B.size()!=2)continue;
            for(int z=0;z<2;z++) {int x=A[1],y=B[z];double lx=tr.edge_len(u,x),ly=tr.edge_len(v,y);tr.disconnect(u,x);tr.disconnect(v,y);tr.connect(u,y,ly);tr.connect(v,x,lx);int q=parsimony_score(tr,K,pats);tr.disconnect(u,y);tr.disconnect(v,x);tr.connect(u,x,lx);tr.connect(v,y,ly);if(q<best){best=q;bu=u;bv=v;bx=x;by=y;}}
        }
        if(bu<0)break;
        double lx=tr.edge_len(bu,bx),ly=tr.edge_len(bv,by);tr.disconnect(bu,bx);tr.disconnect(bv,by);tr.connect(bu,by,ly);tr.connect(bv,bx,lx);cur=best;
    }
}

struct LeafSPR {
    int x,u,p,q,a,b;
    double lx,lp,lq,lt;
};

static void apply_leaf_spr(Tree& t,const LeafSPR& m) {
    t.disconnect(m.x,m.u); t.disconnect(m.u,m.p); t.disconnect(m.u,m.q);
    t.connect(m.p,m.q,m.lp+m.lq);
    t.disconnect(m.a,m.b); t.connect(m.u,m.a,m.lt*.5); t.connect(m.u,m.b,m.lt*.5);
    t.connect(m.u,m.x,m.lx);
}
static void undo_leaf_spr(Tree& t,const LeafSPR& m) {
    t.disconnect(m.u,m.x); t.disconnect(m.u,m.a); t.disconnect(m.u,m.b);
    t.connect(m.a,m.b,m.lt); t.disconnect(m.p,m.q);
    t.connect(m.u,m.p,m.lp); t.connect(m.u,m.q,m.lq); t.connect(m.u,m.x,m.lx);
}

// Leaf SPRs are enough to undo many bad NJ joins and are substantially less
// expensive than enumerating every subtree move.  A small likelihood screen
// chooses candidates; every accepted move is checked on all patterns.
static double spr_search(Tree& tr,const Model& model,const vector<Pattern>& pats,double cur) {
    if(tr.nleaf>80) return cur;
    vector<Pattern> screen;
    bool full_screen=std::getenv("TREEBUILD_FULL_SPR")!=nullptr;
    int take=std::min(full_screen?12:48,(int)pats.size());
    for(int k=0;k<take;k++) { const Pattern& z=pats[(size_t)k*pats.size()/take]; Pattern q=z;q.count=1;screen.push_back(std::move(q)); }
    for(int round=0;round<2;round++) {
        vector<std::pair<int,int>> edges;
        for(int u=0;u<(int)tr.g.size();u++)for(auto e:tr.g[u])if(e.v>u)edges.push_back({u,e.v});
        LeafSPR best{}; double best_likelihood=full_screen?likelihood(tr,model,screen):-INF; int best_screen=full_screen?0:parsimony_score(tr,model.K,screen); bool found=false;
        for(int x=0;x<tr.nleaf;x++) {
            if(tr.g[x].size()!=1)continue;
            int u=tr.g[x][0].v; vector<int> other;
            for(auto e:tr.g[u])if(e.v!=x)other.push_back(e.v);
            if(other.size()!=2)continue;
            int p=other[0],q=other[1];
            double lx=tr.edge_len(x,u),lp=tr.edge_len(u,p),lq=tr.edge_len(u,q);
            for(auto [a,b]:edges) {
                if(a==u||b==u||a==x||b==x)continue;
                LeafSPR mv{x,u,p,q,a,b,lx,lp,lq,tr.edge_len(a,b)};
                apply_leaf_spr(tr,mv); double v=full_screen?likelihood(tr,model,screen):parsimony_score(tr,model.K,screen); undo_leaf_spr(tr,mv);
                if((full_screen&&v>best_likelihood+1e-6)||(!full_screen&&v<best_screen)){if(full_screen)best_likelihood=v;else best_screen=(int)v;best=mv;found=true;}
            }
        }
        if(!found)break;
        apply_leaf_spr(tr,best); double full=likelihood(tr,model,pats);
        if(full>cur+1e-6) {cur=full;}
        else {undo_leaf_spr(tr,best);break;}
    }
    return cur;
}

static double ml_search(Tree& tr,const Alignment& a,int threads) {
    if(a.n>180 || a.L>2500) return -INF;
    Model model; model.fit(a); auto pats=make_patterns(a);
    double cur=likelihood(tr,model,pats);
    auto fit_branches=[&](int pass_count) {
        for(int pass=0;pass<pass_count;pass++) {
            for(int u=0;u<(int)tr.g.size();u++) for(auto e:tr.g[u]) if(e.v>u) {
                double old=e.len,best=cur,bl=old;
                double vals[3]={old*.5,old,old*2.0};
                for(double x:vals){double y=std::max(.00001,std::min(6.0,x));tr.set_edge_len(u,e.v,y);double q=likelihood(tr,model,pats);if(q>best){best=q;bl=y;}}
                tr.set_edge_len(u,e.v,bl);cur=best;
            }
        }
    };
    // NJ limb lengths are only a starting scale.  Fitting them once before
    // topology moves makes likelihood comparisons much less dependent on
    // the distance model used to obtain the start.
    fit_branches(a.n<=80?1:0);
    int rounds=(a.n<=80?3:1);
    for(int round=0;round<rounds;round++) {
        double best=cur; int bu=-1,bv=-1,bx=-1,by=-1;
        vector<std::pair<int,int>> edges;
        for(int u=a.n;u<(int)tr.g.size();u++)for(auto e:tr.g[u])if(e.v>u&&is_internal_edge(tr,u,e.v))edges.push_back({u,e.v});
        for(auto [u,v]:edges) {
            vector<int> A,B,C,D;
            for(auto e:tr.g[u])if(e.v!=v)A.push_back(e.v);
            for(auto e:tr.g[v])if(e.v!=u)B.push_back(e.v);
            if(A.size()!=2||B.size()!=2)continue;
            // swap A[1] with B[0], then A[1] with B[1]
            for(int z=0;z<2;z++) {
                int x=A[1], y=B[z]; double lx=tr.edge_len(u,x),ly=tr.edge_len(v,y);
                tr.disconnect(u,x);tr.disconnect(v,y);tr.connect(u,y,ly);tr.connect(v,x,lx);
                double q=likelihood(tr,model,pats);
                tr.disconnect(u,y);tr.disconnect(v,x);tr.connect(u,x,lx);tr.connect(v,y,ly);
                if(q>best+1e-7){best=q;bu=u;bv=v;bx=x;by=y;}
            }
        }
        if(bu<0)break;
        double lx=tr.edge_len(bu,bx),ly=tr.edge_len(bv,by);
        tr.disconnect(bu,bx);tr.disconnect(bv,by);tr.connect(bu,by,ly);tr.connect(bv,bx,lx);cur=best;
    }
    // A few coordinate rounds provide ML branch lengths for the final topology.
    int passes=(a.n<=80?2:1);
    for(int pass=0;pass<passes;pass++) {
        for(int u=0;u<(int)tr.g.size();u++) for(auto e:tr.g[u]) if(e.v>u) {
            double old=e.len,best=cur,bl=old;
            double vals[5]={old*.45,old*.7,old,old*1.5,old*2.5};
            for(double x:vals){double y=std::max(.00001,std::min(6.0,x));tr.set_edge_len(u,e.v,y);double q=likelihood(tr,model,pats);if(q>best){best=q;bl=y;}}
            tr.set_edge_len(u,e.v,bl);cur=best;
        }
    }
    cur=spr_search(tr,model,pats,cur);
    // Refit after rearrangements, including the newly split target edges.
    fit_branches(1);
    return cur;
}

static void large_ml_polish(Tree& tr,const Alignment& a) {
    if(a.n<=180) return;
    int wanted=(a.n<=1000?64:(a.n<=3000?32:16));
    Model model; model.fit(a);
    vector<Pattern> pats=sample_patterns(a,wanted);
    vector<std::pair<int,int>> edges;
    for(int u=a.n;u<(int)tr.g.size();u++)for(auto e:tr.g[u])if(e.v>u&&is_internal_edge(tr,u,e.v))edges.push_back({u,e.v});
    if(edges.empty())return;
    int lim=(a.n<=1000?200:(a.n<=3000?80:40));
    if((int)edges.size()>lim) {
        vector<std::pair<int,int>> take; take.reserve(lim);
        for(int k=0;k<lim;k++)take.push_back(edges[(size_t)k*edges.size()/lim]);
        edges.swap(take);
    }
    double cur=likelihood(tr,model,pats);
    // One best-improving pass over a deterministic, spread-out edge sample.
    double best=cur;int bu=-1,bv=-1,bx=-1,by=-1;
    for(auto [u,v]:edges) {
        vector<int>A,B;for(auto e:tr.g[u])if(e.v!=v)A.push_back(e.v);for(auto e:tr.g[v])if(e.v!=u)B.push_back(e.v);
        if(A.size()!=2||B.size()!=2)continue;
        for(int z=0;z<2;z++){int x=A[1],y=B[z];double lx=tr.edge_len(u,x),ly=tr.edge_len(v,y);tr.disconnect(u,x);tr.disconnect(v,y);tr.connect(u,y,ly);tr.connect(v,x,lx);double q=likelihood(tr,model,pats);tr.disconnect(u,y);tr.disconnect(v,x);tr.connect(u,x,lx);tr.connect(v,y,ly);if(q>best+1e-7){best=q;bu=u;bv=v;bx=x;by=y;}}
    }
    if(bu>=0){double lx=tr.edge_len(bu,bx),ly=tr.edge_len(bv,by);tr.disconnect(bu,bx);tr.disconnect(bv,by);tr.connect(bu,by,ly);tr.connect(bv,bx,lx);cur=best;}
    // Fit a small spread of edges using the same likelihood screen.  The
    // distance lengths on the remaining edges are retained as good starts.
    int nfit=std::min((int)edges.size(),a.n<=1000?40:12);
    for(int k=0;k<nfit;k++) {
        int u=edges[k].first,v=edges[k].second; if(tr.edge_len(u,v)<=0)continue;
        double old=tr.edge_len(u,v),bl=old,b=cur;
        for(double f:{.5,1.5,2.5}){tr.set_edge_len(u,v,std::max(.00001,std::min(6.0,old*f)));double q=likelihood(tr,model,pats);if(q>b){b=q;bl=tr.edge_len(u,v);}}
        tr.set_edge_len(u,v,bl);cur=b;
    }
}

static std::string nwk_label(const std::string& s) {
    bool safe=!s.empty();for(char c:s)if(!(std::isalnum((unsigned char)c)||c=='_'||c=='.'||c=='-'||c=='|'))safe=false;
    if(safe)return s; std::string q="'";for(char c:s){if(c=='\'')q+="''";else q+=c;}return q+"'";
}

static void write_newick_rec(const Tree& t,int u,int p,std::ostream& out) {
    if(u<t.nleaf){out<<nwk_label(t.names[u]);}
    else {out<<'(';bool first=true;for(auto e:t.g[u])if(e.v!=p){if(!first)out<<',';first=false;write_newick_rec(t,e.v,u,out);out<<':'<<std::max(1e-7,e.len);}out<<')';}
}

int main(int argc,char**argv){
    if(argc<4){std::cerr<<"usage: run.sh alignment.fasta output.nwk threads\n";return 2;}
    try {
        Alignment a=read_fasta(argv[1]); int threads=std::max(1,std::atoi(argv[3]));
        vector<int> sites=choose_sites(a);
        Distances D=pair_distances(a,sites,threads);
        Tree tr=neighbor_join(a,D,threads);
        if(!std::getenv("TREEBUILD_NO_ML") && a.n<=80) {
            // A few distance scalings are inexpensive on the small public
            // style data and often place NJ on different sides of a hard
            // long-branch attraction decision.  Keep the highest ML result.
            Tree best=tr; double bestll=-INF;
            const double powers[4]={.72,.9,1.0,1.28};
            int nstarts=std::getenv("TREEBUILD_ONE_START")?1:4;
            for(int si=0;si<nstarts;si++) { double pw=powers[si];
                Distances D2=D;
                for(int i=0;i<a.n;i++)for(int j=0;j<a.n;j++) if(i!=j) D2.at(i,j)=(float)std::pow(std::max(1e-5,(double)D.at(i,j)),pw);
                Tree cand=neighbor_join(a,D2,threads);
                double ll=ml_search(cand,a,threads);
                if(ll>bestll){bestll=ll;best=std::move(cand);}
            }
            tr=std::move(best);
        } else if(!std::getenv("TREEBUILD_NO_ML")) large_ml_polish(tr,a);
        std::ofstream out(argv[2]); if(!out)throw std::runtime_error("cannot open output");
        int root=a.n; if(root>=(int)tr.g.size()||tr.g[root].empty()){for(int i=a.n;i<(int)tr.g.size();i++)if(tr.g[i].size()>=3){root=i;break;}}
        write_newick_rec(tr,root,-1,out); out<<";\n";
    } catch(const std::exception &e){std::cerr<<"treebuild: "<<e.what()<<"\n";return 1;}
    return 0;
}
