// Independent construction oracle: no production centrality, score, selection,
// phase-weight or heap functions are used to compute the expected choices.
#define main mcdsa_cli_main
#include "../src/mcdsa.cpp"
#undef main
#include <sstream>
#include <stdexcept>

static void require(bool ok, const string& msg) {
    if (!ok) throw runtime_error(msg);
}
struct Oracle {
    vector<int> white;
    vector<double> first, scores;
};
static Oracle evaluate(const Graph& g, const vector<int>& state) {
    int n = g.size(), covered = 0, degree_sum = 0;
    Oracle r{vector<int>(n), vector<double>(n), vector<double>(n)};
    for (int v = 0; v < n; ++v) {
        covered += state[v] != WHITE;
        degree_sum += g[v].size();
        double ratios = 0;
        for (int u : g[v]) {
            r.white[v] += state[u] == WHITE;
            ratios += double(g[v].size()) / double(g[u].size());
        }
        if (!g[v].empty()) r.first[v] = ratios * r.white[v] / double(g[v].size());
        // Independently check the algebraic definition at higher precision.
        long double exact = 0;
        for (int u : g[v]) exact += 1.L / g[u].size();
        exact *= r.white[v];
        require(fabsl(exact-r.first[v]) <= 1e-12L*(1+fabsl(exact)), "M1 formula");
    }
    double gamma = covered < int(.4*n) ? 1.8 : covered < int(.7*n) ? 1.4 : 1.1;
    double delta = covered < int(.4*n) ? 1. : covered < int(.7*n) ? .7 : .35;
    double lambda = .5*log1p(max(1., double(degree_sum)/n));
    for (int v = 0; v < n; ++v) {
        int pendant = 0, black = 0;
        for (int u : g[v]) {
            pendant += g[u].size() == 1;
            black += state[u] == BLACK;
        }
        r.scores[v] = .6*(r.first[v]*(1+lambda*r.white[v])) + .7*pendant
                    + gamma*r.white[v] + delta*black - (black == 0 ? 3. : 0.);
    }
    return r;
}
static vector<int> reference(const Graph& g) {
    NB_SUM.clear();
    int n = g.size(), covered = 0, threshold = 2;
    vector<int> state(n,WHITE), order, bn(n), degree(n), wd;
    vector<double> m1;
    for(int v=0;v<n;v++)degree[v]=g[v].size();
    // Only the observed arrays below use production functions.
    compute_all_centralities(g,degree,state,wd,m1);
    mt19937_64 rng(42); uniform_real_distribution<double> uni(0,1);
    auto r=evaluate(g,state);
    tuple<double,int,double> best{-1e300,-1,-1}; int seed=-1;
    for(int v=0;v<n;v++) {
        int pendant=0; for(int u:g[v])pendant+=g[u].size()==1;
        auto key=make_tuple(r.first[v],pendant,uni(rng));
        if(key>best){best=key;seed=v;}
    }
    int next=seed;
    while(next>=0) {
        order.push_back(next+1);
        vector<int> changed;
        if(state[next]==WHITE){changed.push_back(next);covered++;}
        state[next]=BLACK;
        for(int u:g[next])if(state[u]==WHITE){state[u]=GRAY;changed.push_back(u);covered++;}
        update_centralities(g,degree,state,wd,m1,changed);
        r=evaluate(g,state);
        require(wd==r.white,"white degrees");
        if(!RECOMPUTE_ALL_CENTRALITIES)require(m1==r.first,"incremental M1");
        if(covered==n)break;
        pair<double,int> winner{-1e300,-1};
        for(;;) {
            for(int v=0;v<n;v++)if(state[v]!=BLACK && r.white[v]>=threshold)
                winner=max(winner,make_pair(r.scores[v],v));
            if(winner.second>=0 || threshold==1)break;
            threshold=1;
        }
        require(winner.second>=0,"uncovered graph has no candidate");
        next=winner.second;
    }
    return order;
}
static size_t cases=0;
static void check(const Graph& g) {
    RECOMPUTE_ALL_CENTRALITIES=false;
    auto expected=reference(g);
    for(bool full:{false,true}) {
        RECOMPUTE_ALL_CENTRALITIES=full;
        ConstructionTrace trace;
        mcdsa(g,42,&trace);
        require(trace.selection_order==expected,"selection order vs independent scan, case "+to_string(cases));
    }
    ++cases;
}
int main() {
    ostringstream sink; auto previous=cout.rdbuf(sink.rdbuf());
    try {
        LOCAL_CHECK_SWITCH_SECONDS=0;
        check(read_edge_list("tests/fixtures/phase_transition16.csv"));
        // Exhaust all labelled connected simple graphs through five vertices.
        for(int n=2;n<=5;n++) {
            int edges=n*(n-1)/2;
            for(int mask=0;mask<(1<<edges);mask++) {
                Graph g(n); int bit=0;
                for(int u=0;u<n;u++)for(int v=u+1;v<n;v++,bit++)if(mask&(1<<bit)) {
                    g[u].push_back(v);g[v].push_back(u);
                }
                if(connected_components(g).size()==1)check(g);
            }
        }
        mt19937_64 random(20261121);
        for(int trial=0;trial<2000;trial++) {
            int n=6+random()%75;Graph g(n);
            auto add=[&](int u,int v){g[u].push_back(v);g[v].push_back(u);};
            for(int v=1;v<n;v++)add(v,random()%v);
            int density=trial%3==0?3:trial%3==1?15:65;
            for(int u=0;u<n;u++)for(int v=u+1;v<n;v++)if(random()%100<unsigned(density))add(u,v);
            for(auto& a:g){sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());}
            check(g);sink.str("");
        }
        // A sub-epsilon stale entry must never outrank a newer exact priority.
        vector<double> m1s(2);vector<int> wd(2,2),pb(2),bn(2,1),state(2,GRAY);
        ScoreContext ctx{m1s,wd,pb,bn,1,1};CandidateHeap heap;
        heap.build(ctx,state,2);
        m1s[1]=-1e-13;heap.push_if_eligible(ctx,state,1,2);
        require(heap.pop_best(state,wd,2)==0,"sub-epsilon stale priority");
        cout.rdbuf(previous);cout<<"PASS: "<<cases<<" graphs, both construction modes, per-step centralities, stale-priority regression\n";
    } catch(const exception& e) {cout.rdbuf(previous);cerr<<"FAIL: "<<e.what()<<"\n";return 1;}
}
