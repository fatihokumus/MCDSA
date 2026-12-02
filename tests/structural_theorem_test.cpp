// Independent structural and deletion oracles; production graph validators are
// deliberately not used. Bit masks restrict this test to at most 63 vertices.
#define main mcdsa_cli_main
#include "../src/mcdsa.cpp"
#undef main
#include <sstream>
#include <stdexcept>

using Mask=uint64_t;
static void require(bool ok,const string& message) {
    if(!ok)throw runtime_error(message);
}
static vector<Mask> masks(const Graph& graph) {
    vector<Mask> result(graph.size());
    for(size_t v=0;v<graph.size();++v)
        for(int u:graph[v])result[v]|=Mask(1)<<u;
    return result;
}
static bool connected_mask(const vector<Mask>& neighbors,Mask selected) {
    if(!selected)return false;
    Mask reached=selected & -selected;
    for(;;){
        Mask next=reached;
        for(size_t v=0;v<neighbors.size();++v)
            if(reached&(Mask(1)<<v))next|=neighbors[v]&selected;
        if(next==reached)return reached==selected;
        reached=next;
    }
}
static bool is_cds(const vector<Mask>& neighbors,Mask selected) {
    if(!connected_mask(neighbors,selected))return false;
    Mask covered=selected;
    for(size_t v=0;v<neighbors.size();++v)
        if(selected&(Mask(1)<<v))covered|=neighbors[v];
    return covered==(Mask(1)<<neighbors.size())-1;
}
static Mask selected_mask(const vector<int>& result) {
    Mask selected=0;
    for(int v:result)selected|=Mask(1)<<(v-1);
    return selected;
}
static Mask black_mask(const vector<int>& colors) {
    Mask selected=0;
    for(size_t v=0;v<colors.size();++v)if(colors[v]==BLACK)selected|=Mask(1)<<v;
    return selected;
}
struct NullBuffer:streambuf {
    int overflow(int ch) override {return traits_type::not_eof(ch);}
};
int main() {
    NullBuffer buffer;auto original=cout.rdbuf(&buffer);
    size_t connected_graphs=0,special_graphs=0,pruning_checks=0,deletion_checks=0;
    try {
        LOCAL_CHECK_SWITCH_SECONDS=0;
        for(int n=1;n<=6;++n) {
            unsigned edge_count=n*(n-1)/2;
            for(unsigned bits=0;bits<(1u<<edge_count);++bits) {
                Graph graph(n);unsigned k=0;
                for(int v=0;v<n;++v)for(int u=v+1;u<n;++u,++k)
                    if(bits&(1u<<k)){graph[v].push_back(u);graph[u].push_back(v);}
                auto neighbors=masks(graph);Mask all=(Mask(1)<<n)-1;
                if(!connected_mask(neighbors,all))continue;
                ++connected_graphs;
                Mask result=selected_mask(mcdsa(graph,42,nullptr));
                require(is_cds(neighbors,result),"construction feasibility");
                Mask internal=0;bool special=n>=3;
                for(int v=0;v<n;++v)if(graph[v].size()!=1) {
                    internal|=Mask(1)<<v;
                    if(connected_mask(neighbors,all^(Mask(1)<<v)))special=false;
                }
                if(special) {
                    ++special_graphs;
                    require(result==internal,"Proposition 1 output");
                    // Every CDS contains I and differs only by selected leaves.
                    for(Mask start=internal;start<=all;++start)if((start&internal)==internal) {
                        require(is_cds(neighbors,start),"structural start is CDS");
                        vector<int> colors(n,GRAY);
                        for(int v=0;v<n;++v)if(start&(Mask(1)<<v))colors[v]=BLACK;
                        for(double switch_time:{0.,1e-300}) {
                            LOCAL_CHECK_SWITCH_SECONDS=switch_time;
                            require(black_mask(prune_set(graph,colors))==internal,"Proposition 1 pruning");
                            ++pruning_checks;
                        }
                        LOCAL_CHECK_SWITCH_SECONDS=0;
                    }
                }
                if(n<=5)for(Mask start=1;start<=all;++start)if(is_cds(neighbors,start)) {
                    vector<int> colors(n,GRAY);vector<char> in_set(n);
                    for(int v=0;v<n;++v)if(start&(Mask(1)<<v)){colors[v]=BLACK;in_set[v]=1;}
                    auto state=build_prune_state(graph,colors);
                    for(int v=0;v<n;++v)if(in_set[v]) {
                        bool domination=removal_keeps_domination(graph,state,v);
                        bool exact=domination&&neighbors_connected_exact(graph,in_set,v);
                        bool local=domination&&neighbors_connected_local(graph,in_set,v);
                        bool oracle=is_cds(neighbors,start^(Mask(1)<<v));
                        require(exact==oracle,"exact deletion equivalence");
                        require(!local||oracle,"local deletion safety");
                        ++deletion_checks;
                    }
                }
            }
        }
        // Exchange phase: every result is a CDS and never larger than the pruned set.
        size_t exchange_checks=0;
        for(int n=2;n<=6;++n) {
            unsigned edge_count=n*(n-1)/2;
            for(unsigned bits=0;bits<(1u<<edge_count);++bits) {
                Graph graph(n);unsigned k=0;
                for(int v=0;v<n;++v)for(int u=v+1;u<n;++u,++k)
                    if(bits&(1u<<k)){graph[v].push_back(u);graph[u].push_back(v);}
                auto neighbors=masks(graph);Mask all=(Mask(1)<<n)-1;
                if(!connected_mask(neighbors,all))continue;
                for(bool mode32:{false,true}) {
                    SWAP_32=mode32;
                    PipelineTrace trace;
                    Mask result=selected_mask(mcdsa(graph,42,nullptr,&trace,true));
                    require(is_cds(neighbors,result),"exchange feasibility");
                    require(__builtin_popcountll(result)<=trace.pruned_size,"exchange monotonicity");
                    ++exchange_checks;
                }
                SWAP_32=false;
            }
        }
        // A minimal CDS can be larger than a minimum CDS: pruning alone stops at
        // {1,2,4}; the exchange phase reaches the optimum {1,6}.
        Graph counter=read_edge_list("tests/fixtures/minimal_not_minimum7.csv");
        require(counter.size()==7,"counterexample fixture");
        auto neighbors=masks(counter);
        SWAP_ROUNDS=0;
        Mask result=selected_mask(mcdsa(counter,42,nullptr));
        SWAP_ROUNDS=20;
        require(result==((Mask(1)<<0)|(Mask(1)<<1)|(Mask(1)<<3)),"counterexample pruning result");
        for(int v=0;v<7;++v)if(result&(Mask(1)<<v))
            require(!is_cds(neighbors,result^(Mask(1)<<v)),"counterexample minimality");
        require(is_cds(neighbors,(Mask(1)<<0)|(Mask(1)<<5)),"optimal pair witness");
        for(int v=0;v<7;++v)require(!is_cds(neighbors,Mask(1)<<v),"no singleton CDS");
        require(selected_mask(mcdsa(counter,42,nullptr))==((Mask(1)<<0)|(Mask(1)<<5)),"exchanges reach the optimum");
        // With exchanges, MCDSA can still return an inclusionwise minimal CDS
        // above the optimum: {1,2,4,6} versus the optimum {1,3,6}.
        Graph counter2=read_edge_list("tests/fixtures/exchange_not_minimum7.csv");
        require(counter2.size()==7,"exchange counterexample fixture");
        auto neighbors2=masks(counter2);
        Mask result2=selected_mask(mcdsa(counter2,42,nullptr));
        require(result2==((Mask(1)<<0)|(Mask(1)<<1)|(Mask(1)<<3)|(Mask(1)<<5)),"exchange counterexample result");
        for(int v=0;v<7;++v)if(result2&(Mask(1)<<v))
            require(!is_cds(neighbors2,result2^(Mask(1)<<v)),"exchange counterexample minimality");
        require(is_cds(neighbors2,(Mask(1)<<0)|(Mask(1)<<2)|(Mask(1)<<5)),"optimal triple witness");
        for(Mask candidate=1;candidate<(Mask(1)<<7);++candidate)
            if(__builtin_popcountll(candidate)<3)require(!is_cds(neighbors2,candidate),"exchange counterexample lower bound");
        Graph example=read_edge_list("examples/example15.txt");
        require(example.size()==15,"example fixture");neighbors=masks(example);
        Mask actual=selected_mask(mcdsa(example,42,nullptr));
        require(__builtin_popcountll(actual)==5 && is_cds(neighbors,actual),"example CDS");
        for(Mask candidate=1;candidate<(Mask(1)<<15);++candidate)
            if(__builtin_popcountll(candidate)<5)require(!is_cds(neighbors,candidate),"example lower bound");
        cout.rdbuf(original);
        cout<<"PASS: "<<connected_graphs<<" connected graphs; "<<special_graphs
            <<" structural-class graphs; "<<pruning_checks<<" exact/local pruning checks; "
            <<deletion_checks<<" deletion checks; "<<exchange_checks<<" exchange checks; optimality fixtures\n";
    } catch(const exception& error) {
        cout.rdbuf(original);cerr<<"FAIL: "<<error.what()<<"\n";return 1;
    }
}
