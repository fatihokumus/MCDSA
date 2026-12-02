// Controlled comparison: identical preprocessing and exact general pruning.
// Compile this translation unit alone; it includes the shared implementation.
#define MCDSA_LIBRARY
#include "mcdsa.cpp"
#include "gk.hpp"
#include "ruan.hpp"
#include <sstream>
#include <stdexcept>

struct BFSTree {
    int root = -1;
    vector<int> parent, depth, order, children;
};

// Original input IDs define ties even if largest-component extraction relabels
// the vertices in discovery order. Neighbor visits also follow original IDs.
BFSTree baseline_tree(const Graph& graph, const vector<int>& ids) {
    int n = graph.size();
    if (n == 0 || ids.size() != graph.size())
        throw invalid_argument("baseline requires a nonempty graph and its input IDs");
    BFSTree tree;
    tree.parent.assign(n,-1); tree.depth.assign(n,-1); tree.children.assign(n,0);
    tree.root=0;
    for(int v=1;v<n;++v)
        if(graph[v].size()>graph[tree.root].size() ||
           (graph[v].size()==graph[tree.root].size() && ids[v]<ids[tree.root])) tree.root=v;
    Graph ordered=graph;
    for(auto& row:ordered)
        sort(row.begin(),row.end(),[&](int u,int v){return ids[u]<ids[v];});
    tree.order.push_back(tree.root); tree.depth[tree.root]=0;
    for(size_t i=0;i<tree.order.size();++i) {
        int v=tree.order[i];
        for(int u:ordered[v])if(tree.depth[u]<0) {
            tree.parent[u]=v; tree.depth[u]=tree.depth[v]+1;
            ++tree.children[v]; tree.order.push_back(u);
        }
    }
    if(tree.order.size()!=graph.size())throw invalid_argument("baseline graph must be connected");
    sort(tree.order.begin(),tree.order.end(),[&](int u,int v){
        return make_pair(tree.depth[u],ids[u])<make_pair(tree.depth[v],ids[v]);
    });
    return tree;
}

struct BaselineConstruction {
    vector<int> colors;
    int independent_size = 0;
};

BaselineConstruction bfs_constructor(const Graph& graph,const vector<int>& ids) {
    auto tree=baseline_tree(graph,ids);
    BaselineConstruction result{vector<int>(graph.size(),GRAY),0};
    for(size_t v=0;v<graph.size();++v)
        if(tree.children[v]>0 || graph.size()==1)result.colors[v]=BLACK;
    return result;
}

BaselineConstruction is_constructor(const Graph& graph,const vector<int>& ids) {
    auto tree=baseline_tree(graph,ids);
    BaselineConstruction result{vector<int>(graph.size(),GRAY),0};
    vector<char> blocked(graph.size(),0);
    vector<int> independent;
    for(int v:tree.order)if(!blocked[v]) {
        independent.push_back(v); blocked[v]=1;
        for(int u:graph[v])blocked[u]=1;
    }
    result.independent_size=independent.size();
    // Connect the maximal independent set in (depth, original ID) order.
    // The root is its first vertex. Each path stops at the existing backbone.
    for(int v:independent)
        for(int u=v;u!=-1 && result.colors[u]!=BLACK;u=tree.parent[u])
            result.colors[u]=BLACK;
    return result;
}

// Strict feasibility on every vertex of the actual processed graph. This does
// not use the CLI validator, which has different disconnected-input semantics.
bool strict_cds(const Graph& graph,const vector<int>& colors) {
    if(colors.size()!=graph.size() || graph.empty())return false;
    vector<char> dominated(graph.size(),0),seen(graph.size(),0);
    int first=-1,selected=0;
    for(size_t v=0;v<graph.size();++v)if(colors[v]==BLACK) {
        first=v; ++selected; dominated[v]=1;
        for(int u:graph[v])dominated[u]=1;
    }
    if(first<0 || find(dominated.begin(),dominated.end(),0)!=dominated.end())return false;
    vector<int> queue{first};seen[first]=1;
    for(size_t i=0;i<queue.size();++i)
        for(int u:graph[queue[i]])if(colors[u]==BLACK && !seen[u]) {
            seen[u]=1;queue.push_back(u);
        }
    return (int)queue.size()==selected;
}

struct ComparisonResult {
    string method;
    int raw_size=0,final_size=0,independent_size=0;
    int dominating_size=0,bridge_size=0,connector_pruned_size=0;
    int pruned_size=0;
    double construction_seconds=0,pruning_seconds=0,exchange_seconds=0,algorithm_seconds=0;
    vector<int> raw_ids,final_ids;
};
static vector<int> original_set(const vector<int>& colors,const vector<int>& ids) {
    vector<int> result;
    for(size_t v=0;v<colors.size();++v)if(colors[v]==BLACK)result.push_back(ids[v]);
    sort(result.begin(),result.end());return result;
}

// The diagnostic stream is discarded, not accumulated in memory or written to
// disk. Timers include constructor bookkeeping, but exclude preprocessing,
// independent validation and result serialization.
struct DiscardBuffer:streambuf {
    int overflow(int ch) override {return traits_type::not_eof(ch);}
};
struct QuietOutput {
    DiscardBuffer buffer; streambuf* previous;
    ios::fmtflags flags; streamsize precision;
    QuietOutput():previous(cout.rdbuf(&buffer)),flags(cout.flags()),precision(cout.precision()){}
    ~QuietOutput(){cout.rdbuf(previous);cout.flags(flags);cout.precision(precision);}
};
struct ExactPruning {
    double previous;
    ExactPruning():previous(LOCAL_CHECK_SWITCH_SECONDS){LOCAL_CHECK_SWITCH_SECONDS=0;}
    ~ExactPruning(){LOCAL_CHECK_SWITCH_SECONDS=previous;}
};
ComparisonResult compare_method(const Graph& graph,const vector<int>& ids,const string& method,bool exchanges=false) {
    static const vector<string> constructors{"bfs","is","mcdsa-common","gk-tree","gk-steiner","ruan"};
    if(find(constructors.begin(),constructors.end(),method)==constructors.end())
        throw invalid_argument("common-pruning method must be bfs, is, mcdsa-common, gk-tree, gk-steiner or ruan");
    ExactPruning exact;
    QuietOutput quiet;
    ComparisonResult result; result.method=method;
    vector<int> colors;
    if(method=="bfs" || method=="is") {
        double started=now_seconds();
        auto construction=method=="bfs" ? bfs_constructor(graph,ids) : is_constructor(graph,ids);
        result.construction_seconds=now_seconds()-started;
        result.independent_size=construction.independent_size;
        colors=std::move(construction.colors);
    } else if(method=="gk-tree" || method=="gk-steiner" || method=="ruan") {
        // Greedy approximation algorithms of Guha and Khuller [2] and Ruan et al. [19].
        double started=now_seconds();
        colors=method=="gk-tree" ? guha_khuller_tree(graph)
             : method=="gk-steiner" ? guha_khuller_steiner(graph) : ruan_greedy(graph);
        result.construction_seconds=now_seconds()-started;
    } else {
        PipelineTrace trace;
        // Construct without pruning, so the common-pruning result is not warmed
        // by a preceding production pruning run.
        auto selected=mcdsa(graph,42,nullptr,&trace,false);
        colors.assign(graph.size(),GRAY);
        for(int v:selected)colors[v-1]=BLACK;
        result.construction_seconds=trace.connected_seconds;
        result.dominating_size=trace.dominating_size;
        result.bridge_size=trace.bridge_size;
    }
    if(!strict_cds(graph,colors))throw runtime_error("constructor returned an invalid CDS");
    result.raw_ids=original_set(colors,ids);
    result.raw_size=result.raw_ids.size();
    result.connector_pruned_size=result.raw_size;
    double prune_started=now_seconds();
    colors=prune_set(graph,colors);
    result.pruning_seconds=now_seconds()-prune_started;
    if(!strict_cds(graph,colors))throw runtime_error("pruning returned an invalid CDS");
    result.pruned_size=count_black(colors);
    if(exchanges) {
        // The same exchange phase as MCDSA, applied to the pruned baseline.
        double exchange_started=now_seconds();
        colors=improve_by_exchanges(graph,colors);
        result.exchange_seconds=now_seconds()-exchange_started;
        if(!strict_cds(graph,colors))throw runtime_error("exchanges returned an invalid CDS");
    }
    result.final_ids=original_set(colors,ids);result.final_size=result.final_ids.size();
    result.algorithm_seconds=result.construction_seconds+result.pruning_seconds+result.exchange_seconds;
    return result;
}

ComparisonResult compare_production(const Graph& graph,const vector<int>& ids) {
    ExactPruning exact;QuietOutput quiet;
    PipelineTrace trace;
    auto selected=mcdsa(graph,42,nullptr,&trace,true);
    vector<int> raw_colors(graph.size(),GRAY);
    for(int v:trace.connected_vertices)raw_colors[v-1]=BLACK;
    if(!strict_cds(graph,raw_colors))throw runtime_error("production constructor returned an invalid CDS");
    vector<int> colors(graph.size(),GRAY);
    for(int v:selected)colors[v-1]=BLACK;
    if(!strict_cds(graph,colors))throw runtime_error("production MCDSA returned an invalid CDS");
    ComparisonResult result;
    result.method="mcdsa";result.raw_size=trace.connected_size;
    result.final_size=selected.size();result.dominating_size=trace.dominating_size;
    result.bridge_size=trace.bridge_size;result.connector_pruned_size=trace.connector_pruned_size;
    result.construction_seconds=trace.connected_seconds;
    result.pruning_seconds=trace.connector_pruning_seconds+trace.general_pruning_seconds;
    result.pruned_size=trace.pruned_size;result.exchange_seconds=trace.exchange_seconds;
    result.algorithm_seconds=result.construction_seconds+result.pruning_seconds+result.exchange_seconds;
    result.final_ids=original_set(colors,ids);
    for(int v:trace.connected_vertices)result.raw_ids.push_back(ids[v-1]);
    sort(result.raw_ids.begin(),result.raw_ids.end());
    return result;
}
#ifndef MCDSA_COMPARE_LIBRARY
int main(int argc,char** argv) {
    ios::sync_with_stdio(false);
    try {
        if(argc<3 || argc>4)
            throw invalid_argument("usage: cds_compare <edge-list> <bfs|is|mcdsa-common|gk-tree|gk-steiner|ruan|mcdsa> [--exchanges|--no-exchanges]");
        // Common-pruning methods omit the exchange phase unless --exchanges is
        // given; production MCDSA includes it unless --no-exchanges is given.
        bool exchanges=false;
        if(argc==4) {
            string flag=argv[3];
            if(flag=="--exchanges")exchanges=true;
            else if(flag=="--no-exchanges")SWAP_ROUNDS=0;
            else throw invalid_argument("unknown option: "+flag);
        }
        PreparedGraph prepared;
        {
            QuietOutput quiet;
            prepared=prepare_graph(read_edge_list(argv[1]));
        }
        if(prepared.graph.empty())throw invalid_argument("input has no non-isolated component");
        string method=argv[2];
        auto result=method=="mcdsa" ? compare_production(prepared.graph,prepared.original_ids)
                                    : compare_method(prepared.graph,prepared.original_ids,method,exchanges);
        long long edges=0;for(auto& row:prepared.graph)edges+=row.size();edges/=2;
        cout<<setprecision(17)<<"{\"method\":\""<<result.method<<"\",\"vertices\":"<<prepared.graph.size()
            <<",\"edges\":"<<edges<<",\"raw_size\":"<<result.raw_size<<",\"final_size\":"<<result.final_size
            <<",\"independent_size\":"<<result.independent_size<<",\"dominating_size\":"<<result.dominating_size
            <<",\"bridge_size\":"<<result.bridge_size<<",\"connector_pruned_size\":"<<result.connector_pruned_size
            <<",\"pruned_size\":"<<result.pruned_size
            <<",\"construction_seconds\":"<<result.construction_seconds<<",\"pruning_seconds\":"<<result.pruning_seconds
            <<",\"exchange_seconds\":"<<result.exchange_seconds
            <<",\"algorithm_seconds\":"<<result.algorithm_seconds<<",\"valid\":true,\"raw_cds\":[";
        for(size_t i=0;i<result.raw_ids.size();++i){if(i)cout<<',';cout<<result.raw_ids[i];}
        cout<<"],\"final_cds\":[";
        for(size_t i=0;i<result.final_ids.size();++i){if(i)cout<<',';cout<<result.final_ids[i];}
        cout<<"]}\n";
    } catch(const exception& error){cerr<<error.what()<<"\n";return 1;}
}
#endif
