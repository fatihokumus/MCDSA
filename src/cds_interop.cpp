// Shared component export and independent result validation for external solvers.
#define MCDSA_COMPARE_LIBRARY
#include "cds_compare.cpp"
#include <filesystem>

static vector<int> load_set(const string& path,const Graph& graph) {
    ifstream input(path);
    if(!input)throw runtime_error("cannot read solution file");
    vector<int> colors(graph.size(),GRAY);
    int id;
    while(input>>id) {
        if(id<1 || id>(int)graph.size() || colors[id-1]==BLACK)
            throw runtime_error("invalid or repeated solution identifier");
        colors[id-1]=BLACK;
    }
    if(!input.eof())throw runtime_error("malformed solution identifier");
    if(!strict_cds(graph,colors))throw runtime_error("solution fails independent domination/connectivity validation");
    return colors;
}
int main(int argc,char** argv) {
    try {
        if(argc!=4)throw invalid_argument("usage: cds_interop <prepare|validate|prune|improve> <CSV graph> <prefix|solution-file>");
        string command=argv[1];
        Graph graph=read_edge_list(argv[2]);
        if(command=="prepare") {
            PreparedGraph prepared;
            {QuietOutput quiet;prepared=prepare_graph(graph);}
            if(prepared.graph.empty())throw runtime_error("empty processed component");
            long long edges=0;for(auto& row:prepared.graph)edges+=row.size();edges/=2;
            string prefix=argv[3];
            ofstream csv(prefix+".csv"),fast(prefix+".fast.txt"),mapping(prefix+".map.txt");
            if(!csv||!fast||!mapping)throw runtime_error("cannot create prepared input files");
            fast<<prepared.graph.size()<<' '<<edges<<'\n';
            for(int v=0;v<(int)prepared.graph.size();++v) {
                mapping<<prepared.original_ids[v]<<'\n';
                for(int u:prepared.graph[v])if(v<u) {
                    csv<<v+1<<','<<u+1<<'\n';fast<<v+1<<' '<<u+1<<'\n';
                }
            }
            cout<<"{\"vertices\":"<<prepared.graph.size()<<",\"edges\":"<<edges<<"}\n";
        } else if(command=="validate" || command=="prune" || command=="improve") {
            auto colors=load_set(argv[3],graph);
            int raw=count_black(colors),pruned=raw;double seconds=0,exchange=0;
            if(command!="validate") {
                ExactPruning exact;QuietOutput quiet;
                double started=now_seconds();colors=prune_set(graph,colors);seconds=now_seconds()-started;
                pruned=count_black(colors);
                if(command=="improve") {
                    // The same exchange phase as MCDSA, applied after common pruning.
                    started=now_seconds();colors=improve_by_exchanges(graph,colors);exchange=now_seconds()-started;
                }
            }
            if(!strict_cds(graph,colors))throw runtime_error("post-pruning result is infeasible");
            cout<<setprecision(17)<<"{\"valid\":true,\"raw_size\":"<<raw<<",\"pruned_size\":"<<pruned<<",\"size\":"<<count_black(colors)
                <<",\"pruning_seconds\":"<<seconds<<",\"exchange_seconds\":"<<exchange<<",\"cds\":[";
            bool first=true;for(int v=0;v<(int)colors.size();++v)if(colors[v]==BLACK){if(!first)cout<<',';cout<<v+1;first=false;}
            cout<<"]}\n";
        } else throw invalid_argument("unknown command");
    }catch(const exception& error){cerr<<error.what()<<'\n';return 1;}
}
