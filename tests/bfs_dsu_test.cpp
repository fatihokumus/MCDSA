// Exhaustive connection checks against an independent bit-set reachability oracle.
#define main mcdsa_cli_main
#include "../src/mcdsa.cpp"
#undef main
#include <sstream>
#include <stdexcept>

using Mask = uint64_t;
static void require(bool ok, const string& message) {
    if (!ok) throw runtime_error(message);
}
static vector<Mask> neighbor_masks(const Graph& graph) {
    vector<Mask> result(graph.size());
    for (size_t v=0; v<graph.size(); ++v)
        for (int u:graph[v]) result[v] |= Mask(1)<<u;
    return result;
}
static bool connected_mask(const vector<Mask>& neighbors, Mask selected) {
    if (!selected) return false;
    Mask reached = selected & -selected;
    for (;;) {
        Mask next = reached;
        for (size_t v=0; v<neighbors.size(); ++v)
            if (reached & (Mask(1)<<v)) next |= neighbors[v] & selected;
        if (next == reached) return reached == selected;
        reached = next;
    }
}
static bool dominating_mask(const vector<Mask>& neighbors, Mask selected) {
    Mask covered=selected;
    for (size_t v=0; v<neighbors.size(); ++v)
        if (selected & (Mask(1)<<v)) covered |= neighbors[v];
    return covered == (Mask(1)<<neighbors.size())-1;
}
static size_t graph_count=0, source_cases=0, cds_cases=0;
static void check_sources(const Graph& graph, const vector<Mask>& neighbors, Mask sources) {
    vector<int> colors(graph.size(), GRAY);
    for (size_t v=0; v<graph.size(); ++v)
        if (sources & (Mask(1)<<v)) colors[v]=BLACK;
    auto result=connect_by_multisource_bfs(graph,colors);
    Mask selected=0;
    for (size_t v=0; v<graph.size(); ++v) {
        require(result[v]==GRAY || result[v]==BLACK,"unexpected output state");
        if (result[v]==BLACK) selected |= Mask(1)<<v;
    }
    require((selected & sources)==sources,"source removed");
    require(connected_mask(neighbors,selected),"output disconnected");
    if (dominating_mask(neighbors,sources)) {
        require(dominating_mask(neighbors,selected),"domination lost");
        ++cds_cases;
    }
    ++source_cases;
}
int main() {
    try {
        // Includes one source, adjacent sources, already-connected sets,
        // cyclic region boundaries and all possible nonempty source subsets.
        for (int n=1; n<=6; ++n) {
            unsigned edge_count=n*(n-1)/2;
            for (unsigned bits=0; bits<(1u<<edge_count); ++bits) {
                Graph graph(n); unsigned k=0;
                for (int v=0; v<n; ++v) for (int u=v+1; u<n; ++u,++k)
                    if (bits & (1u<<k)) {graph[v].push_back(u);graph[u].push_back(v);}
                auto neighbors=neighbor_masks(graph);
                Mask all=(Mask(1)<<n)-1;
                if (!connected_mask(neighbors,all)) continue;
                ++graph_count;
                for (Mask sources=1; sources<=all; ++sources)
                    check_sources(graph,neighbors,sources);
            }
        }
        mt19937_64 random(20261121);
        for (int trial=0; trial<2000; ++trial) {
            int n=7+random()%54;
            Graph graph(n);
            auto add=[&](int u,int v){graph[u].push_back(v);graph[v].push_back(u);};
            for(int v=1;v<n;++v)add(v,random()%v);
            for(int v=0;v<n;++v)for(int u=v+1;u<n;++u)
                if(random()%100<15)add(v,u);
            for(auto& row:graph){sort(row.begin(),row.end());row.erase(unique(row.begin(),row.end()),row.end());}
            auto neighbors=neighbor_masks(graph);
            Mask sources=0;
            for(int v=0;v<n;++v)if(random()%4==0)sources |= Mask(1)<<v;
            if(!sources)sources=1;
            check_sources(graph,neighbors,sources);
            // Parent trees and early-stop locations can change with edge order.
            for(auto& row:graph)shuffle(row.begin(),row.end(),random);
            check_sources(graph,neighbors,sources);
        }
        cout<<"PASS: "<<graph_count<<" exhaustive connected graphs; "<<source_cases
            <<" source-set checks (including shuffled random cases); "<<cds_cases
            <<" domination-preservation checks\n";
    } catch(const exception& error) {
        cerr<<"FAIL: "<<error.what()<<"\n";return 1;
    }
}
