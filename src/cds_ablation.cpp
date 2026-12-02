// Controlled ablations of the centrality term and the exchange phase; connection
// and pruning are identical in all modes.
#define MCDSA_COMPARE_LIBRARY
#include "cds_compare.cpp"

int main(int argc, char** argv) {
    try {
        if(argc != 3) throw invalid_argument("usage: cds_ablation <edge-list> <m1|no-centrality|m1-no-exchanges|no-centrality-no-exchanges>");
        string mode=argv[2];
        if(mode=="m1" || mode=="m1-no-exchanges") ALPHA=0.6;
        else if(mode=="no-centrality" || mode=="no-centrality-no-exchanges") ALPHA=0.0;
        else throw invalid_argument("unknown ablation mode");
        if(mode.size()>13 && mode.compare(mode.size()-13,13,"-no-exchanges")==0) SWAP_ROUNDS=0;
        PreparedGraph p;ConstructionTrace construction;PipelineTrace stages;vector<int> selected;
        { QuietOutput quiet; ExactPruning exact;
          p=prepare_graph(read_edge_list(argv[1]));
          if(p.graph.empty())throw invalid_argument("input has no non-isolated component");
          selected=mcdsa(p.graph,42,&construction,&stages,true);
        }
        vector<int> colors(p.graph.size(),GRAY);
        for(int v:selected)colors[v-1]=BLACK;
        if(!strict_cds(p.graph,colors))throw runtime_error("invalid final CDS");
        fill(colors.begin(),colors.end(),GRAY);
        for(int v:stages.connected_vertices)colors[v-1]=BLACK;
        if(!strict_cds(p.graph,colors))throw runtime_error("invalid connected construction");
        auto array=[&](const char* name,const vector<int>& vertices){
            cout<<",\""<<name<<"\":[";
            for(size_t i=0;i<vertices.size();i++){if(i)cout<<',';cout<<p.original_ids[vertices[i]-1];}cout<<']';
        };
        long long edges=0;for(auto& row:p.graph)edges+=row.size();
        cout<<setprecision(17)<<"{\"variant\":\""<<mode<<"\",\"seed\":42,\"vertices\":"<<p.graph.size()
            <<",\"edges\":"<<edges/2<<",\"initial_vertex\":"<<p.original_ids[construction.selection_order.front()-1]
            <<",\"dominating_size\":"<<stages.dominating_size<<",\"bridge_size\":"<<stages.bridge_size
            <<",\"connected_size\":"<<stages.connected_size<<",\"connector_pruned_size\":"<<stages.connector_pruned_size
            <<",\"pruned_size\":"<<stages.pruned_size<<",\"final_size\":"<<selected.size()<<",\"domination_seconds\":"<<stages.domination_seconds
            <<",\"connection_seconds\":"<<stages.connection_seconds
            <<",\"connector_pruning_seconds\":"<<stages.connector_pruning_seconds
            <<",\"general_pruning_seconds\":"<<stages.general_pruning_seconds
            <<",\"exchange_seconds\":"<<stages.exchange_seconds
            <<",\"algorithm_seconds\":"<<stages.connected_seconds+stages.connector_pruning_seconds+stages.general_pruning_seconds+stages.exchange_seconds
            <<",\"valid\":true";
        array("selection_order",construction.selection_order);array("connected_cds",stages.connected_vertices);array("final_cds",selected);
        cout<<"}\n";
    }catch(const exception& e){cerr<<e.what()<<'\n';return 1;}
}
