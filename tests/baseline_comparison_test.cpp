#define MCDSA_COMPARE_LIBRARY
#include "../src/cds_compare.cpp"

using Mask=uint64_t;
static void require(bool ok,const string& message){if(!ok)throw runtime_error(message);}
static bool oracle_cds(const Graph& graph,const vector<int>& selected,const vector<int>& ids) {
    Mask set=0,all=(Mask(1)<<graph.size())-1,covered=0;
    for(int id:selected){auto it=find(ids.begin(),ids.end(),id);if(it==ids.end())return false;Mask bit=Mask(1)<<(it-ids.begin());if(set&bit)return false;set|=bit;}
    if(!set)return false;
    vector<Mask> neighbors(graph.size());
    for(size_t v=0;v<graph.size();++v)for(int u:graph[v])neighbors[v]|=Mask(1)<<u;
    covered=set;for(size_t v=0;v<graph.size();++v)if(set&(Mask(1)<<v))covered|=neighbors[v];
    if(covered!=all)return false;
    Mask seen=set&-set;
    for(;;){Mask next=seen;for(size_t v=0;v<graph.size();++v)if(seen&(Mask(1)<<v))next|=neighbors[v]&set;if(next==seen)return seen==set;seen=next;}
}
static vector<int> ids_for(int n){vector<int> ids(n);iota(ids.begin(),ids.end(),1);return ids;}
static size_t cases=0;
static void check(const Graph& graph,const vector<int>& ids) {
    for(const string method:{"bfs","is","mcdsa-common","mcdsa"}) {
        auto result=method=="mcdsa"?compare_production(graph,ids):compare_method(graph,ids,method);
        require(oracle_cds(graph,result.raw_ids,ids),method+" raw feasibility");
        require(oracle_cds(graph,result.final_ids,ids),method+" final feasibility");
        require(result.raw_size==(int)result.raw_ids.size(),"raw count");
        require(result.final_size==(int)result.final_ids.size(),"final count");
        // Common pruning only deletes vertices. The exchange phase of production
        // MCDSA may insert vertices, so there the final set is only no larger.
        if(method!="mcdsa")
            require(includes(result.raw_ids.begin(),result.raw_ids.end(),result.final_ids.begin(),result.final_ids.end()),"pruning subset");
        else
            require(result.final_size<=result.pruned_size || graph.size()<=1,"exchange monotonicity");
        require(LOCAL_CHECK_SWITCH_SECONDS==123.,"exact setting restoration");
        if(method!="mcdsa") {
            vector<int> colors(graph.size(),GRAY);
            for(size_t v=0;v<ids.size();++v)if(binary_search(result.raw_ids.begin(),result.raw_ids.end(),ids[v]))colors[v]=BLACK;
            vector<int> expected;
            {
                ExactPruning exact;QuietOutput quiet;
                expected=original_set(prune_set(graph,colors),ids);
            }
            require(result.final_ids==expected,"identical common pruning");
        } else {
            vector<int> selected;
            {ExactPruning exact;QuietOutput quiet;selected=mcdsa(graph,42,nullptr);}
            vector<int> expected;for(int v:selected)expected.push_back(ids[v-1]);sort(expected.begin(),expected.end());
            require(result.final_ids==expected,"production result preserved");
        }
        ++cases;
    }
}
int main() {
    try {
        LOCAL_CHECK_SWITCH_SECONDS=123.;
        for(int n=1;n<=5;++n)for(unsigned mask=0;mask<(1u<<(n*(n-1)/2));++mask) {
            Graph graph(n);unsigned k=0;
            for(int v=0;v<n;++v)for(int u=v+1;u<n;++u,++k)if(mask&(1u<<k)){graph[v].push_back(u);graph[u].push_back(v);}
            if(connected_components(graph).size()==1)check(graph,ids_for(n));
        }
        Graph pair{{1},{0}};vector<int> pair_ids{20,10};
        require(original_set(bfs_constructor(pair,pair_ids).colors,pair_ids)==vector<int>{10},"root ties use input ID");
        require(original_set(is_constructor(pair,pair_ids).colors,pair_ids)==vector<int>{10},"independent root tie");
        Graph example=read_edge_list("examples/example15.txt");auto ids=ids_for(example.size());
        auto bfs=compare_method(example,ids,"bfs"),is=compare_method(example,ids,"is");
        require(bfs.raw_ids==vector<int>({4,5,7,8,9,10,11}) && bfs.final_size==5,"example BFS");
        require(is.raw_ids==vector<int>({4,5,6,7,8,9,10,11,12,15}) && is.independent_size==5 && is.final_size==5,"example IS");
        auto loaded=read_edge_list("tests/fixtures/preprocessing.csv");PreparedGraph processed;
        {QuietOutput quiet;processed=prepare_graph(loaded);}
        require(processed.original_ids==vector<int>({2,5,9}),"component tie and ID mapping");
        check(processed.graph,processed.original_ids);
        // An isolated vertex outside the processed component must fail validation.
        require(!strict_cds(Graph{{1},{0},{}},vector<int>{BLACK,GRAY,GRAY}),"strict validation of every vertex");
        mt19937_64 random(20261121);
        for(int trial=0;trial<200;++trial) {
            int n=6+random()%30;Graph graph(n);auto add=[&](int u,int v){graph[u].push_back(v);graph[v].push_back(u);};
            for(int v=1;v<n;++v)add(v,random()%v);
            for(int v=0;v<n;++v)for(int u=v+1;u<n;++u)if(random()%100<15)add(v,u);
            for(auto& row:graph){sort(row.begin(),row.end());row.erase(unique(row.begin(),row.end()),row.end());}
            auto labels=ids_for(n);for(int& id:labels)id=10*id+3;shuffle(labels.begin(),labels.end(),random);
            check(graph,labels);
            for(const string method:{"bfs","is"}) {
                auto expected=method=="bfs"?bfs_constructor(graph,labels):is_constructor(graph,labels);
                auto unsorted=graph;for(auto& row:unsorted)shuffle(row.begin(),row.end(),random);
                auto actual=method=="bfs"?bfs_constructor(unsorted,labels):is_constructor(unsorted,labels);
                require(actual.colors==expected.colors,"neighbor order determinism");
                // Relabel the local graph, preserving input identifiers.
                vector<int> permutation=ids_for(n);for(int& v:permutation)--v;shuffle(permutation.begin(),permutation.end(),random);
                Graph relabelled(n);vector<int> relabelled_ids(n);
                for(int v=0;v<n;++v){relabelled_ids[permutation[v]]=labels[v];for(int u:graph[v])relabelled[permutation[v]].push_back(permutation[u]);}
                auto relabelled_result=method=="bfs"?bfs_constructor(relabelled,relabelled_ids):is_constructor(relabelled,relabelled_ids);
                require(original_set(actual.colors,labels)==original_set(relabelled_result.colors,relabelled_ids),"input ID tie rules survive local relabelling");
            }
        }
        cout<<"PASS: "<<cases<<" constructor/pruning comparisons; independent feasibility, common-pruning parity, input mapping and tie rules\n";
    }catch(const exception& error){cerr<<"FAIL: "<<error.what()<<"\n";return 1;}
}
