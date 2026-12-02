#define MCDSA_COMPARE_LIBRARY
#include "../src/cds_compare.cpp"

static void require(bool ok,const char* message){if(!ok)throw runtime_error(message);}
// Independent full scan: no production centrality routines, score or heap.
static vector<int> oracle(const Graph& g,double alpha){
 int n=g.size(),covered=0,threshold=2;vector<int> state(n,WHITE),black(n),order,pb(n);
 for(int v=0;v<n;v++)for(int u:g[v])if(g[u].size()==1)pb[v]++;
 double mean=0;for(auto& row:g)mean+=row.size();double lambda=.5*log1p(max(1.,mean/n));
 mt19937_64 rng(42);uniform_real_distribution<double> uni(0.,1.);
 while(covered<n){
  vector<int>a(n);vector<double>m1(n);
  for(int v=0;v<n;v++){for(int u:g[v])a[v]+=state[u]==WHITE;double sum=0;for(int u:g[v])sum+=1./g[u].size();m1[v]=a[v]*sum;}
  int best=-1;
  if(order.empty()){
   tuple<double,int,double> key{-1e300,-1,-1};
   for(int v=0;v<n;v++){auto next=make_tuple(m1[v],pb[v],uni(rng));if(next>key){key=next;best=v;}}
  }else{
   for(;;){double bestscore=-1e300;for(int v=0;v<n;v++)if(state[v]!=BLACK&&a[v]>=threshold){
    double gamma=covered<int(.4*n)?1.8:covered<int(.7*n)?1.4:1.1;
    double delta=covered<int(.4*n)?1.:covered<int(.7*n)?.7:.35;
    double score=alpha*(m1[v]*(1.+lambda*a[v]))+.7*pb[v]+gamma*a[v]+delta*black[v];if(black[v]==0)score-=3.;
    if(score>bestscore||(score==bestscore&&v>best)){bestscore=score;best=v;}
   }
   if(best>=0||threshold==1)break;
   threshold=1;
   }
  }
  require(best>=0,"oracle coverage stalled");order.push_back(best+1);if(state[best]==WHITE)covered++;state[best]=BLACK;
  for(int u:g[best]){black[u]++;if(state[u]==WHITE){state[u]=GRAY;covered++;}}
 }
 return order;
}
int main(){try{
 size_t cases=0;
 for(int n=1;n<=5;n++)for(unsigned mask=0;mask<(1u<<(n*(n-1)/2));mask++){
  Graph g(n);unsigned k=0;for(int u=0;u<n;u++)for(int v=u+1;v<n;v++,k++)if(mask&(1u<<k)){g[u].push_back(v);g[v].push_back(u);}
  if(connected_components(g).size()!=1)continue;
  for(double alpha:{0.6,0.0})for(int rounds:{20,0}){
   ALPHA=alpha;SWAP_ROUNDS=rounds;
   ConstructionTrace t;PipelineTrace p;vector<int> selected;{QuietOutput q;ExactPruning exact;selected=mcdsa(g,42,&t,&p,true);}
   require(t.selection_order==oracle(g,alpha),"independent selection oracle mismatch");
   vector<int> colors(n,GRAY);for(int v:selected)colors[v-1]=BLACK;require(strict_cds(g,colors),"invalid CDS");
   if(n>1)require((int)selected.size()<=p.pruned_size,"exchanges enlarged the set");
   if(rounds==0&&n>1)require((int)selected.size()==p.pruned_size,"exchanges ran although disabled");
   ConstructionTrace full;{QuietOutput q;ExactPruning exact;RECOMPUTE_ALL_CENTRALITIES=true;mcdsa(g,42,&full,nullptr,true);RECOMPUTE_ALL_CENTRALITIES=false;}
   require(full.selection_order==t.selection_order,"incremental/full mismatch");
   require(p.domination_seconds>=0&&p.connection_seconds>=0&&p.exchange_seconds>=0,"invalid stage timing");++cases;
  }
 }
 ALPHA=0.6;SWAP_ROUNDS=20;
 cout<<cases<<" centrality/exchange ablation checks passed\n";
}catch(const exception& e){cerr<<e.what()<<'\n';return 1;}}
