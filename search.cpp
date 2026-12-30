// Portable deterministic finite-domain search for a supplied directed integer enclosure.
// The Python front end constructs the dominating profiles and checks witnesses independently.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace std;
using Cost = int64_t;
using Word = array<int,6>;
using Sum = array<Cost,6>;
struct Term { int v; vector<Cost> c; }; // decreasing cost, last = optimistic
struct Row { vector<Term> terms; Sum lower{}; int left=0; };
struct Edge { int r, j; };

struct Search {
 int n=0,k=0,w=0,b=0,cols=0;
 long long limit=0,nodes=0,trials=0;
 vector<Word> words;
 vector<int> value,used;
 vector<vector<Edge>> incident;
 vector<Row> rows;
 bool impossible=false;
 void read() {
   int nw,nr;
   cin>>k>>w>>b>>limit>>nw>>nr>>cols;
   if(!cin || n<=0 || k<1 || nw<1 || cols<1 || nr<0) throw runtime_error("header");
   value.assign(n,-1); incident.resize(n); words.resize(nw);
   for(auto &a:words) for(auto &x:a){cin>>x; if(x<0||x>=cols) throw runtime_error("profile");}
   rows.resize(nr);
   for(int i=0;i<nr;i++){
     Row& r=rows[i]; Cost start;
     cin>>r.left>>start; int nt=r.left;
     r.terms.resize(nt);r.lower.fill(start);
     for(int j=0;j<nt;j++){
       Term& t=r.terms[j]; cin>>t.v;
       incident.at(t.v).push_back({i,j}); t.c.resize(cols);
       for(Cost &a:t.c) cin>>a;
       if(!is_sorted(t.c.rbegin(),t.c.rend())) throw runtime_error("nonmonotone costs");
       for(Cost &x:r.lower)x+=t.c.back();
     }
     // Sum the best total across all six axes, relaxing all sharing.
     Cost best=6*start;
     for(auto &t:r.terms){
       Cost mn=numeric_limits<Cost>::max();
       for(auto &a:words){Cost y=0;for(int x:a)y+=t.c[x];mn=min(mn,y);}
       best+=mn;
     }
     if(best>0||!ok(r)) impossible=true;
   }
   if(!cin)throw runtime_error("truncated");
 }
 bool ok(const Row& r) const {
   for(auto x:r.lower) if(x>0) return false;
   if(!r.left) return true;
   // Each unassigned view must on its own fit the remaining row slack
   // even if all other unknown views take maximum precision on all axes.
   for(const auto& t:r.terms) if(value[t.v]<0){
     int prod=1,active=0;
     for(int j=0;j<6;j++){
       int i=0;
       while(i<cols && r.lower[j]+(t.c[i]-t.c.back())>0) ++i;
       if(i==cols)return false;
       if(i>0) {if(++active>w) return false; prod*=i+1;}
       // Discrete columns are consecutive 1..4 or 1..16; binary
       // omitted/exact columns have b=0 (no product test).
       if(b && prod>(1<<b))return false;
     }
   }
   return true;
 }
 void change(int v,int id,int dir) {
   for(auto e:incident[v]){
     Row& r=rows[e.r]; auto& c=r.terms[e.j].c;
     r.left-=dir;
     for(int j=0;j<6;j++)r.lower[j]+=dir*(c[words[id][j]]-c.back());
   }
 }
 int dfs(const Word& prev){
   if(++nodes>limit)return -1;
   int v=-1; long long rank=-1;
   for(int i=0;i<n;i++)if(value[i]<0&&!incident[i].empty()){
     long long score=0;
     for(auto e:incident[i]) {int l=rows[e.r].left;score+=l==1?1000000:l==2?10000:l==3?100:1;}
     if(score>rank){v=i;rank=score;}
   }
   if(v<0)return 1;
   auto attempt=[&](int id,bool fresh) {
     for(int j=0;j<6;j++) if(prev[j]>=0&&words[id][prev[j]]<words[id][j])return 0;
     ++trials;
     value[v]=id;change(v,id,1);
     int result=0;bool viable=true;
     for(auto e:incident[v])if(!ok(rows[e.r])) {viable=false;break;}
     if(viable){
       Word p=prev;
       for(int j=0;j<6;j++)if(p[j]>=0&&words[id][p[j]]!=words[id][j])p[j]=-1;
       if(fresh)used.push_back(id);
       result=dfs(p);
       if(result!=0)return result;
       if(fresh)used.pop_back();
     }
     change(v,id,-1);value[v]=-1;
     return result;
   };
   // Use indices because recursive push_back can reallocate the vector.
   for(int i=0;i<(int)used.size();i++){int id=used[i];int z=attempt(id,false);if(z)return z;}
   if((int)used.size()<k){
      for(int id=0;id<(int)words.size();id++){
         if(find(used.begin(),used.end(),id)!=used.end())continue;
         int z=attempt(id,true);if(z)return z;
      }
   }
   return 0;
 }
 void run() {
   int z=impossible?0:dfs(Word{-1,0,1,2,3,4});
   cout<<z<<" "<<nodes<<" "<<trials;
   if(z==1)for(int id:value)cout<<" "<<(id<0?(used.empty()?0:used[0]):id);
   cout<<endl;
 }
};
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 while(true){Search s;if(!(cin>>s.n))break;s.read();s.run();}
}
