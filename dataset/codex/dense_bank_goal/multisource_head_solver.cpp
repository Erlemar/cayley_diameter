#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <queue>
#include <string>
#include <unordered_map>
#include <vector>

// Multi-source, multi-goal uniform affine-code search.  Source ledgers and
// costs are supplied by the Python wrapper and independently verified there.
constexpr int UNIT = 3000000, MAX = 32;
using Code = std::array<int, MAX>;
struct Node {
  Code c{}, labels{};
  int length=0, waste=0, root_budget=0, source=0, wrong=0;
  int parent=-1, start=-1, direction=0;
};
struct Entry { std::array<int,6> score; int length, id; };
struct Compare {
  bool operator()(const Entry& a,const Entry& b) const {
    if(a.score!=b.score) return a.score>b.score;
    if(a.length!=b.length) return a.length>b.length;
    return a.id>b.id;
  }
};
int N, bank, M, minimum, depth, score_variant, phi_height;
bool typed;
std::vector<Code> goals;
bool preserve_head=false;
std::unordered_map<std::string,bool> head_cache;

int alpha(int value) { return value>UNIT/2; }
int beta(int value) { return value-UNIT*alpha(value); }
int label_slope(int value) { return value>0?1:-1; }
int label_beta(int value) { return value-UNIT*label_slope(value); }
int floor3(int value) { return value>=0?value/3:-((-value+2)/3); }
int target_bucket(int value) { return floor3(phi_height*label_slope(value)+label_beta(value)); }
bool consistent(const Node& node) {
  int L=0;for(int i=0;i<M;++i) L+=label_slope(node.labels[i])<0;
  for(int i=0;i<M;++i) {
    bool R=label_slope(node.labels[i])>0;
    int offset=R?-L:0;
    if(R) for(int j=0;j<M;++j)
      offset+=label_slope(node.labels[j])<0 && label_beta(node.labels[j])<label_beta(node.labels[i]);
    for(int j=i+1;j<M;++j) offset+=node.labels[j]<node.labels[i];
    if(node.c[i]!=UNIT*int(R)+offset) return false;
  }
  return true;
}

bool head_viable(const Code& code,int remaining) {
  if(!preserve_head) return true;
  int R=0;for(int i=0;i<3;++i) R+=alpha(code[i]);
  if(!R) return false;
  if(R==1) {
    for(const auto& wanted:goals) {
      bool match=true;for(int i=0;i<3;++i) match &= code[i]==wanted[i];
      if(match) return true;
    }
    return false;
  }
  std::string token(reinterpret_cast<const char*>(code.data()),3*sizeof(int));
  token.push_back(char(remaining));
  auto old=head_cache.find(token);if(old!=head_cache.end()) return old->second;
  auto adjacent=[](Code& c,int i) {
    int a=c[i],b=c[i+1];
    if(a>b) {c[i]=b;c[i+1]=a-1;return 0;}
    c[i]=b+1;c[i+1]=a;return 2;
  };
  for(int r=0;r<3;++r) if(alpha(code[r])) for(int incoming=0;incoming<=2;++incoming) {
    Code next=code;next[3]=incoming;int spent=0;
    for(int j=r;j<3;++j) spent+=adjacent(next,j);
    if(spent<=remaining && head_viable(next,remaining-spent)) return head_cache[token]=true;
  }
  if(alpha(code[2])) for(int r=0;r<3;++r) for(int incoming=0;incoming<=2;++incoming) {
    Code next=code;next[3]=incoming;int spent=0;
    for(int j=2;j>=r;--j) spent+=adjacent(next,j);
    if(spent<=remaining && head_viable(next,remaining-spent)) return head_cache[token]=true;
  }
  return head_cache[token]=false;
}

std::array<int,6> score(const Node& node) {
  int bad=0,wild=0,small=0,zero=0,front_bad=100,front_sum=100000000;
  for(int i=bank;i<M;++i) {
    bad+=node.c[i]%3!=0;
    wild+=alpha(node.c[i])==0 && node.c[i]!=0;
    if(!alpha(node.c[i])) small+=std::abs(beta(node.c[i]));
  }
  for(int i=bank;i+2<M;++i)
    zero=std::max(zero,int(node.c[i]==0)+int(node.c[i+1]==0)+int(node.c[i+2]==0));
  for(const auto& goal:goals) {
    int mismatch=0,distance=0;
    for(int i=0;i<bank;++i) {
      mismatch+=node.c[i]!=goal[i];
      distance+=std::abs(node.c[i]-goal[i]);
    }
    if(mismatch<front_bad || (mismatch==front_bad && distance<front_sum)) {
      front_bad=mismatch; front_sum=distance;
    }
  }
  if(score_variant==0) return {front_bad,front_sum,bad,wild,small,-zero};
  if(score_variant==2) return {bad,wild,front_bad,front_sum,small,-zero};
  return {bad+front_bad,2*wild+small,front_bad,front_sum,-zero,node.length};
}

std::string key(const Node& node) {
  std::string out(reinterpret_cast<const char*>(node.labels.data()),M*sizeof(int));
  // The unused waste allowance is equivalent to the current total cost.
  // It permits roots with different corrections to share future states.
  out.push_back(char(node.root_budget-node.waste));
  return out;
}

int goal(const Node& node) {
  for(int i=bank;i<M;++i) if(node.c[i]%3) return -1;
  for(int g=0;g<int(goals.size());++g) {
    bool same=true;
    for(int i=0;i<bank;++i) same &= node.c[i]==goals[g][i];
    if(same) return g;
  }
  return -1;
}

bool update(const Node& old,int start,int direction,Node& next) {
  int r=start%3;
  int actor=direction==1?start:start+3;
  int passive=direction==1?start+3-r:start+2-r;
  int wrong=int(alpha(old.c[actor])!=(direction==1?1:0))
           +int(alpha(old.c[passive])!=(direction==1?0:1));
  if(typed && wrong) return false;
  int actor_target=target_bucket(old.labels[actor]), passive_target=target_bucket(old.labels[passive]);
  if(direction==1) {
    if(actor_target<=start/3 || passive_target>=passive/3) return false;
  } else {
    if(actor_target>=actor/3 || passive_target<=passive/3) return false;
  }
  next=old; next.wrong+=wrong;
  std::array<int,4> labels;
  for(int k=0;k<4;++k) labels[k]=old.labels[start+k];
  for(int k=0;k<4;++k) next.labels[start+k]=labels[(k+(direction==1?1:3))%4];
  int change=0;
  for(int k=0;k<3;++k) {
    int i=direction==1?start+k:start+2-k;
    int a=next.c[i],b=next.c[i+1];
    bool inverted=a>b;
    if(inverted!=(minimum*(alpha(a)-alpha(b))+beta(a)-beta(b)>0)) return false;
    if(inverted) {next.c[i]=b;next.c[i+1]=a-1;--change;}
    else {next.c[i]=b+1;next.c[i+1]=a;++change;}
  }
  for(int i=start;i<start+4;++i)
    if(minimum*alpha(next.c[i])+beta(next.c[i])<0) return false;
  next.waste+=3+change; ++next.length;
  next.start=start;next.direction=direction;
  return next.waste<=next.root_budget;
}

int main(int argc,char** argv) {
  if(argc!=8) return 2;
  std::ifstream input(argv[1]);
  unsigned long long cap=std::strtoull(argv[2],nullptr,10);
  depth=std::atoi(argv[3]);score_variant=std::atoi(argv[4]);
  typed=std::atoi(argv[5])!=0;
  unsigned long long state_cap=std::strtoull(argv[6],nullptr,10);
  phi_height=std::atoi(argv[7]);
  int num_goals,num_sources;
  input>>N>>bank>>minimum>>num_goals>>num_sources;
  M=N+bank;
  if(N<6 || bank<3 || bank>6 || M>MAX || minimum<3 || minimum%3 || num_goals<1) return 2;
  goals.resize(num_goals);
  for(auto& goal:goals) for(int i=0;i<bank;++i) input>>goal[i];
  preserve_head=true;
  for(const auto& goal:goals) {
    int R=0;for(int i=0;i<3;++i) R+=alpha(goal[i]);
    if(R!=1) preserve_head=false;
  }
  std::vector<Node> nodes;
  std::priority_queue<Entry,std::vector<Entry>,Compare> queue;
  std::unordered_map<std::string,int> visited;
  auto enqueue=[&](Node next,int parent) {
    if(!head_viable(next.c,next.root_budget-next.waste)) return;
    std::string token=key(next);
    auto old=visited.find(token);
    if(old!=visited.end() && old->second<=next.length) return;
    visited[std::move(token)]=next.length;
    next.parent=parent;
    int id=nodes.size();nodes.push_back(next);
    queue.push({score(next),next.length,id});
  };
  for(int source=0;source<num_sources;++source) {
    Node root;root.source=source;
    input>>root.root_budget;
    for(int i=0;i<M;++i) input>>root.c[i];
    for(int i=0;i<M;++i) input>>root.labels[i];
    if(!consistent(root)) {std::cerr<<"Source labels and affine code disagree at root "<<source<<"\n";return 1;}
    if(root.root_budget<0 || root.root_budget>20) return 2;
    enqueue(root,-1);
  }
  if(!input) return 2;
  unsigned long long entered=0;int solution=-1,goal_id=-1;
  bool capped_states=false,depth_truncated=false;
  while(!queue.empty() && entered<cap) {
    int id=queue.top().id;queue.pop();
    Node current=nodes[id];
    if(visited.at(key(current))!=current.length) continue;
    ++entered;
    goal_id=goal(current);
    if(goal_id>=0 && !consistent(current)) return 1;
    if(goal_id>=0) {solution=id;break;}
    if(current.length==depth) {depth_truncated=true;continue;}
    for(int start=0;start<=M-4;++start) for(int direction:{1,-1}) {
      Node next;
      if(update(current,start,direction,next)) enqueue(next,id);
    }
    if(nodes.size()>=state_cap) {capped_states=true;break;}
  }
  std::cout<<"{\"status\":\""<<(solution>=0?"found":capped_states?"state_cap":queue.empty()?"exhausted":"node_cap")
           <<"\",\"nodes\":"<<entered<<",\"states\":"<<visited.size()
           <<",\"stored_nodes\":"<<nodes.size()<<",\"phi_height\":"<<phi_height<<",\"bucket_pruning\":true,\"head_pruning\":true,\"head_states\":"<<head_cache.size()<<",\"depth_truncated\":"<<(depth_truncated?"true":"false");
  if(solution>=0) {
    const Node& final=nodes[solution];
    std::vector<std::pair<int,int>> word;
    for(int at=solution;nodes[at].parent>=0;at=nodes[at].parent)
      word.push_back({nodes[at].start,nodes[at].direction});
    std::reverse(word.begin(),word.end());
    std::cout<<",\"source_index\":"<<final.source<<",\"goal_index\":"<<goal_id
             <<",\"minimum_bulk\":"<<minimum<<",\"budget\":"<<final.root_budget
             <<",\"waste\":"<<final.waste<<",\"wrong_carriers\":"<<final.wrong
             <<",\"phase_A\":[],\"phase_B\":[";
    for(int i=0;i<int(word.size());++i) {
      if(i) std::cout<<',';
      std::cout<<'['<<word[i].first<<','<<word[i].second<<']';
    }
    std::cout<<"],\"output_code\":[";
    for(int i=0;i<M;++i) {
      if(i) std::cout<<',';
      std::cout<<'['<<alpha(final.c[i])<<','<<beta(final.c[i])<<']';
    }
    std::cout<<']';
  }
  std::cout<<"}\n";
}
