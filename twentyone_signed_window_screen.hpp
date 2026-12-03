// Necessary marked-window tests for any board outside its signed 21-site budget.
#pragma once
#define WRAPPED4_CONSECUTIVE_TRACE_LIBRARY
#include "verify_twentyone_consecutive_trace.cpp"

namespace {
struct SignedWindowScreen {
    Graph g;
    Consecutive trace;
    std::vector<int> id;
    SignedWindowScreen(const std::string& directory,int cap):
        SignedWindowScreen(21,directory+"/priority-projected"+std::to_string(cap),
                            directory+"/priority-edges"+std::to_string(cap),
                            directory+"/priority-projected"+std::to_string(cap)+".bin") {}
    SignedWindowScreen(int n,const std::string& graph,const std::string& edges,const std::string& marks):
        g(n,graph.c_str(),-1,-1,marks.c_str(),4),
        trace(g,edges.c_str()),id(1<<n,-1){
        for(int i=0;i<int(g.nodes.size());++i)id[g.nodes[i].mask]=i;
    }
    bool pass(int o,int mask,int a,int b,int c,int z) const {
        int i=id[g.relative(mask,o)];
        if(i<0)return false;
        int front=(c-o+g.n)%g.n,back=(z-o+g.n)%g.n;
        const auto& node=g.nodes[i];
        return (node.edge[1].sites&(1<<front)) && (node.edge[0].sites&(1<<back)) &&
               !(trace.by_vertex[i][0].forbidden[back]&(1<<front)) &&
               g.marks->permits(i,o,a,b,c,z);
    }
    bool all(const std::array<int,21>& b) const {
        int mask=0;for(int r=0;r<g.h;++r)mask|=1<<b[r];
        for(int o=0;o<g.n;++o){
            int last=(o+g.h-1)%g.n,enter=(o+g.h)%g.n,previous=(o+g.n-1)%g.n;
            if(!pass(o,mask,b[o],b[last],b[enter],b[previous]))return false;
            mask^=(1<<b[o])|(1<<b[enter]);
        }
        return true;
    }
};
}
