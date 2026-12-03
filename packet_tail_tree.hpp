#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

struct TrieNode {int first=0,last=0,children=-1;std::uint16_t mask=0;};
template<int m> struct PacketTailTree {
    std::vector<std::uint64_t> rows;
    std::vector<TrieNode> nodes;
    static int site(int d){return d&1 ? m-1-d/2 : d/2;}
    static int digit(std::uint64_t row,int d){return (row>>(4*(m-1-d)))&15;}
    void add(const std::vector<int>& p){
        std::uint64_t key=0;for(int j=0;j<m;j++)key=(key<<4)|p[site(j)];rows.push_back(key);
    }
    void build(int id,int first,int last,int depth){
        nodes[id].first=first;nodes[id].last=last;
        if(last-first<=6 || depth>=m-1)return;
        std::array<int,m+1> bounds{};int count=0,mask=0;
        for(int i=first;i<last;){
            int v=digit(rows[i],depth);mask|=1<<v;bounds[count++]=i;
            do{++i;}while(i<last && digit(rows[i],depth)==v);
        }
        bounds[count]=last;int base=int(nodes.size());
        nodes[id].children=base;nodes[id].mask=mask;nodes.resize(base+count);
        for(int j=0;j<count;j++)build(base+j,bounds[j],bounds[j+1],depth+1);
    }
    void finish(){std::sort(rows.begin(),rows.end());nodes.resize(1);build(0,0,int(rows.size()),0);}
};
