#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <zlib.h>

using Order = std::vector<int>;
using Profile = std::array<int,9>;
constexpr int inf = 64;

struct Lines {
    gzFile file;
    explicit Lines(const char* path) : file(gzopen(path,"rb")) { assert(file); }
    ~Lines() { gzclose(file); }
    bool next(std::string& line) {
        char buf[4096];
        if (!gzgets(file,buf,sizeof(buf))) { assert(gzeof(file)); return false; }
        line = buf;
        assert(!line.empty() && line.back()=='\n');
        return true;
    }
};

Order identity(int n) {
    Order p(n);
    std::iota(p.begin(),p.end(),0);
    return p;
}

Order inverse(const Order& p) {
    Order q(p.size());
    for (int i=0;i<int(p.size());i++) q.at(p[i])=i;
    return q;
}

Order mirror(const Order& p) {
    int n=int(p.size());
    Order q(n);
    for (int i=0;i<n;i++) q[i]=n-1-p[n-1-i];
    return q;
}

int inversions(const Order& p) {
    int count=0;
    for (int i=0;i<int(p.size());i++)
        for (int j=0;j<i;j++) count+=p[j]>p[i];
    return count;
}

void rotate_four(Order& p,int move) {
    assert(move && std::abs(move)<=int(p.size())-3);
    auto at=p.begin()+std::abs(move)-1;
    std::rotate(at,at+(move>0?1:3),at+4);
}

Order part(const Order& p,int begin,int end) {
    Order v(p.begin()+begin,p.begin()+end);
    for (int& x:v) x-=begin;
    return v;
}

bool compatible(const Profile& a,const Profile& b) {
    for (int i=0;i<9;i++) for (int j=0;j<9;j++) {
        int rounding=2*((i/3+j%3)%3+(i%3+j/3)%3);
        if (a[i]+b[j]+rounding<=72) return true;
    }
    return false;
}

std::map<Order,Profile> load_interfaces(const char* path) {
    Lines file(path);
    std::map<Order,Profile> result;
    std::string line;
    while (file.next(line)) {
        std::istringstream row(line);
        std::string name;
        int count;
        row>>name>>count;
        Order p;
        for (char x:name) p.push_back(x<='9'?x-'0':x-'a'+10);
        assert(p.size()==12 && inversions(p)%2);
        Profile prices;
        prices.fill(255);
        while (count--) {
            int first,last,m;
            row>>first>>last;
            Order u=p,v=identity(12);
            for (int j=0;j<first;j++) { row>>m; rotate_four(u,m); }
            for (int j=0;j<last;j++) { row>>m; rotate_four(v,m); }
            for (int& x:u) x=v[x];
            assert(*std::min_element(u.begin(),u.begin()+6)==6);
            int i=inversions(part(u,0,6)),j=inversions(part(u,6,12));
            int idx=3*(i%3)+j%3;
            assert(prices[idx]==255);
            prices[idx]=3*(first+last)+i+j;
        }
        assert(result.emplace(p,prices).second);
    }
    assert(result.size()==15815);
    return result;
}

struct Shape {
    Order p;
    int type;
    std::array<std::array<int,13>,13> fragments;
};

struct Inventory {
    std::map<Order,int> index;
    std::map<Order,int> names;
    std::vector<Shape> hard;
    std::vector<std::vector<bool>> compatible_types;

    explicit Inventory(const std::map<Order,Profile>& profiles) {
        std::map<Profile,int> ids;
        for (auto& kv:profiles) if (!ids.count(kv.second))
            ids.emplace(kv.second,int(ids.size()));
        std::vector<bool> missing(ids.size());
        compatible_types.assign(ids.size(),std::vector<bool>(ids.size()));
        for (auto& a:ids) for (auto& b:ids) {
            bool ok=compatible(a.first,b.first);
            compatible_types[a.second][b.second]=ok;
            if (!ok) missing[a.second]=true;
        }
        for (auto& kv:profiles) if (missing[ids.at(kv.second)]) {
            Shape s;
            s.p=kv.first;
            s.type=ids.at(kv.second);
            for (auto& row:s.fragments) row.fill(-1);
            Order cuts{0};
            int maximum=-1;
            for (int j=0;j<12;j++) {
                maximum=std::max(maximum,s.p[j]);
                if (maximum==j) cuts.push_back(j+1);
            }
            for (int a:cuts) for (int b:cuts) if (a<=b) {
                auto key=part(s.p,a,b);
                auto entry=index.emplace(key,int(index.size()));
                s.fragments[a][b]=entry.first->second;
            }
            names.emplace(s.p,int(hard.size()));
            hard.push_back(s);
        }
        assert(hard.size()==1199 && index.size()==3297);
    }
};

struct Tile {
    Order p,front,back;
    int offset;
    void check() const {
        Order q=p,ordered=q;
        std::sort(ordered.begin(),ordered.end());
        assert(ordered==identity(int(q.size())));
        assert(0<=offset && offset<=int(q.size()));
        for (int m:front) rotate_four(q,m);
        std::rotate(q.begin(),q.begin()+offset,q.end());
        for (int m:back) rotate_four(q,m);
        assert(q==ordered);
    }
    static void advance(int& l,int& r,int m) {
        int start=std::abs(m)-1,left=l-start,right=r-start;
        if (left>=1 && left<=3) l-=m>0?1:left;
        if (right>=1 && right<=3) r+=m>0?4-right:1;
    }
    bool guards(int cut) const {
        int l=cut,r=cut,L=cut,R=cut;
        for (int m:front) advance(l,r,m);
        for (auto j=back.rbegin();j!=back.rend();++j) advance(L,R,-*j);
        return r<=offset+L && R<=int(p.size())-offset+l;
    }
    void word(std::istream& row,int split) {
        int move;
        while (row>>move) (int(front.size())<split?front:back).push_back(move);
        assert(int(front.size())==split);
    }
};

using Prices=std::array<signed char,5>;

struct Shells {
    const Inventory& inv;
    int nfrag;
    std::vector<Prices> price;
    explicit Shells(const Inventory& inventory) : inv(inventory),nfrag(int(inv.index.size())),price(nfrag*nfrag) {
        for (auto& v:price) v.fill(inf);
    }
    void read(const char* path) {
        Lines source(path);
        std::string line;
        int count=0;
        while (source.next(line)) {
            std::istringstream row(line);
            Tile t;
            std::string name;
            int split;
            row>>name>>t.offset>>split;
            for (char x:name) t.p.push_back(x-'A');
            t.word(row,split);
            t.check();
            int n=int(t.p.size()),e=t.offset;
            assert(n%3==0 && e%3==0 && n<=24);
            if (e>12) continue;
            int charge=int(t.front.size()+t.back.size())-e*(n-e)/3;
            for (int d=std::max(0,n-12);d<=std::min(12,n);d++) {
                auto a=inv.index.find(part(t.p,0,d)),b=inv.index.find(part(t.p,d,n));
                if (a==inv.index.end() || b==inv.index.end() || !t.guards(d)) continue;
                auto& val=price[nfrag*a->second+b->second][e/3];
                val=std::min<int>(val,charge);
            }
            ++count;
        }
        std::cout<<"Read "<<count<<" shell words at eligible offsets\n";
    }
    bool covers(const Shape& left,const Shape& right) const {
        // Remaining inner pieces are the suffix after a and the prefix ending at b.
        int cost[13][13][5];
        for (auto& row:cost) for (auto& cell:row) std::fill(cell,cell+5,inf);
        cost[12][0][0]=0;
        for (int size=3;size<=24;size+=3) {
            for (int a=std::max(0,12-size);a<=std::min(12,24-size);a++) {
                int b=size-12+a;
                if (left.fragments[a][a]<0 || right.fragments[b][b]<0) continue;
                for (int width=3;width<=size;width+=3) {
                    for (int l=std::max(0,width-b);l<=std::min(width,12-a);l++) {
                        int r=width-l,i=left.fragments[a][a+l],j=right.fragments[b-r][b];
                        if (i<0 || j<0) continue;
                        auto& costs=price[nfrag*i+j];
                        for (int e=0;e<=std::min(4,width/3);e++) if (costs[e]<inf) {
                            for (int off=e;off<=4;off++) {
                                int earlier=cost[a+l][b-r][off-e];
                                if (earlier<inf) cost[a][b][off]=std::min(cost[a][b][off],earlier+costs[e]);
                            }
                        }
                    }
                }
            }
        }
        return cost[0][12][4]<=0;
    }
};

int main(int argc,char** argv) {
    if (argc<4 || argc>5) {
        std::cerr<<"Usage: verify_twelve_bin_cover interfaces.gz shells.gz pairs.gz [missing-output]\n";
        return 2;
    }
    Inventory inv(load_interfaces(argv[1]));
    Shells shells(inv);
    shells.read(argv[2]);
    int count=int(inv.hard.size()),words=0;
    std::vector<bool> proved(count*count);
    Lines files(argv[3]);
    std::string row;
    while (files.next(row)) {
        std::istringstream is(row);
        int a,b,k;
        is>>a>>b>>k;
        const Order& u=inv.hard.at(a).p;
        const Order& v=inv.hard.at(b).p;
        Tile t;
        t.p=u;
        for (int x:v) t.p.push_back(12+x);
        t.offset=12;
        t.word(is,k);
        t.check();
        assert(t.front.size()+t.back.size()<=48 && t.guards(12));
        for (Order q:{t.p,inverse(t.p),mirror(t.p),inverse(mirror(t.p))}) {
            int i=inv.names.at(part(q,0,12)),j=inv.names.at(part(q,12,24));
            proved[i*count+j]=true;
        }
        ++words;
    }
    std::ofstream missing;
    if (argc==5) missing.open(argv[4]);
    long candidates=0,rooted=0,covered=0,remaining=0;
    for (int a=0;a<count;a++) for (int b=0;b<count;b++) {
        auto& u=inv.hard[a];
        auto& v=inv.hard[b];
        if (inv.compatible_types[u.type][v.type]) continue;
        candidates++;
        if (proved[a*count+b]) { covered++; continue; }
        if (shells.covers(u,v)) { rooted++; continue; }
        remaining++;
        if (missing) missing<<a<<" "<<b<<"\n";
    }
    std::cout<<candidates<<" ordered exceptions, "<<words<<" literal words covering "<<covered
             <<", "<<rooted<<" nested certificates, "<<remaining<<" remaining\n";
    assert(candidates==1435009);
    return remaining && argc==4 ? 1 : 0;
}
