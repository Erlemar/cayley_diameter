// Four consecutive omissions expose all four named ranks at their middle mask.
struct TraceFourMarks {
    int n,h,length,stride;
    struct Index {
        int mirror=-1,offset=-1;
        std::array<unsigned char,21> ordinal{};
        std::array<int,21> ends{};
    };
    std::vector<Index> rows;
    std::vector<std::uint16_t> prices;
    template<class Nodes>
    TraceFourMarks(int size,int length_,const char *path,const Nodes &nodes,const std::vector<int> &id,
                   const std::vector<int> &reflected,const std::vector<std::array<int,21>> &ends)
      : n(size),h(n/2),length(length_),stride(h*h*(h+1)),rows(nodes.size()) {
        if (length<4 || length>h) throw std::runtime_error("invalid marked path length");
        for (std::size_t i=0;i<nodes.size();++i) {
            auto &row=rows[i];
            int m=nodes[i].mask,red=0,blue=0;
            row.mirror=id.at(reflected[m]);
            row.ends=ends.at(nodes[i].raw_index);
            for (int x=0;x<n;++x) row.ordinal[x]=(m&(1<<x))?red++:blue++;
        }
        std::ifstream in(path,std::ios::binary);
        std::uint32_t header[2],m;
        if (!in.read(reinterpret_cast<char*>(header),sizeof header) || header[0]!=0x57344d4b ||
            int(header[1])!=n) throw std::runtime_error("invalid four-mark header");
        prices.reserve(nodes.size()*stride);
        std::vector<std::uint16_t> data(stride);
        while (in.read(reinterpret_cast<char*>(&m),sizeof m)) {
            if (!in.read(reinterpret_cast<char*>(data.data()),stride*sizeof(data[0])))
                throw std::runtime_error("incomplete four-mark row");
            int i=id.at(m);
            if (i<0) continue;
            if (rows[i].offset>=0) throw std::runtime_error("repeated four-mark row");
            rows[i].offset=int(prices.size());
            prices.insert(prices.end(),data.begin(),data.end());
        }
        if (!in.eof()) throw std::runtime_error("invalid marked table");
        for (const auto &row:rows) if (row.offset<0) throw std::runtime_error("missing marked row");
    }
    bool single(int i,int a,int b,int c,int z) const {
        const auto &r=rows[i];
        if (!(r.ends[a]&(1<<b))) return false;
        int off=(r.ordinal[a]*h+r.ordinal[b])*(h+1)+r.ordinal[z];
        return prices[r.offset+off]&(1<<r.ordinal[c]);
    }
    bool permits(int i,int o,int a,int b,int c,int z) const {
        auto rel=[&](int x){return (x+n-o)%n;};
        auto mirror=[&](int x){return (h-1-x+n)%n;};
        a=rel(a); b=rel(b); c=rel(c); z=rel(z);
        return single(i,a,b,c,z) && single(rows[i].mirror,mirror(b),mirror(a),mirror(z),mirror(c));
    }
};
