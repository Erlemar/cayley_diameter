// Project the full four-boundary relation when some ranks are unassigned.
struct PartialMarks {
    static constexpr int stride=11*11*12;
    std::vector<int> offsets=std::vector<int>(N,-1),mirror=std::vector<int>(N);
    std::vector<std::uint16_t> prices;
    static int cell(int a,int b,int z) {return (a*11+b)*12+z;}
    static int ordinal(int mask,int x){return pc(mask&(bit(x)-1));}
    static int flip(int x){return x<0?-1:norm(9-x);}
    void load(const char *path) {
        std::ifstream in(path,std::ios::binary);
        std::uint32_t header[2],m;
        if (!in.read((char*)header,8) || header[0]!=0x57344d4b || header[1]!=21)
            throw std::runtime_error("four-mark table header");
        for (int mask=1;mask<N;++mask)
            mirror[mask]=mirror[mask&(mask-1)]|bit(flip(__builtin_ctz(unsigned(mask))));
        std::array<std::uint16_t,1100> raw;
        while(in.read((char*)&m,4)) {
            if (!in.read((char*)raw.data(),2200) || m>=N || pc(m)!=10 || offsets[m]>=0)
                throw std::runtime_error("four-mark row");
            int offset=prices.size();offsets[m]=offset;
            prices.resize(offset+stride,0);
            auto p=prices.data()+offset;
            for (int a=0;a<10;++a) for (int b=0;b<10;++b) for (int z=0;z<11;++z){
                int bits=raw[(10*a+b)*11+z];
                if (!bits) continue;
                p[cell(a,b,z)]=bits;
                for (int i:{a,10}) for(int j:{b,10}) {
                    p[cell(i,j,z)]|=bits;
                    p[cell(i,j,11)]|=bits;
                }
            }
        }
        if (!in.eof() || prices.empty()) throw std::runtime_error("four-mark table incomplete");
    }
    bool one(int m,int a,int b,int c,int z) const {
        int off=offsets[m];
        if (off<0) return false;
        if ((a>=0 && !(m&bit(a))) || (b>=0 && !(m&bit(b))) ||
                (c>=0 && (m&bit(c))) || (z>=0 && (m&bit(z)))) return false;
        int u=a<0?10:ordinal(m,a),v=b<0?10:ordinal(m,b),w=z<0?11:ordinal(full^m,z);
        int entry=prices[off+cell(u,v,w)];
        return c<0?bool(entry):(entry&bit(ordinal(full^m,c)))!=0;
    }
    bool permits(int m,int a,int b,int c,int z) const {
        return one(m,a,b,c,z) && one(mirror[m],flip(b),flip(a),flip(z),flip(c));
    }
};
