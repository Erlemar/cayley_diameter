// Conditional maximum two-sided costs for a known prefix of target ranks and
// componentwise maximal cost vectors for a specified pair of endpoint sites.
struct LocalRankPrices {
    using Packed=std::array<unsigned char,26>;
    using Key=std::uint64_t;
    int width;
    std::array<std::vector<Packed>,8> prefixes;
    struct Endpoint { int first,last; Row costs; };
    std::vector<Endpoint> endpoints;

    static int append(int w,int length,int code,int& used,int site) {
        int digit=site-__builtin_popcount(unsigned(used&((1<<site)-1)));
        used|=1<<site;
        return code*(w-length)+digit;
    }

    LocalRankPrices(int w,const std::string& directory):width(w) {
        Census census(w);
        std::vector<Bits> distances;
        for (int e=0; e<=w/2; ++e) {
            if (w<12) {
                distances.push_back(census.explore(e));
            } else {
                std::ifstream in(directory+"/w4_packet_radius_"+std::to_string(e)+".bin",std::ios::binary);
                distances.emplace_back(census.total);
                in.read(reinterpret_cast<char*>(distances.back().data()),census.total);
                if (!in || in.peek()!=std::char_traits<char>::eof()) throw std::runtime_error("Invalid twelve-site table");
            }
        }
        int choices=1;
        for (int k=0; k<=7; ++k) {
            if (k) choices*=w-k+1;
            prefixes[k].resize(choices);
        }
        std::vector<int> high_prefix(census.high.size),high_last(census.high.size);
        int split=census.split, tail=1;
        for (int j=split; j<7; ++j) tail*=w-j;
        for (int id=0; id<census.high.size; ++id) {
            const auto& order=census.high.orders[id];
            int used=0;
            for (int j=0; j<7-split; ++j) {
                int at=int(std::find(order.begin(),order.end(),j)-order.begin());
                high_prefix[id]=append(w-split,j,high_prefix[id],used,at);
            }
            high_last[id]=int(std::find(order.begin(),order.end(),w-split-1)-order.begin());
        }
        std::vector<std::unordered_set<Key>> groups(w*w);
        State s=0;
        for (int m : census.masks) {
            Row low,high;
            for (int j=0; j<w; ++j) ((m&(1<<j)) ? low : high).push_back(j);
            for (const auto& order : census.low.orders) {
                int used=0, prefix=0,first=-1;
                for (int j=0; j<split; ++j) {
                    int site=low[std::find(order.begin(),order.end(),j)-order.begin()];
                    if (!j) first=site;
                    prefix=append(w,j,prefix,used,site);
                }
                for (int id=0; id<census.high.size; ++id,++s) {
                    State inverse=census.inverse(s);
                    int sign=distances[0][s]%2;
                    Key key=sign;
                    auto& prices=prefixes[7][prefix*tail+high_prefix[id]];
                    for (int e=0; e<=w; ++e) {
                        int val=e<=w/2 ? distances[e][inverse] : distances[w-e][s];
                        if (val>=32 || val%2!=(sign+e*(w-e))%2) throw std::logic_error("Invalid interval price");
                        key=16*key+val/2;
                        prices[13*sign+e]=std::max<int>(prices[13*sign+e],val);
                    }
                    groups[first*w+high[high_last[id]]].insert(key);
                }
            }
        }
        if (s!=census.total) throw std::logic_error("Incomplete local census");
        for (int k=7; k>0; --k) for (std::size_t i=0; i<prefixes[k].size(); ++i) {
            auto& parent=prefixes[k-1][i/(w-k+1)];
            for (int j=0; j<26; ++j) parent[j]=std::max(parent[j],prefixes[k][i][j]);
        }
        for (int pair=0; pair<w*w; ++pair) {
            std::vector<Key> keys(groups[pair].begin(),groups[pair].end());
            std::sort(keys.rbegin(),keys.rend());
            std::vector<Row> front;
            for (Key key : keys) {
                int sign=int(key>>(4*(w+1)));
                Row row(w+1);
                for (int e=w; e>=0; --e) {
                    row[e]=2*int(key%16)+(sign+e*(w-e))%2;
                    key/=16;
                }
                bool dominated=false;
                for (const auto& larger : front) {
                    if (larger[0]%2!=sign) continue;
                    int i=0;
                    while (i<=w && larger[i]>=row[i]) ++i;
                    if (i>w) {dominated=true; break;}
                }
                if (!dominated) front.push_back(row);
            }
            for (const Row& row : front) endpoints.push_back({pair/w,pair%w,row});
        }
        const int expected[]={436,655,2158,4759};
        if (int(endpoints.size())!=expected[w-9]) throw std::logic_error("Wrong number of endpoint profiles");
        std::cout<<"Width "<<w<<" endpoint profiles "<<endpoints.size()<<" prefix classes "<<choices<<std::endl;
    }
};
