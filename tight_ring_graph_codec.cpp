// Encode sorted base-six window lists or vertex potentials as positive key differences.
// Usage: codec pack|unpack WIDTH edges|potential < input > output
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using Number=std::uint64_t;

void put_varint(Number v) {
    while(v>=128){std::cout.put(char(128+(v&127)));v>>=7;}
    std::cout.put(char(v));
}

bool get_varint(Number& v) {
    v=0;
    for(unsigned shift=0;shift<=63;shift+=7) {
        int ch=std::cin.get();
        if(ch<0){
            if(shift==0 && std::cin.eof())return false;
            throw std::runtime_error("Truncated integer");
        }
        if(shift==63 && ch>1)throw std::runtime_error("Integer overflow");
        v|=Number(ch&127)<<shift;
        if(ch<128)return true;
    }
    throw std::runtime_error("Overlong integer");
}

int main(int argc,char** argv) {
    try {
        if(argc!=4)throw std::invalid_argument("Supply pack or unpack, word width, and edges or potential");
        int width=std::stoi(argv[2]);
        std::string mode=argv[1],kind=argv[3];
        if(width<1 || width>22 || (kind!="edges" && kind!="potential") || (mode!="pack" && mode!="unpack"))
            throw std::invalid_argument("Invalid mode, kind or width");
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        Number limit=1,previous=0; // keys are shifted up by one to include the all-zero word
        for(int j=0;j<width;++j)limit*=6;
        if(mode=="pack") {
            std::string row;
            while(std::getline(std::cin,row)){
                if(int(row.size())<width)throw std::runtime_error("Short word");
                Number key=0;
                for(int j=0;j<width;++j){
                    if(row[j]<'0'||row[j]>'5')throw std::runtime_error("Invalid digit");
                    key=6*key+unsigned(row[j]-'0');
                }
                ++key;
                if(key<=previous)throw std::runtime_error("Input must be strictly sorted");
                put_varint(key-previous);
                previous=key;
                if(kind=="edges"){
                    if(int(row.size())!=width)throw std::runtime_error("Trailing data");
                }else{
                    if(int(row.size())<=width+1 || row[width]!=' ')throw std::runtime_error("Missing potential");
                    int value;
                    auto end=row.data()+row.size();
                    auto status=std::from_chars(row.data()+width+1,end,value);
                    if(status.ec!=std::errc{} || status.ptr!=end)throw std::runtime_error("Invalid potential");
                    put_varint(value<0?Number(-2LL*value-1):Number(2LL*value));
                }
            }
            if(!std::cin.eof())throw std::runtime_error("Read failed");
        }else{
            std::string word(width,'0');
            Number gap;
            while(get_varint(gap)){
                if(!gap || gap>limit-previous)throw std::runtime_error("Key outside the declared width");
                previous+=gap;
                Number key=previous-1;
                for(int j=width-1;j>=0;--j){word[j]=char('0'+key%6);key/=6;}
                std::cout<<word;
                if(kind=="potential"){
                    Number v;
                    if(!get_varint(v) || v>std::numeric_limits<std::uint32_t>::max())
                        throw std::runtime_error("Invalid encoded potential");
                    std::int64_t h=v%2?-std::int64_t(v/2)-1:std::int64_t(v/2);
                    std::cout<<' '<<h;
                }
                std::cout<<'\n';
            }
        }
        if(!std::cout)throw std::runtime_error("Write failed");
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
