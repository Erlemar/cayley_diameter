#define BANK_TILE_LIBRARY
#include "/home/artgor/cayley/theory/diameter/exact_upper_codex/bank_tile_language.cpp"

int main(int argc,char** argv) {
  if(argc!=3) return 2;
  std::ifstream input(argv[1]);
  int alphabet,banks,largest;
  input>>alphabet>>banks>>largest;
  if(alphabet!=16||banks!=4||largest!=3) return 2;
  for(int size=1;size<=3;++size) {
    tiles[size].resize(1<<(4*size));
    for(auto& P:tiles[size]) for(auto& M:P) input>>M;
  }
  if(!input) return 2;
  for(int matrix=0;matrix<65536;++matrix)
    for(int mask=1;mask<16;++mask)
      row_union[matrix][mask]=row_union[matrix][mask&(mask-1)]|
        ((matrix>>(4*__builtin_ctz(mask)))&15);
  std::ifstream words(argv[2]);
  std::string word;
  words>>word;
  if(word.size()<8||word.size()%2) return 2;
  std::vector<int> pairs;
  Node state;
  int parity=0;
  for(size_t i=0;i<word.size();i+=2) {
    const std::string alphabet_text="IABC";
    auto a=alphabet_text.find(word[i]),b=alphabet_text.find(word[i+1]);
    if(a==std::string::npos||b==std::string::npos) return 2;
    int x=4*int(a)+int(b);
    pairs.push_back(x);
    state=next_node(state,x);
    parity^=(a!=0)^(b!=0);
  }
  bool result=accepts_node(state);
  bool consistency=check_word(pairs);
  std::cout<<"{\"accepted\":"<<(result?"true":"false")
           <<",\"existing_parser_brute_consistency\":"<<(consistency?"true":"false")
           <<",\"letters\":"<<word.size()<<",\"pairs\":"<<pairs.size()
           <<",\"parity\":"<<parity<<"}\n";
  return result||!consistency?1:0;
}
