// Complete bounded-depth affine search.  The only pruning inequalities are
// ell(w)<=3N and, when 3|n, each translated affine bucket potential<=2N.
// Rotation/reflection conjugation and inversion preserve the distance to id.
#define main restored_fixed_solver_main
#include "/home/artgor/cayley/theory/diameter/exact_upper_codex/lift_solver.cpp"
#undef main
#include <cstring>
#include <limits>
#include <string>

class StrictSolver {
public:
    explicit StrictSolver(int n, std::uint64_t cap, bool symmetry)
        : n_(n), cap_(cap), symmetry_(symmetry), primitive_(n, cap) {}

    int bucket(const State& w) const {
        if (n_ % 3) return 0;
        int maximum = 0;
        for (int shift = 0; shift < 3; ++shift) {
            int total = 0;
            for (int i = 0; i < n_; ++i)
                total += std::abs(floor_div(w[i]-shift,3)-floor_div(i-shift,3));
            maximum = std::max(maximum,total);
        }
        return maximum;
    }

    State inverse(const State& w) const {
        State out(n_);
        for (int i = 0; i < n_; ++i) {
            int q = floor_div(w[i],n_);
            out[w[i]-q*n_] = i-q*n_;
        }
        return out;
    }

    State reflect(const State& w) const {
        State out(n_);
        for (int i = 0; i < n_; ++i) out[i] = n_-1-w[n_-1-i];
        return out;
    }

    std::string key(const State& w, int remaining) const {
        State best;
        auto consider = [&](const State& base) {
            int minimum = std::numeric_limits<int>::max();
            for (int r = 0; r < n_; ++r) minimum = std::min(minimum,base[r]-r);
            for (int r = 0; r < n_; ++r) {
                if (base[r]-r != minimum) continue;
                State candidate(n_);
                for (int i = 0; i < n_; ++i)
                    candidate[i] = primitive_.label(base,i+r)-r;
                if (best.empty() || candidate < best) best = std::move(candidate);
            }
        };
        consider(w);
        if (symmetry_) {
            State inv = inverse(w);
            consider(inv);
            consider(reflect(w));
            consider(reflect(inv));
        }
        std::string out;
        out.reserve(2*(n_+1));
        for (int value : best) {
            if (value < -32768 || value > 32767) throw std::runtime_error("State key overflow");
            std::int16_t packed = static_cast<std::int16_t>(value);
            out.append(reinterpret_cast<const char*>(&packed),sizeof(packed));
        }
        if (remaining > 32767) throw std::runtime_error("Depth key overflow");
        std::int16_t depth = static_cast<std::int16_t>(remaining);
        out.append(reinterpret_cast<const char*>(&depth),sizeof(depth));
        return out;
    }

    bool solve(const State& w, int value, int remaining) {
        if (value == 0) {
            for (int i=0;i<n_;++i) if (w[i] != i) throw std::runtime_error("Nonidentity length zero");
            return true;
        }
        if (remaining <= 0 || value > 3*remaining) return false;
        if (bucket(w) > 2*remaining) { ++bucket_prunes; return false; }
        std::string memo = key(w,remaining);
        if (failed.contains(memo)) return false;
        if (++nodes > cap_) { capped=true; return false; }
        struct Next { int dl, potential, priority, i, d; State w; };
        std::vector<Next> moves;
        for (int i=0;i<n_;++i) {
            std::array<int,4> window;
            for (int k=0;k<4;++k) window[k]=primitive_.label(w,i+k);
            for (int d : {1,-1}) {
                int dl=0;
                if (d==1) for (int k=1;k<4;++k) dl+=window[0]>window[k]?-1:1;
                else for (int k=0;k<3;++k) dl+=window[k]>window[3]?-1:1;
                if (value+dl > 3*(remaining-1)) continue;
                State next=primitive_.apply(w,i,d);
                int potential=bucket(next);
                if (potential > 2*(remaining-1)) { ++bucket_prunes; continue; }
                int actor=d==1?window[0]-i:window[3]-i-3;
                moves.push_back({dl,potential,-std::abs(actor),i,d,std::move(next)});
            }
        }
        std::sort(moves.begin(),moves.end(),[](const Next& a,const Next& b) {
            return std::tie(a.dl,a.potential,a.priority,a.i,a.d)<std::tie(b.dl,b.potential,b.priority,b.i,b.d);
        });
        for (const Next& next : moves) {
            path.emplace_back(next.i,next.d);
            if (solve(next.w,value+next.dl,remaining-1)) return true;
            path.pop_back();
            if (capped) return false;
        }
        failed.insert(std::move(memo));
        return false;
    }

    std::uint64_t nodes=0,bucket_prunes=0;
    bool capped=false;
    std::vector<std::pair<int,int>> path;
    std::unordered_set<std::string> failed;

private:
    int n_;
    std::uint64_t cap_;
    bool symmetry_;
    Solver primitive_;
};

int main(int argc,char** argv) {
    int n=argc>1?std::atoi(argv[1]):0;
    if(n<4 || (argc!=n+4 && argc!=n+5)) return 2;
    int remaining=std::atoi(argv[2]);
    std::uint64_t cap=std::strtoull(argv[3],nullptr,10);
    if(remaining<0 || cap==0) return 2;
    State w(n);
    for(int i=0;i<n;++i)w[i]=std::atoi(argv[4+i]);
    bool symmetry=argc==n+4 || std::atoi(argv[n+4])!=0;
    Solver primitive(n,cap);
    StrictSolver solver(n,cap,symmetry);
    int E=primitive.length(w);
    int P=solver.bucket(w);
    bool ok=solver.solve(w,E,remaining);
    std::cout << "{\"status\":\"" << (ok?"found":solver.capped?"capped":"exhausted")
              << "\",\"nodes\":" << solver.nodes << ",\"bucket_prunes\":" << solver.bucket_prunes
              << ",\"failed_states\":" << solver.failed.size() << ",\"E\":" << E
              << ",\"bucket\":" << P << ",\"symmetry\":" << (symmetry?"true":"false") << ",\"path\":[";
    for(std::size_t i=0;i<solver.path.size();++i) {
        if(i)std::cout<<',';
        std::cout<<'['<<solver.path[i].first<<','<<solver.path[i].second<<']';
    }
    std::cout<<"]}\n";
}
