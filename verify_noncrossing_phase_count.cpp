// Count distinct labeled destination rotations through centroids of bicolored trees.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Count=std::uint64_t;
using Histogram=std::array<unsigned char,21>;
struct Shape {
    int size=1,root_color=1;
    Count orders=1;
    std::array<Histogram,2> lengths{};
};

class Census {
    const int n,vertices;
    std::vector<Shape> rooted;
    std::vector<int> children;
    Count choose[23][23]{},multiplicity[22][22]{};

    Shape join() const {
        Shape out;
        int same=0,previous=-1;
        for (int j=0;j<int(children.size());++j) {
            int id=children[j];
            const Shape& child=rooted[id];
            out.size+=child.size;
            out.root_color+=child.size-child.root_color;
            same=id==previous?same+1:1;
            previous=id;
            out.orders=out.orders*(j+1)/same*child.orders;
            for (int root=0;root<=1;++root) {
                int d=root?child.size:vertices-child.size;
                ++out.lengths[root][d%n];
                for (int x=0;x<n;++x)
                    out.lengths[root][x]+=child.lengths[1-root][x];
            }
        }
        return out;
    }

    void record(int blocks,const Histogram& hist,Count weight) {
        int total=0,arrows=0;
        for (int d=0;d<n;++d) {total+=d*hist[d];arrows+=hist[d];}
        if (arrows!=n || total%n) throw std::logic_error("Incorrect tree displacements");
        int wind=total/n,q=n-blocks,phases=0;
        for (int s=0;s<n;++s) {
            int next=q+n-1-2*wind;
            phases+=q+next==n-1;
            wind+=1-hist[n-1-s];
            q=next;
        }
        if (!phases || q!=n-blocks || wind!=total/n)
            throw std::logic_error("Incorrect phase recurrence");
        multiplicity[blocks][phases]+=weight;
    }

    void multisets(int left,int first,int largest,bool centered) {
        if (!left) {
            Shape tree=join();
            if (!centered) {rooted.push_back(tree);return;}
            int degree=int(children.size());
            if ((n*tree.orders)%degree) throw std::logic_error("Nonintegral root weight");
            Count weight=n*tree.orders/degree;
            record(tree.root_color,tree.lengths[1],weight);
            record(vertices-tree.root_color,tree.lengths[0],weight);
            return;
        }
        for (int id=first;id<int(rooted.size());++id) {
            int size=rooted[id].size;
            if (size>left || size>largest) break;
            children.push_back(id);
            multisets(left-size,id,largest,centered);
            children.pop_back();
        }
    }
public:
    explicit Census(int sites):n(sites),vertices(n+1) {
        for (int a=0;a<=22;++a) {
            choose[a][0]=choose[a][a]=1;
            for (int b=1;b<a;++b) choose[a][b]=choose[a-1][b-1]+choose[a-1][b];
        }
    }
    void run() {
        int half=vertices/2;
        for (int size=1;size<=half;++size)
            multisets(size-1,0,size-1,false);
        // A unique centroid can have either color. With two centroids,
        // place the black one first, which fixes the central-edge orientation.
        multisets(n,0,(vertices-1)/2,true);
        if (vertices%2==0) for (const Shape& black:rooted) if (black.size==half)
            for (const Shape& white:rooted) if (white.size==half) {
                Histogram hist{};
                for (int d=0;d<n;++d) hist[d]=black.lengths[1][d]+white.lengths[0][d];
                ++hist[half];
                record(black.root_color+half-white.root_color,hist,n*black.orders*white.orders);
            }
        std::array<std::array<Count,22>,2> sums{};
        for (int k=1;k<=n;++k) {
            Count row=0;
            for (int s=1;s<=n;++s) {
                row+=multiplicity[k][s];
                sums[(n-k)%2][s]+=multiplicity[k][s];
            }
            if (row!=choose[n][k]*choose[n][k-1]/n)
                throw std::logic_error("Narayana number mismatch");
        }
        for (int sign=0;sign<2;++sign) for (int s=1;s<=n;++s) if (sums[sign][s])
            std::cout<<"Site "<<n<<" sign "<<sign<<" phases "<<s<<" relative "<<sums[sign][s]<<'\n';
        std::cout.flush();
    }
};
}

int main(int argc,char** argv) {
    if (argc!=2) return 2;
    int n=std::stoi(argv[1]);
    if (n<3 || n>21) return 2;
    Census(n).run();
}
