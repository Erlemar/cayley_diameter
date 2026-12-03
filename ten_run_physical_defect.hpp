// Lower-bound the exact relative defect of every lift of a reduced width vector.
// Each increment is a nonnegative multiple of three. An inversion forces the
// difference of the two displacements to grow by the extra widths between
// their source starts and between their target starts.
struct PhysicalFloor {
    Order last_order,last_base;
    int colour=-1;
    std::array<int,3> allowed{};
    std::uint64_t calls=0,layouts=0,impossible=0;

    void prepare(const Order& target,const Widths& weights,int red) {
        ++layouts;last_order=target;colour=red;last_base.assign(weights.w.begin(),weights.w.begin()+k);
        int prefix[k],dest[k],move[k],lo[k],hi[k],length=0,eligible=0,signed_q=0,unit=0;
        int positive_neighbors[k]{},negative_neighbors[k]{};
        for(int i=0;i<k;++i){prefix[i]=length;length+=last_base[i];if(last_base[i]==1)unit|=1<<i;}
        // At most 31 sites move and at most three internal fixed widths remain,
        // each represented by at most four sites.
        int free_width=3*((43-length)/3),at=0;
        for(int i:target){dest[i]=at;at+=last_base[i];}
        for(int i=0;i<k;++i){
            move[i]=dest[i]-prefix[i];
            signed_q+=last_base[i]*move[i]*((red&(1<<i))?1:-1);
            for(int j=0;j<i;++j)if(dest[j]>dest[i]){
                signed_q-=last_base[j]*last_base[i];positive_neighbors[j]|=1<<i;negative_neighbors[i]|=1<<j;
            }
        }
        for(int i=0;i<k;++i){
            lo[i]=move[i]-((negative_neighbors[i]&~unit)?free_width:0);
            hi[i]=move[i]+((positive_neighbors[i]&~unit)?free_width:0);
            if(red&(1<<i))lo[i]=std::max(lo[i],0);
            else hi[i]=std::min(hi[i],0);
            if(lo[i]<=0 && hi[i]>=0 && move[i]%3==0)eligible|=1<<i;
        }
        const int full=(1<<k)-1;
        allowed.fill(100);
        // A fixed piece is isolated from the donor, and at most three are internal.
        eligible&=~(1|(1<<(k-1))|(1<<target.front())|(1<<target.back()));
        for(int fixed=eligible;;fixed=(fixed-1)&eligible){
            if(!(fixed&(fixed<<1)) && population(fixed)<=3){
                int lower[k],upper[k];bool viable=true;int movable=full^fixed;
                int min_sites=0,max_fixed=1,positives=0,negatives=0;
                for(int i=0;i<k;++i){
                    lower[i]=lo[i];upper[i]=hi[i];
                    if(fixed&(1<<i)){lower[i]=upper[i]=0;max_fixed=std::max(max_fixed,last_base[i]);}
                    else{
                        if(red&(1<<i)){lower[i]=std::max(lower[i],1);positives+=last_base[i];}
                        else {upper[i]=std::min(upper[i],-1);negatives+=last_base[i];}
                        min_sites+=last_base[i];
                    }
                    lower[i]+=((move[i]-lower[i])%3+3)%3;
                    upper[i]-=((upper[i]-move[i])%3+3)%3;
                }
                for(int i=k-1;i>=0;--i)for(int bits=positive_neighbors[i];bits;bits&=bits-1){
                    int j=__builtin_ctz(unsigned(bits));
                    lower[i]=std::max(lower[i],lower[j]+move[i]-move[j]);
                }
                for(int i=0;i<k;++i)for(int bits=negative_neighbors[i];bits;bits&=bits-1){
                    int j=__builtin_ctz(unsigned(bits));
                    upper[i]=std::min(upper[i],upper[j]-(move[j]-move[i]));
                }
                // Each moving interval contributes its overlap and its own
                // parallel-arrow crossings. Twice this charge is w²-(w-d)₊².
                int area=0;
                for(int i=0;i<k;++i){
                    if(lower[i]>upper[i]){viable=false;break;}
                    if(movable&(1<<i)){
                        int w=last_base[i],d=(red&(1<<i))?lower[i]:-upper[i];
                        int overlap=std::max(0,w-d);
                        area+=w*w-overlap*overlap;
                    }
                }
                if(viable){
                    int minq=std::max({11,positives,negatives,(area+1)/2,
                        min_sites-population(movable&unit),
                        min_sites-std::min(population(movable&red),population(movable&~red))});
                    minq+=((signed_q-minq)%3+3)%3;
                    if(minq<=27){
                        for(int j=0;j<3;++j)if(j==2 || max_fixed<=j+1)allowed[j]=std::min(allowed[j],minq+4);
                    }
                }
            }
            if(!fixed)break;
        }
    }

    int operator()(const Order& target,const Widths& w,int red,int c,int d){
        ++calls;
        if(red!=colour || last_order!=target || !std::equal(last_base.begin(),last_base.end(),w.w.begin()))
            prepare(target,w,red);
        int value=allowed[c>=2||d>=2?2:c+d-1];
        impossible+=value==100;return value;
    }
};
