"""Combine the ordered-band, fixed-site and wide-packet upper bounds."""
from verify_stable_rate import ordered_band_bound


def support_bound(n):
    if n<12:
        raise ValueError('The ordered-band estimates use twelve sites.')
    top=n*n//4
    best=(top+4)//3
    for b in range(n):
        a=n-b
        area=a*b
        ordered=ordered_band_bound(b)+ordered_band_bound(a-1)
        # For q>ordered, the ordered construction already meets the sharp cap.
        for q in range(5,min(area,ordered)+1):
            m=min(2*q,n-1)
            excess=min(ordered,14*m+14)
            if n>=6*m+1 and min(a,b)>q+m:
                if n>=5*m+12:
                    excess=min(excess,11*m+3*q+14)
                if n>=5*m+18:
                    excess=min(excess,10*m+4*q+20)
            length=(area-q+excess)//3
            length-=(length-area+q)%2
            best=max(best,length)
    return best


if __name__=='__main__':
    for n in range(12,74):
        assert 81*support_bound(n)<=27*(n*n//4)+46*n+609
    print('Verified the small-size diameter inequality for 12 through 73.')
    for n in (100,128,1000):
        print(n,support_bound(n))
