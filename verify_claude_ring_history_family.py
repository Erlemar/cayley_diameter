"""Replay Claude's two original-ring histories and the neutral extension of the same seam at every tested size."""
from hashlib import sha256
from pathlib import Path
import re

from verify_tight_ring_charts import ring_from_digits

HERE=Path(__file__).resolve().parent
DIGEST={40:'1352552eb8eb732ecf120f48b1edd576933fe75486a4dbc962eca0c7ae5024c3',
        46:'f2fa922b146647bc9b341d7c3fe340006dce3eb316ecb6c9c13c16def9b04afa'}
TARGET_HEAD=(0,3,5,2,4,7,6,10,8,14,9,11,12,13,16,15,18,19,17,21,22,20)
LINE_HEAD=(2,4,7,6,1,8,0,9,11,12,13,3,15,5,10,17,14,16,20,18,23,19,25,21)
TESTER=(2,4,7,6,1,8,0,9,11,3,12,5,10)
READ=((8,'<'),(15,'>'),(12,'>'),(17,'>'),(9,'>'),(10,'>'),(8,'<'))
CLOSE=((1,'<'),(3,'<'),(6,'<'),(3,'<'),(1,'<'),(0,'>'),(2,'>'),
       (9,'>'),(9,'>'),(6,'<'),(4,'>'))


def target(n):
    return list(TARGET_HEAD)+[1 if i==n-2 else i if i%2 else i+2 for i in range(22,n)]


def line(n):
    return list(LINE_HEAD)+[i+3 if i%2==0 else i-3 for i in range(24,n-2)]+[n-4,n-2]


def move(board,start,direction):
    n=len(board)
    a,b,c,d=(start+i for i in range(4))
    a,b,c,d=a%n,b%n,c%n,d%n
    if direction=='>':
        board[a],board[b],board[c],board[d]=board[b],board[c],board[d],board[a]
    else:
        assert direction=='<'
        board[a],board[b],board[c],board[d]=board[d],board[a],board[b],board[c]


def history(n,original,targets,starts,base,after_laps,stages):
    raw=(HERE/f'CLAUDE_ring_history_{n}.txt').read_bytes()
    assert sha256(raw).hexdigest()==DIGEST[n]
    records=raw.decode().splitlines()
    def entry(prefix):
        matches=[v for v in records if v.startswith(prefix)]
        assert len(matches)==1
        return matches[0]
    def values(text):
        return list(map(int,text.rsplit(': ',1)[1].split(',')))
    def moves(text):
        return [(int(i),d) for i,d in re.findall(r'(\d+)([<>])',text)]
    assert values(entry('TARGET site'))==targets
    assert entry('TYPES by site: ').split(': ')[1]==''.join('R' if i in original else 'L' for i in range(n))
    assert entry('PIVOT ').split('retyped types: ')[1]==''.join('R' if i in starts else 'L' for i in range(n))
    assert entry('LINE base site').startswith(f'LINE base site {base};') and values(entry('LINE base site'))==after_laps
    assert values(entry('TESTER line ranks'))==list(TESTER)
    assert moves(entry('READING '+str(len(stages[1]))+' moves'))==[( (i-base)%n, d) for i,d in stages[1]]
    assert moves(entry('CLOSING 11 moves'))==list(CLOSE)
    assert moves(entry('WORD by sites'))==stages[0]+stages[1]+stages[2]


def check(p):
    n=6*p+10
    a,b=3*p+6,3*p+4
    base=3*p+3
    digits='231113001254'+'1'*(3*p-7)+'0'
    right,left,affine=ring_from_digits(digits)
    assert (len(right),len(left))==(a,b)
    normalized=target(n)
    targets=[z%n for z in affine]
    assert targets==[(base+x)%n for x in normalized]
    assert affine==[base+z-(n if i in left and i!=n-2 else 0) for i,z in enumerate(normalized)]
    starts=sorted((set(right)-{0})|{5},reverse=True)
    assert len(starts)==a and min(starts)==3
    board=targets[:]
    laps=[]
    for j in range(p):
        for s in starts:
            at=(s+3*j)%n
            move(board,at,'>')
            laps.append((at,'>'))
    def ranked():
        return [(board[(base+i)%n]-base)%n for i in range(n)]
    after=ranked()
    fixed=line(n)
    assert after==fixed
    # Track individual sources by their rank within the retyped left class.
    other=sorted(set(range(n))-set(starts))
    predicted=normalized[:]
    for j,site in enumerate(other):
        predicted[site]=normalized[other[(j-4)%b]]
    assert fixed==predicted[3:]+predicted[:3]
    reading=[((base+s)%n,'>') for s in range(n-4,19,-2)]+[((base+s)%n,d) for s,d in READ]
    for at,d in reading:
        move(board,at,d)
    assert ranked()==list(TESTER)+list(range(13,n))
    closing=[((base+s)%n,d) for s,d in CLOSE]
    assert all(s+3<13 for s,d in CLOSE)
    for at,d in closing:
        move(board,at,d)
    assert board==list(range(n))
    total=len(laps)+len(reading)+len(closing)
    assert len(laps)==p*a and len(reading)==3*p+1
    assert total==3*p*p+9*p+12 and (a*b+4)//3-total==p-3
    assert 4+4*(a-7)-3*len(reading)==3*p-3
    if n in DIGEST:
        history(n,set(right),targets,starts,base,after,(laps,reading,closing))
    return total


def main():
    turns=sum(check(p) for p in range(3,65))
    print('Authenticated both original histories. Physical labeled replays',62,'turns',turns,
          'sizes 28 through 394 in steps of six.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
