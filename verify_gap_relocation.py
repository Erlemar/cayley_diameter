"""Replay the conjugating turns for adjacent changed sites in both width classes."""
from wrapped4_bridge import apply_affine
from wrapped4_nonaligned_routing import picture
from wrapped4_six_gap import six_gap_word
from wrapped4_sparse_routing import forest, layout, oriented_word


def relocate(p,b,letters):
    n = len(p)
    theta = list(range(n))
    for letter in letters:
        start = abs(letter)-1
        step = 1 if letter>0 else -1
        theta = [(start+(v-start+step)%4)%n if (v-start)%n<4 else v for v in theta]
    changed = [0]*n
    for i,v in enumerate(p):
        changed[theta[i]] = (b+theta[(v-b)%n])%n
    return changed


def pullback(word,b,letters,n):
    translated = [((abs(v)-1+b)%n+1)*(1 if v>0 else -1) for v in reversed(letters)]
    return [-v for v in letters]+word+translated


def check():
    m = 84
    gaps = [0,12]+[6]*(m-2)
    order = [(i+1)%m for i in range(m)]
    for b in (293,294,295):
        p = layout(order,gaps,b)
        # The second mark starts at site one and moves to sites four and seven.
        turns = [-2,-5]
        moved = relocate(p,b,turns)
        data = picture(moved,b)
        assert data[2]==[6]*m and data[-1]==m-1
        if b%3 and (len(p)-b)%3:
            _,word,method = six_gap_word(moved,b,True)
        else:
            sinks = {c[0]:r for c,r in zip(data[3]['blocks'],data[4]) if r}
            plan = forest(moved,b,0,({},sinks))
            _,word,_,_ = oriented_word(moved,b,plan)
            method = 'aligned cycle sinks'
        physical = pullback(word,b,turns,len(p))
        assert [v%len(p) for v in apply_affine(p,physical)]==list(range(len(p)))
        cap = (len(p)**2//4+4)//3
        assert len(physical)<=cap
        print(len(p),b,method,len(physical),cap)


if __name__=='__main__':
    check()
