"""Exact rational checks for the finite-horizon quitting-game example and the compression of independent dates."""
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random


def evaluate(table, profile):
    n = len(profile)
    H = len(profile[0]) - 1
    assert len(table) == 2**n
    assert all(len(x) == H+1 and sum(x) == 1 and min(x) >= 0 for x in profile)
    honest, best = [], []
    for i, row in enumerate(profile):
        others = [j for j in range(n) if j != i]
        live = {j: F(1) for j in others}
        wait = F(0)
        fixed = []
        for t in range(H):
            quit_now = F(0)
            absorption = F(0)
            for choices in product((0, 1), repeat=n-1):
                mask = sum((1<<j)*b for j,b in zip(others, choices))
                prob = prod(profile[j][t] if b else live[j]-profile[j][t]
                            for j,b in zip(others, choices))
                if mask:
                    absorption += prob * table[mask][i]
                quit_now += prob * table[mask|(1<<i)][i]
            fixed.append(wait+quit_now)
            wait += absorption
            for j in others:
                live[j] -= profile[j][t]
        remainder = prod(live.values())
        never = wait + remainder * table[0][i]
        after = wait + remainder * table[1<<i][i]
        honest.append(sum(m*a for m,a in zip(row, fixed+[never])))
        best.append(max(fixed+[never,after]))
    return honest,best


def values(table, p):
    u,b = evaluate(table,p)
    return max(y-x for x,y in zip(u,b))


def coarsen(profile, eta):
    H = len(profile[0])-1
    # Add one original zero-mass date to represent the infinite unused tail.
    padded = [row[:-1]+[F(0), row[-1]] for row in profile]
    blocks = []
    residual = []
    current = F(0)
    for t in range(H+1):
        mass = sum(row[t] for row in padded)
        if mass>eta:
            if residual:
                blocks.append(residual)
            blocks.append([t])
            residual = []
            current = F(0)
        else:
            residual.append(t)
            current += mass
            if current>eta:
                blocks.append(residual)
                residual = []
                current = F(0)
    if residual:
        blocks.append(residual)
    return [[sum(row[t] for t in block) for block in blocks]+[row[-1]] for row in padded]


def cyclic_game():
    n = 3
    table = [[F(0)]*3 for _ in range(8)]
    table[0] = table[7] = [F(-1)]*3
    for i in range(n):
        j = (i+1)%n
        table[(1<<i)|(1<<j)][i] = F(1)
        table[(1<<i)|(1<<j)][j] = F(-2)
    return table


def weak_min_grid(n,H,Q,latest):
    def grid(h,r):
        if h==0:
            yield (r,)
        else:
            for x in range(r+1):
                for y in grid(h-1,r-x):
                    yield (x,)+y
    choices = []
    for xs in grid(H,Q):
        others_live = [sum(xs[t+1:]) for t in range(H)]
        if latest:
            others_live = [Q-xs[t]-others_live[t]+xs[-1] for t in range(H)]
        choices.append((xs,others_live))
    ans = Q**n
    for rows in product(choices,repeat=n):
        r = 0
        for i,(xs,_) in enumerate(rows):
            peers = [p for j,p in enumerate(rows) if i!=j]
            honest = sum(xs[t]*prod(a[t] for _,a in peers) for t in range(H))
            br = Q**n if latest else Q*prod(Q-ys[0] for ys,_ in peers)
            r = max(r,br-honest)
        ans = min(ans,r)
    return F(ans,Q**n)


def main():
    # Omission of calendar date H+1 would miss the profitable deviation.
    table = [[0,0],[1,0],[1,0],[-1,0]]
    p = [[F(0),F(1)], [F(1,2),F(1,2)]]
    assert evaluate(table,p)==([F(1,2),0],[1,0])
    print("After-last deviation: payoff 1, honest 1/2, true regret 1/2.")
    for H in [1,2,3,8,16,32,64,128]:
        assert values(cyclic_game(),[[F(1,H)]*H+[F(0)]]*3)==F(H+1,2*H*H)
    print("Three-player witness: exact uniform-calendar formula at eight horizons.")
    rng=Random(20261210)
    for _ in range(140):
        n=rng.randrange(2,5)
        H=rng.randrange(1,21)
        p=[]
        for _ in range(n):
            counts=[rng.randrange(1,15) for _ in range(H+1)]
            p.append([F(x,sum(counts)) for x in counts])
        table=[[rng.randrange(-3,4) for _ in range(n)] for _ in range(2**n)]
        eps=F(rng.randrange(1,8),12)
        q=coarsen(p,eps)
        assert len(q[0])-1 <= -(-2*n//eps)+1
        old_u,old_b=evaluate(table,p)
        new_u,new_b=evaluate(table,q)
        D=max(max(c)-min(c) for c in zip(*table))
        assert max(abs(a-b) for a,b in zip(old_u,new_u)) <= (n-1)*D*eps
        assert max(abs(a-b) for a,b in zip(old_b,new_b)) <= n*D*eps
    print("Compression: 140 exact random finite cases.")
    for n,H,Q,ans in [(2,1,16,F(3,4)),(2,2,16,F(1,2)),(3,1,6,F(23,27)),(3,3,6,F(2,3))]:
        assert weak_min_grid(n,H,Q,False)==0
        assert weak_min_grid(n,H,Q,True)==ans
        print("Grid controls n=%s H=%s Q=%s: earliest 0, latest %s."%(n,H,Q,ans))

if __name__=='__main__':
    main()
