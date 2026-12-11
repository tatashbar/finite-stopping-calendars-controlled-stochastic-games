"""Exact computation for the example of Remark 5.10 (whole windows rather than
isolated dates).  Standard library only; all arithmetic in fractions.Fraction.

Game: three players (index 0 = player 1 of the text, 1 = player 2, 2 = player 3)
and two states (index 1 = G, index 0 = O).  Only player 1 has two continuation
labels a in {0, 1}; if everybody continues, the next state is G with
probability 1/2 + a/4 from G and 1/4 + a/4 from O.  Player 1 receives 1 if
player 2 stops alone in G or player 3 stops alone in O, and 0 otherwise
(also at Never); players 2 and 3 receive 0 everywhere.  Honest play: player 1
never stops and uses label 0.  Initial law (1/3, 2/3) on (G, O).

Old calendar: N pairs of dates; at the first date of a pair player 2 stops with
probability h, at the second player 3 stops with probability h.  Total stop
probability 1/2 per stopper, groups of K = 8 pairs, stop probability K h per
group and stopper equal to 1/16, 1/32, 1/64.  Two replacements of each group:
  isolated dates: one date of player 2 with probability K h, four idle dates,
                  one date of player 3 with probability K h, four idle dates;
  windows of length L: the first L dates of the group (L/2 pairs) with all stop
                  probabilities multiplied by 2K/L (L = 4 and L = 8).
After the calendar nobody stops and everybody uses label 0.  For each
calendar the program computes, exactly, the law of the mark (state, stopping
set, executed labels of the others, and Never), the total variation to the
law of the old calendar, and the best-response value of player 1 by backward
induction over Stop and both labels, with the stationary tail value of
Lemma 4.4.  Decimals are truncated (not rounded) to nine decimals.
Usage: python3 check_isolated_dates_example.py
"""
from fractions import Fraction as F
from itertools import product


class Game:
    def __init__(self, d, n, menus, K, R, never):
        self.d, self.n, self.menus, self.K, self.R, self.never = d, n, menus, K, R, never


def _outcomes(game, s, cells, players):
    """Joint outcomes of the given players at state s.
    cells[j] = (p, mu).  Yields (prob, stoppers frozenset, labels dict)."""
    per = []
    for j in players:
        p, mu = cells[j]
        opts = []
        if p > 0:
            opts.append((p, True, None))
        if p < 1:
            for lab, q in mu.items():
                if q > 0:
                    opts.append(((1 - p) * q, False, lab))
        per.append(opts)
    for combo in product(*per):
        pr = F(1)
        B = set()
        labs = {}
        for j, (q, st, lab) in zip(players, combo):
            pr *= q
            if st:
                B.add(j)
            else:
                labs[j] = lab
        if pr:
            yield pr, frozenset(B), labs


def honest_law(game, init, rows, tail=None):
    """Exact law of the mark.  The tail has no stops, so all mass alive after
    the calendar ends at Never."""
    n, d = game.n, game.d
    alive = list(init)
    law = {}
    for row in rows:
        new = [F(0)] * d
        for s in range(d):
            m = alive[s]
            if not m:
                continue
            for pr, B, labs in _outcomes(game, s, row[s], range(n)):
                if B:
                    c = tuple(None if j in B else labs[j] for j in range(n))
                    key = (s, B, c)
                    law[key] = law.get(key, F(0)) + m * pr
                else:
                    c = tuple(labs[j] for j in range(n))
                    k = game.K(s, c)
                    for u in range(d):
                        if k[u]:
                            new[u] += m * pr * k[u]
        alive = new
    law['Never'] = sum(alive, F(0))
    return law


def tail_value(game, tail, i):
    """Value of i in a stationary tail without stops (Lemma 4.4):
    max(Never, max over states of the payoff of stopping alone)."""
    best = game.never[i]
    for s in range(game.d):
        cells = {j: (F(0), tail[s][j]) for j in range(game.n) if j != i}
        others = [j for j in range(game.n) if j != i]
        u = F(0)
        for pr, B, labs in _outcomes(game, s, cells, others):
            c = tuple(None if j == i else labs[j] for j in range(game.n))
            u += pr * game.R(s, frozenset([i]), c)[i]
        best = max(best, u)
    return best


def br_values(game, rows, tail_x, i):
    """Backward induction over Stop and every label of i."""
    n, d = game.n, game.d
    others = [j for j in range(n) if j != i]
    xs = [list(tail_x)]
    nxt = list(tail_x)
    for row in reversed(rows):
        cur = []
        for s in range(d):
            outs = list(_outcomes(game, s, row[s], others))
            v = F(0)
            for pr, B, labs in outs:
                c = tuple(None if (j == i or j in B) else labs[j] for j in range(n))
                v += pr * game.R(s, B | {i}, c)[i]
            best = v
            for a in game.menus[i][s]:
                v = F(0)
                for pr, B, labs in outs:
                    c = tuple(a if j == i else (None if j in B else labs[j]) for j in range(n))
                    if B:
                        v += pr * game.R(s, B, c)[i]
                    else:
                        k = game.K(s, c)
                        v += pr * sum((k[u] * nxt[u] for u in range(d)), F(0))
                if v > best:
                    best = v
            cur.append(best)
        xs.append(cur)
        nxt = cur
    xs.reverse()
    return xs


def br(game, init, rows, tail, i):
    tx = [tail_value(game, tail, i)] * game.d
    xs = br_values(game, rows, tx, i)
    return sum((init[s] * xs[0][s] for s in range(game.d)), F(0)), xs


def honest_payoff(game, law, i):
    v = F(0)
    for key, m in law.items():
        if key == 'Never':
            v += m * game.never[i]
        else:
            s, B, c = key
            v += m * game.R(s, B, c)[i]
    return v


def tv(l1, l2):
    keys = set(l1) | set(l2)
    return sum((abs(l1.get(k, F(0)) - l2.get(k, F(0))) for k in keys), F(0)) / 2


def minorization(game, m):
    """Least probability, over all joint labels chosen step by step, of each
    endpoint after m transitions (Proposition 6.2)."""
    d, n = game.d, game.n
    best = None
    for z in range(d):
        f = [F(1) if u == z else F(0) for u in range(d)]
        for _ in range(m):
            g = []
            for s in range(d):
                lo = None
                for c in product(*[game.menus[j][s] for j in range(n)]):
                    k = game.K(s, c)
                    v = sum((k[u] * f[u] for u in range(d)), F(0))
                    lo = v if lo is None else min(lo, v)
                g.append(lo)
            f = g
        mz = min(f)
        best = mz if best is None else min(best, mz)
    return best


def dec(q, k=9):
    s = '-' if q < 0 else ''
    q = abs(q)
    n = q.numerator * 10**k // q.denominator
    return f"{s}{n // 10**k}.{str(n % 10**k).zfill(k)}"


# ---------------------------------------------------------------- the example
d, n = 2, 3
menus = [[[0, 1], [0, 1]], [[0], [0]], [[0], [0]]]


def K(s, c):
    a = c[0]
    pg = (F(1, 2) + F(a, 4)) if s == 1 else (F(1, 4) + F(a, 4))
    return [1 - pg, pg]


def R(s, B, c):
    r0 = 0
    if B == frozenset([1]) and s == 1:
        r0 = 1
    if B == frozenset([2]) and s == 0:
        r0 = 1
    return (F(r0), F(0), F(0))


game = Game(d, n, menus, K, R, (F(0), F(0), F(0)))
MU0 = {0: F(1)}


def row(px, py):
    cells = [(F(0), MU0), (px, MU0), (py, MU0)]
    return [cells, cells]


tail = [[MU0, MU0, MU0], [MU0, MU0, MU0]]
init = [F(2, 3), F(1, 3)]   # (O, G): stationary law of honest play


def old_rows(N, h):
    rs = []
    for _ in range(N):
        rs.append(row(h, F(0)))
        rs.append(row(F(0), h))
    return rs


def iso_rows(N, h, Kg, g):
    rs = []
    for _ in range(N // Kg):
        rs.append(row(Kg * h, F(0)))
        rs += [row(F(0), F(0)) for _ in range(g)]
        rs.append(row(F(0), Kg * h))
        rs += [row(F(0), F(0)) for _ in range(g)]
    return rs


def win_rows(N, h, Kg, L):
    rs = []
    scale = F(2 * Kg, L)
    for _ in range(N // Kg):
        for r in range(L):
            rs.append(row(scale * h, F(0)) if r % 2 == 0 else row(F(0), scale * h))
    return rs


def report(name, rows, base_law, base_br):
    law = honest_law(game, init, rows, tail)
    b, _ = br(game, init, rows, tail, 0)
    u = honest_payoff(game, law, 0)
    print(f"{name:20s} dates={len(rows):4d}  TV={dec(tv(law, base_law))}  "
          f"BR1={dec(b)}  BR1-BR1old={dec(b - base_br)}  U1={dec(u)}  Never={dec(law['Never'])}")


def main():
    a = minorization(game, 1)
    assert a == F(1, 4)
    print("least one-step probability of each state under every choice of labels: a =", a)
    print("total stop probability 1/2 per stopper, K=8 pairs per group, "
          "group stop probability K*h per stopper")
    Kg = 8
    for gm in (F(1, 16), F(1, 32), F(1, 64)):
        h = gm / Kg
        N = int(F(1, 2) / h)
        rows = old_rows(N, h)
        law = honest_law(game, init, rows, tail)
        b, _ = br(game, init, rows, tail, 0)
        print(f"group stop probability {gm}: old dates={len(rows)} BR1={dec(b)}")
        report("  isolated dates", iso_rows(N, h, Kg, 4), law, b)
        report("  windows L=4", win_rows(N, h, Kg, 4), law, b)
        report("  windows L=8", win_rows(N, h, Kg, 8), law, b)


if __name__ == '__main__':
    main()
