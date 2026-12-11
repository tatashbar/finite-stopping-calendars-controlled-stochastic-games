"""Independent exact computation of the dense controlled calendar of Section 9
(the 2048-date calendar and its 512-date packed version, rows as in
Appendix B).

Different method from check_dense_calendar.js: a generic
two-player engine with exact rationals (fractions.Fraction) that enumerates
each player's own actions (Stop, C0, C1) against the other's prescribed mixed
action, and propagates the honest marked law forward over the marks
(state, stopping set, executed label of the nonstopper) and Never.
Usage: python3 check_dense_calendar_independently.py
"""
from fractions import Fraction as F

DEN = 8192
STOP = 'S'


def next1(s, a, b):
    return F(2 + s + a + 2 * b, 8)


def pay(s, stoppers, a, b):
    """(payoff A, payoff B); a, b are executed labels of the nonstoppers"""
    if stoppers == ('A', 'B'):
        return (F(-s), F(-1 + s))
    if stoppers == ('A',):
        return (F(1 + s - 2 * b), F(3 + 2 * s + b))
    return (F(4 - s + 2 * a), F(2 - 2 * s + a))


NEVER = (F(-2), F(-2))


def row(g, typ, r, s, mult):
    d = 1 + g % 3
    if typ == 'U':
        a = (r + s) % 2
        b = (r // 3 + s) % 2
        wa = 1 + s + r % 2
        wb = 2 + (1 - s) + r % 2
    else:
        a = (r // 2 + 1 + s) % 2
        b = (r + 1) % 2
        wa = 2 + (1 - s) + (1 if r % 3 == 0 else 0)
        wb = 1 + s + r % 2
    return a, b, F(d * wa * mult, DEN), F(d * wb * mult, DEN)


def calendar(packed):
    rows = []
    for g in range(16):
        for _ in range(1 if packed else 4):
            for typ in ('U', 'V'):
                for r in range(16):
                    rows.append((g, typ, r, 4 if packed else 1))
    return rows


def dists(rw, s):
    a, b, p, q = row(*rw[:3], s, rw[3])
    return {STOP: p, a: 1 - p}, {STOP: q, b: 1 - q}


def honest_law(rows):
    live = {0: F(1), 1: F(0)}
    law = {}
    for rw in rows:
        new = {0: F(0), 1: F(0)}
        for s in (0, 1):
            if live[s] == 0:
                continue
            dA, dB = dists(rw, s)
            for xa, pa in dA.items():
                for xb, pb in dB.items():
                    m = live[s] * pa * pb
                    if m == 0:
                        continue
                    st = tuple(n for n, x in (('A', xa), ('B', xb)) if x == STOP)
                    if st:
                        key = (s, st, None if xa == STOP else xa, None if xb == STOP else xb)
                        law[key] = law.get(key, F(0)) + m
                    else:
                        u = next1(s, xa, xb)
                        new[1] += m * u
                        new[0] += m * (1 - u)
        live = new
    law['Never'] = live[0] + live[1]
    return law


def law_payoff(law):
    tot = [F(0), F(0)]
    for k, m in law.items():
        v = NEVER if k == 'Never' else pay(k[0], k[1], k[2], k[3])
        tot[0] += m * v[0]
        tot[1] += m * v[1]
    return tot


def best_response(rows, who):
    k = 0 if who == 'A' else 1
    solo = [pay(s, (who,), 0, 0)[k] for s in (0, 1)]  # tail: opponent label C0
    tail = max(NEVER[k], *solo)
    V = {0: tail, 1: tail}
    used = set()
    for rw in reversed(rows):
        newV = {}
        for s in (0, 1):
            dA, dB = dists(rw, s)
            opp = dB if who == 'A' else dA
            vals = []
            for own in (STOP, 0, 1):
                tot = F(0)
                for xo, po in opp.items():
                    xa, xb = (own, xo) if who == 'A' else (xo, own)
                    st = tuple(n for n, x in (('A', xa), ('B', xb)) if x == STOP)
                    if st:
                        tot += po * pay(s, st, xa if xa != STOP else 0, xb if xb != STOP else 0)[k]
                    else:
                        u = next1(s, xa, xb)
                        tot += po * (u * V[1] + (1 - u) * V[0])
                vals.append(tot)
            newV[s] = max(vals)
            used.add(vals.index(newV[s]))
        V = newV
    return V[0], tail, sorted(used)


def dec(q, k=9):
    s = '-' if q < 0 else ''
    q = abs(q)
    n = q.numerator * 10**k // q.denominator
    return f"{s}{n // 10**k}.{str(n % 10**k).zfill(k)}"


def main():
    old, new = calendar(False), calendar(True)
    assert len(old) == 2048 and len(new) == 512
    for s in (0, 1):
        for a in (0, 1):
            for b in (0, 1):
                assert F(1, 4) <= next1(s, a, b) <= F(3, 4)
    Lo, Ln = honest_law(old), honest_law(new)
    for L in (Lo, Ln):
        assert sum(L.values()) == 1
    keys = set(Lo) | set(Ln)
    tv = sum(abs(Lo.get(k, F(0)) - Ln.get(k, F(0))) for k in keys) / 2
    ho, hn = law_payoff(Lo), law_payoff(Ln)
    out = {}
    for name, rows, h in (('old', old, ho), ('packed', new, hn)):
        bA, tA, uA = best_response(rows, 'A')
        bB, tB, uB = best_response(rows, 'B')
        assert tA == 2 and tB == 2
        out[name] = (bA, bB, bA - h[0], bB - h[1], uB)
    print(f"dates old/packed: {len(old)} / {len(new)}; tail best-response value 2 for each player")
    print(f"TV(old, packed) over marks (state, stoppers, nonstopper label) and Never = {dec(tv)}; < 1/200: {tv < F(1, 200)}")
    print(f"Never old/packed: {dec(Lo['Never'])} / {dec(Ln['Never'])}")
    for name in ('old', 'packed'):
        bA, bB, rA, rB, uB = out[name]
        print(f"{name}: BR A={dec(bA)} B={dec(bB)}; regret A={dec(rA)} B={dec(rB)}; "
              f"B's optimal actions used (0=Stop,1=C0,2=C1): {uB}")
    for i in (0, 1):
        assert out['packed'][i] - out['old'][i] < F(1, 250)
        assert out['packed'][2 + i] < out['old'][2 + i]
    print("BR increases < 1/250 and both regrets decrease: PASS")


if __name__ == '__main__':
    main()
