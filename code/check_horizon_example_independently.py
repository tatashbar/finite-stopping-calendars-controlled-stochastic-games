"""Independent exact computation for the three-player quitting game of the
paper (Proposition 7.1): 1/(405H) <= R_H <= (H+1)/(2H^2).

Game (players mod 3): sole quits pay 0; the pair {i, i+1} pays +1 to i, -2 to
i+1, 0 to the outsider; the triple and Never pay -1 to all.

Different method from check_horizon_example.py: payoffs are computed by enumerating all
tuples of quitting dates (1..H and Never) of the three players, and every
unilateral deviation (dates 1..H+1 and Never) by enumerating the opponents'
date pairs.  Exact rationals (fractions.Fraction).

What is computed:
 (1) the uniform profile on 1..H has regret exactly (H+1)/(2H^2), pair-tie
     probability 3(H-1)/(2H^2) and triple-tie probability 1/H^2 (H = 1..24);
 (2) the bound 1/(405H) <= (H+1)/(2H^2) for H = 1..10^4;
 (3) H = 1: a certified lower bound for R_1 (exact grid minimum minus a
     Lipschitz margin), well above 1/405;
 (4) H = 2, 3: the smallest regret found by an exact local search over
     rational profiles (an upper bound for R_H, not a certificate of the lower
     bound);
 (5) the algebra of the proof: the stage identity p_j(1-p_k)-2(1-p_j)p_k-p_jp_k
     = p_j-2p_k, and the last step A >= 2/9 => A^2/(H(18+9A)) >= 1/(405H).
The lower bound for general H is a proof, not a computation.
Usage: python3 check_horizon_example_independently.py
"""
import itertools
import random
from fractions import Fraction as F

NEVER = None


def payoff(coal):
    """payoff vector for the set of first quitters (frozenset), or Never."""
    if coal is NEVER or len(coal) == 3:
        return (F(-1),) * 3
    if len(coal) == 1:
        return (F(0),) * 3
    a, b = sorted(coal)
    i = a if (a + 1) % 3 == b else b  # pair {i, i+1}
    v = [F(0)] * 3
    v[i] = F(1)
    v[(i + 1) % 3] = F(-2)
    return tuple(v)


def outcome(dates):
    finite = [d for d in dates if d is not None]
    if not finite:
        return NEVER
    m = min(finite)
    return frozenset(k for k, d in enumerate(dates) if d == m)


def values(profile, H):
    """profile[k] = dict date->prob over 1..H and None. Returns honest payoffs,
    best-response values and the max regret."""
    support = [list(p.items()) for p in profile]
    honest = [F(0)] * 3
    for combo in itertools.product(*support):
        pr = F(1)
        for _, q in combo:
            pr *= q
        if pr == 0:
            continue
        v = payoff(outcome([d for d, _ in combo]))
        for k in range(3):
            honest[k] += pr * v[k]
    best = []
    for i in range(3):
        opp = [k for k in range(3) if k != i]
        devs = []
        for d in list(range(1, H + 2)) + [None]:
            tot = F(0)
            for (dj, pj), (dk, pk) in itertools.product(support[opp[0]], support[opp[1]]):
                dates = [None] * 3
                dates[i], dates[opp[0]], dates[opp[1]] = d, dj, dk
                tot += pj * pk * payoff(outcome(dates))[i]
            devs.append(tot)
        best.append(max(devs))
    reg = max(b - h for b, h in zip(best, honest))
    return honest, best, reg


def uniform(H):
    return [{t: F(1, H) for t in range(1, H + 1)} for _ in range(3)]


def tie_probs(H):
    pair = triple = F(0)
    for dates in itertools.product(range(1, H + 1), repeat=3):
        c = outcome(list(dates))
        if len(c) == 2:
            pair += F(1, H ** 3)
        elif len(c) == 3:
            triple += F(1, H ** 3)
    return pair, triple


def main():
    for H in range(1, 25):
        h, b, r = values(uniform(H), H)
        assert r == F(H + 1, 2 * H * H), (H, r)
        assert all(x == 0 for x in b)
        pair, triple = tie_probs(H)
        assert pair == F(3 * (H - 1), 2 * H * H) and triple == F(1, H * H)
    print("uniform profile on 1..H: regret = (H+1)/(2H^2) exactly, best-response value 0, "
          "pair tie 3(H-1)/(2H^2), triple tie 1/H^2, for H = 1..24")
    for H in range(1, 10001):
        assert F(1, 405 * H) <= F(H + 1, 2 * H * H)
    print("1/(405H) <= (H+1)/(2H^2) for H = 1..10000")

    # proof algebra
    for pj in (F(0), F(1)):
        for pk in (F(0), F(1)):
            assert pj * (1 - pk) - 2 * (1 - pj) * pk - pj * pk == pj - 2 * pk
    print("stage identity p_j(1-p_k)-2(1-p_j)p_k-p_jp_k = p_j-2p_k (bilinear; checked at the four corners)")
    A = F(2, 9)
    assert A * A / (18 + 9 * A) == F(1, 405)
    # derivative of A^2/(18+9A) has the sign of 36A+9A^2 > 0 for A > 0
    print("A = 2/9 gives A^2/(18+9A) = 1/405; the function is increasing for A > 0")

    # H = 1 certified lower bound by an exact grid and a Lipschitz margin
    Q = 40
    grid = [F(k, Q) for k in range(Q + 1)]
    best = None
    arg = None
    for q in itertools.product(grid, repeat=3):
        prof = [{1: x, None: 1 - x} for x in q]
        r = values(prof, 1)[2]
        if best is None or r < best:
            best, arg = r, q
    # each payoff (honest or deviation) is multilinear with partial derivatives in [-3, 3];
    # a point is within 1/(2Q) of a grid point in each of 3 coordinates; regret = BR - honest
    margin = F(6) * 3 * F(1, 2 * Q)
    print(f"H = 1: exact grid minimum of the max regret over quit probabilities k/{Q}: {best} "
          f"(at {tuple(str(x) for x in arg)}); certified R_1 >= {best} - {margin} = {best - margin} "
          f"> 1/405")
    assert best - margin > F(1, 405)

    # H = 2, 3: exact local search over rational profiles
    rng = random.Random(7)
    for H, Q in ((2, 24), (3, 12)):
        support = list(range(1, H + 1)) + [None]

        def from_counts(c):
            return [{d: F(c[k][j], Q) for j, d in enumerate(support)} for k in range(3)]

        best = F(10)
        best_c = None
        starts = [[[Q // (H + 1)] * H + [Q - H * (Q // (H + 1))] for _ in range(3)]]
        starts.append([[Q // H] * H + [Q - H * (Q // H)] for _ in range(3)])
        for _ in range(4):
            starts.append([list(map(int, _rand_counts(rng, H + 1, Q))) for _ in range(3)])
        for c in starts:
            r = values(from_counts(c), H)[2]
            improved = True
            while improved:
                improved = False
                for k in range(3):
                    for a in range(H + 1):
                        for b in range(H + 1):
                            if a == b or c[k][a] == 0:
                                continue
                            c2 = [row[:] for row in c]
                            c2[k][a] -= 1
                            c2[k][b] += 1
                            r2 = values(from_counts(c2), H)[2]
                            if r2 < r:
                                c, r, improved = c2, r2, True
            if r < best:
                best, best_c = r, c
        print(f"H = {H}: smallest max regret found on the grid 1/{Q} by local search: {best} "
              f"= {float(best):.6f}; bounds: 1/(405H) = {float(F(1, 405 * H)):.6f}, "
              f"(H+1)/(2H^2) = {float(F(H + 1, 2 * H * H)):.6f}")
        assert F(1, 405 * H) <= best
    print("PASS")


def _rand_counts(rng, m, Q):
    cuts = sorted(rng.randrange(0, Q + 1) for _ in range(m - 1))
    pts = [0] + cuts + [Q]
    return [pts[i + 1] - pts[i] for i in range(m)]


if __name__ == '__main__':
    main()
