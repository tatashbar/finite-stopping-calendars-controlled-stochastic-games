"""Independent exact computation for the two-state reset example of
Proposition 8.1 (a reset to one state) and its full-support variant.

Written separately from check_reset_example.js, with a different method:
a generic backward-induction engine for dated current-state (Markov) profiles
with a deterministic stopping deadline H, which enumerates every own action of
the deviator (Stop and each Continue label) against the opponent's prescribed
mixed action; honest values and both players' best-response values are
computed (the JavaScript program computes only player i's best response for
one profile).  Exact rationals (fractions.Fraction) throughout.

What is computed:
 (1) the infinite-horizon reference profile is an exact equilibrium;
 (2) point reset: every sampled finite-deadline Markov profile (exhaustive
     grids for H = 1, 2 and random rational profiles for H = 1..6) has
     maximum regret >= 1/2, and the two-date profile of the text attains 1/2;
 (3) full-support reset (a = rho*zeta): the stated profile attains exactly
     (1/2)(1-a)^(H-1), and no sampled profile does better.
Profiles that use more than the current date and state are not sampled; the
statement for all finite calendars is a proof, not a computation.
Usage: python3 check_reset_example_independently.py
"""
import itertools
import random
from fractions import Fraction as F

A, B = 'A', 'B'
STOP = 'S'
I_LABELS = ['Hold', 'Weak', 'Open']
J_LABELS = ['Allow', 'Block']


def target(s, li, lj):
    """non-reset branch z(s, c_i, c_j)"""
    if s == A:
        if li == 'Hold':
            return A
        if li == 'Open':
            return B
        return B if lj == 'Allow' else A
    return B if lj == 'Allow' else A


def next_B(s, li, lj, rho, zeta):
    """probability that the next state is B on all Continue"""
    return rho * zeta + (1 - rho) * (1 if target(s, li, lj) == B else 0)


def pay(s, stoppers):
    """(payoff i, payoff j) for a nonempty stopping set"""
    if stoppers == {'j'} and s == A:
        return (F(1), F(-1))
    if stoppers == {'i'} and s == B:
        return (F(1), F(-1))
    return (F(0), F(0))


NEVER = (F(0), F(0))


def tail_value(player, rho, zeta):
    """Best value after the deadline (opponent never stops): the best solo
    payoff over states, reachable because Open reaches B with positive
    probability under every opponent label, or Never."""
    for lj in J_LABELS:
        assert next_B(A, 'Open', lj, rho, zeta) > 0
    for li in I_LABELS:
        assert next_B(B, li, 'Allow', rho, zeta) > 0
    k = 0 if player == 'i' else 1
    best = NEVER[k]
    for s in (A, B):
        best = max(best, pay(s, {player})[k])
    return best


def evaluate(profile, H, rho, zeta):
    """profile[(t, s)] = (dist_i, dist_j), dist over STOP and labels.
    Returns honest payoffs and best-response values from A at date 1."""
    out = {}
    for dev in ('i', 'j', None):
        V = {s: (tail_value(dev, rho, zeta) if dev else NEVER) for s in (A, B)}
        if dev is None:
            V = {s: NEVER for s in (A, B)}
        for t in range(H, 0, -1):
            newV = {}
            for s in (A, B):
                di, dj = profile[(t, s)]
                if dev == 'i':
                    choices = [{a: F(1)} for a in [STOP] + I_LABELS]
                    combos = [(c, dj) for c in choices]
                elif dev == 'j':
                    choices = [{a: F(1)} for a in [STOP] + J_LABELS]
                    combos = [(di, c) for c in choices]
                else:
                    combos = [(di, dj)]
                vals = []
                for (xi, xj) in combos:
                    tot = [F(0), F(0)]
                    for ai, pi in xi.items():
                        for aj, pj in xj.items():
                            pr = pi * pj
                            if pr == 0:
                                continue
                            st = {p for p, a in (('i', ai), ('j', aj)) if a == STOP}
                            if st:
                                r = pay(s, st)
                            else:
                                q = next_B(s, ai, aj, rho, zeta)
                                r = tuple(q * V[B][k] + (1 - q) * V[A][k] for k in (0, 1)) \
                                    if dev is None else None
                                if dev is not None:
                                    k = 0 if dev == 'i' else 1
                                    v = q * V[B] + (1 - q) * V[A]
                                    r = (v, v)
                            tot[0] += pr * r[0]
                            tot[1] += pr * r[1]
                    vals.append(tuple(tot))
                if dev is None:
                    newV[s] = vals[0]
                else:
                    k = 0 if dev == 'i' else 1
                    newV[s] = max(v[k] for v in vals)
            V = newV
        out[dev] = V[A]
    honest = out[None]
    reg_i = out['i'] - honest[0]
    reg_j = out['j'] - honest[1]
    return honest, out['i'], out['j'], max(reg_i, reg_j)


def reference_is_exact(rho, zeta):
    """Infinite-horizon profile: i Open at A, j Allow at A and Stop at B.
    Absorption a.s.; i's maximal payoff is the least fixed point of its
    Bellman operator; V = 0 is a fixed point, so i's best value is 0; every
    terminal payoff of j is <= 0, so j's best value is <= 0 = honest."""
    # honest: from A the chain moves to B with prob q = next_B(A, Open, Allow) > 0,
    # and at B j stops alone (payoff 0); B under all-continue never occurs on path.
    q = next_B(A, 'Open', 'Allow', rho, zeta)
    assert q > 0
    honest = (F(0), F(0))  # every reachable terminal is (B, {j}) -> pay (0,0)
    assert pay(B, {'j'}) == honest
    # i's Bellman operator at V=0: at A, j Allows (no stop): Stop alone at A pays 0,
    # any label leads to continuation value 0; at B, j Stops surely: own Stop -> joint (0),
    # Continue -> j alone at B (0).
    assert pay(A, {'i'})[0] == 0 and pay(B, {'i', 'j'})[0] == 0 and pay(B, {'j'})[0] == 0
    assert all(pay(s, st)[1] <= 0 for s in (A, B) for st in ({'i'}, {'j'}, {'i', 'j'}))
    return True


def pure_grid(stops, labels):
    res = []
    for p in stops:
        for l in labels:
            d = {STOP: p, l: 1 - p} if p not in (0, 1) else ({STOP: F(1)} if p == 1 else {l: F(1)})
            res.append(d)
    return res


def random_dist(rng, labels):
    w = [rng.randrange(0, 5) for _ in range(len(labels) + 1)]
    if rng.random() < 0.3:
        w[0] = 0
    if sum(w) == 0:
        w[1] = 1
    tot = sum(w)
    keys = [STOP] + labels
    return {k: F(x, tot) for k, x in zip(keys, w) if x}


def main():
    cases = [(F(0), F(0)), (F(1, 2), F(0)), (F(9, 10), F(0))]
    for rho, zeta in cases:
        assert reference_is_exact(rho, zeta)
    print("reference profile (i Open at A; j Allow at A, Stop at B) is an exact equilibrium "
          "with payoffs (0,0) for rho = 0, 1/2, 9/10")

    # sharp two-date profile of the point-reset case: date 1 j stops at A w.p. 1/2, i Holds;
    # date 2 i stops at A, j continues; at B j stops (dates 1, 2)
    for rho, _ in cases:
        prof = {(1, A): ({'Hold': F(1)}, {STOP: F(1, 2), 'Allow': F(1, 2)}),
                (1, B): ({'Hold': F(1)}, {STOP: F(1)}),
                (2, A): ({STOP: F(1)}, {'Allow': F(1)}),
                (2, B): ({'Hold': F(1)}, {STOP: F(1)})}
        h, bi, bj, r = evaluate(prof, 2, rho, F(0))
        assert r == F(1, 2) and h == (F(1, 2), F(-1, 2)) and bi == 1 and bj == 0
    print("point reset: the two-date profile of the text has honest (1/2,-1/2), BR (1, 0), max regret exactly 1/2")

    stops = [F(0), F(1, 2), F(1)]
    gi = pure_grid(stops, I_LABELS)
    gj = pure_grid(stops, J_LABELS)
    for rho, zeta in cases:
        # H = 1 exhaustive on a finer grid (only state A is reached at date 1)
        fine = [F(k, 8) for k in range(9)]
        best = None
        for di in pure_grid(fine, I_LABELS):
            for dj in pure_grid(fine, J_LABELS):
                prof = {(1, A): (di, dj), (1, B): (di, dj)}
                r = evaluate(prof, 1, rho, zeta)[3]
                best = r if best is None else min(best, r)
        assert best >= F(1, 2)
        print(f"point reset rho={rho}: H=1, {len(pure_grid(fine, I_LABELS)) * len(pure_grid(fine, J_LABELS))} "
              f"profiles (stop probabilities k/8, pure labels): min max-regret = {best}")
        best = None
        n = 0
        for d1 in itertools.product(gi, gj):
            for d2a in itertools.product(gi, gj):
                for d2b in itertools.product(gi, gj):
                    prof = {(1, A): d1, (1, B): d1, (2, A): d2a, (2, B): d2b}
                    r = evaluate(prof, 2, rho, zeta)[3]
                    n += 1
                    best = r if best is None else min(best, r)
        assert best >= F(1, 2)
        print(f"point reset rho={rho}: H=2, {n} profiles (stop 0,1/2,1; pure labels; dated, state-dependent): "
              f"min max-regret = {best}")
    rng = random.Random(12345)
    for rho, zeta in cases:
        worst = None
        for H in range(1, 7):
            for _ in range(300):
                prof = {(t, s): (random_dist(rng, I_LABELS), random_dist(rng, J_LABELS))
                        for t in range(1, H + 1) for s in (A, B)}
                r = evaluate(prof, H, rho, zeta)[3]
                assert r >= F(1, 2), (H, prof, r)
                worst = r if worst is None else min(worst, r)
        print(f"point reset rho={rho}: 1800 random rational profiles, H=1..6 (mixed labels): "
              f"min max-regret = {worst} >= 1/2")

    # full-support reset
    fs_cases = [(F(1, 2), F(1, 5)), (F(1, 3), F(3, 4)), (F(9, 10), F(1, 9))]
    for rho, zeta in fs_cases:
        a = rho * zeta
        for H in range(1, 9):
            for jlab in J_LABELS:
                prof = {}
                for t in range(1, H + 1):
                    jA = {STOP: F(1, 2), jlab: F(1, 2)} if t == H else {jlab: F(1)}
                    prof[(t, A)] = ({'Hold': F(1)}, jA)
                    prof[(t, B)] = ({'Hold': F(1)}, {STOP: F(1)})
                h, bi, bj, r = evaluate(prof, H, rho, zeta)
                pH = (1 - a) ** (H - 1)
                assert bi == pH and bj == 0 and h == (pH / 2, -pH / 2) and r == pH / 2, (H, bi, h)
        print(f"full-support reset rho={rho} zeta={zeta} (a={a}): stated profile has i-BR = (1-a)^(H-1), "
              f"j-BR = 0, honest (v,-v) with v=(1-a)^(H-1)/2, max regret (1/2)(1-a)^(H-1) exactly, H=1..8, "
              f"either j label at A")
        for H in range(1, 5):
            target_val = (1 - a) ** (H - 1) / 2
            worst = None
            for _ in range(300):
                prof = {(t, s): (random_dist(rng, I_LABELS), random_dist(rng, J_LABELS))
                        for t in range(1, H + 1) for s in (A, B)}
                r = evaluate(prof, H, rho, zeta)[3]
                assert r >= target_val
                worst = r if worst is None else min(worst, r)
            print(f"   H={H}: 300 random profiles, min max-regret {float(worst):.6f} >= "
                  f"(1/2)(1-a)^(H-1) = {float(target_val):.6f}")
    print("PASS")


if __name__ == '__main__':
    main()
