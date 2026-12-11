"""Independent exact computation for the three-player two-state example of
Proposition 7.3 of the paper: driver j, controller i, inspector l.

Written separately from check_spacing_example.js and with a different
method: a generic engine that enumerates every own action of the deviator
(Stop and every Continue label) against the opponents' prescribed mixed
actions at every date and state, evaluates terminal payoffs from the
coalition and the executed labels, and propagates the honest marked law
forward over all marks (state, coalition, nonstoppers' labels).  All numbers
are exact rationals (fractions.Fraction).

Usage: python3 check_spacing_example_independently.py [E ...]   (tolerance e = 1/E, E a power of 2)
       python3 check_spacing_example_independently.py --scan E1 E2 ...  (smallest spacing L per e)
"""
import sys
import time
from fractions import Fraction as F

LAM = F(1, 4)
DRIVER, CONTROLLER, INSPECTOR = 0, 1, 2
STOP = 'S'
LABELS = {DRIVER: ['w'], CONTROLLER: [0, 1], INSPECTOR: ['F', 'T']}


def p_plus(x, b, insp, c):
    """Probability of next mark +1 on all Continue."""
    return F(1, 2) * (1 + LAM * x) + (c if (b == 1 and insp == 'T') else 0)


def payoff(player, x, coalition, labels):
    if player == DRIVER:
        return F(0)
    if player == CONTROLLER:
        return F(x) if coalition == frozenset([DRIVER]) else F(0)
    return F(1) if (DRIVER in coalition and INSPECTOR in coalition) else F(0)


NEVER = {DRIVER: F(-1), CONTROLLER: F(0), INSPECTOR: F(0)}


def schedule(e, L, exact_completion):
    """List of dated rows (driver hazard, inspector label); controller label 0."""
    h0 = e / 16
    hazards = []
    h = h0
    while True:
        n = int(-(-F(2) // h))  # ceil(2/h)
        hazards += [h] * n
        if h >= F(1, 8):
            break
        h *= 2
    rows = []
    for k, hk in enumerate(hazards):
        rows.append((hk, 'T'))
        if k != len(hazards) - 1:
            rows += [(F(0), 'F')] * (L - 1)
    if exact_completion:
        rows.append((F(1), 'T'))
    return rows


def prescribed(player, row):
    """Prescribed action distribution of a player at a row (state independent here)."""
    h, insp = row
    if player == DRIVER:
        return [(STOP, h), ('w', 1 - h)] if h > 0 else [('w', F(1))]
    if player == CONTROLLER:
        return [(0, F(1))]
    return [(insp, F(1))]


def outcomes(row, fixed):
    """Joint action profiles with probabilities; fixed = {player: action}."""
    res = [({}, F(1))]
    for p in (DRIVER, CONTROLLER, INSPECTOR):
        dist = [(fixed[p], F(1))] if p in fixed else prescribed(p, row)
        res = [({**a, p: act}, pr * q) for a, pr in res for act, q in dist if q != 0]
    return res


def step_value(player, x, row, own, V, c):
    total = F(0)
    for acts, pr in outcomes(row, {player: own} if own is not None else {}):
        coal = frozenset(p for p, a in acts.items() if a == STOP)
        if coal:
            labels = tuple(sorted((p, a) for p, a in acts.items() if a != STOP))
            total += pr * payoff(player, x, coal, labels)
        else:
            up = p_plus(x, acts[CONTROLLER], acts[INSPECTOR], c)
            total += pr * (up * V[1] + (1 - up) * V[-1])
    return total


def solve(rows, c):
    """Exact honest values, best-response values and the honest marked law."""
    res = {}
    for player in (DRIVER, CONTROLLER, INSPECTOR):
        # stationary Continue-only tail: deviator waits for its best solo mark or Never
        solo = max(payoff(player, x, frozenset([player]), ()) for x in (-1, 1))
        tail = max(NEVER[player], solo)
        Vb = {1: tail, -1: tail}
        Vh = {1: NEVER[player], -1: NEVER[player]}  # honest tail: nobody stops
        for row in reversed(rows):
            own_actions = [STOP] + LABELS[player]
            Vb = {x: max(step_value(player, x, row, a, Vb, c) for a in own_actions)
                  for x in (-1, 1)}
            Vh = {x: step_value(player, x, row, None, Vh, c) for x in (-1, 1)}
        br = (Vb[1] + Vb[-1]) / 2
        hon = (Vh[1] + Vh[-1]) / 2
        res[player] = (hon, br, br - hon)
    # forward honest marked law
    live = {1: F(1, 2), -1: F(1, 2)}
    law = {}
    for row in rows:
        new = {1: F(0), -1: F(0)}
        for x in (-1, 1):
            for acts, pr in outcomes(row, {}):
                m = live[x] * pr
                if m == 0:
                    continue
                coal = frozenset(p for p, a in acts.items() if a == STOP)
                if coal:
                    key = (x, tuple(sorted(coal)),
                           tuple(sorted((p, a) for p, a in acts.items() if a != STOP)))
                    law[key] = law.get(key, F(0)) + m
                else:
                    up = p_plus(x, acts[CONTROLLER], acts[INSPECTOR], c)
                    new[1] += m * up
                    new[-1] += m * (1 - up)
        live = new
    never = live[1] + live[-1]
    law['Never'] = never
    target = {(x, (DRIVER,), ((CONTROLLER, 0), (INSPECTOR, 'T'))): F(1, 2) for x in (-1, 1)}
    keys = set(law) | set(target)
    tv = sum(abs(law.get(k, F(0)) - target.get(k, F(0))) for k in keys) / 2
    return res, law, tv


def kernel_checks():
    for x in (-1, 1):
        for b in (0, 1):
            for insp in ('F', 'T'):
                up = p_plus(x, b, insp, F(1, 8))
                assert F(1, 4) <= up <= F(3, 4)
    diffs = [p_plus(1, b1, l1, F(1, 8)) - p_plus(-1, b2, l2, F(1, 8))
             for b1 in (0, 1) for l1 in 'FT' for b2 in (0, 1) for l2 in 'FT']
    assert min(diffs) == F(1, 8) and max(diffs) == F(3, 8)
    print("kernel: every next-state probability in [1/4,3/4]; m(+)-m(-) ranges over [1/8,3/8] exactly")


def dec(q, k=9):
    s = '-' if q < 0 else ''
    q = abs(q)
    n = q.numerator * 10**k // q.denominator
    return f"{s}{n // 10**k}.{str(n % 10**k).zfill(k)}"


def report(E, L, c, exact, label):
    e = F(1, E)
    rows = schedule(e, L, exact)
    t0 = time.time()
    res, law, tv = solve(rows, c)
    drivers = sum(1 for r in rows if r[0] > 0)
    fair = all(law.get((1,) + k[1:], 0) == law.get((-1,) + k[1:], 0)
               for k in law if k != 'Never')
    only_target = all(k == 'Never' or (k[1] == (DRIVER,) and k[2] == ((CONTROLLER, 0), (INSPECTOR, 'T')))
                      for k in law)
    reg = {p: res[p][2] for p in res}
    print(f"e=1/{E} {label}: L={L} c={c} deadline={len(rows)} driver_dates={drivers} "
          f"TV={dec(tv)} Never={dec(law['Never'])} TV==Never:{tv == law['Never']} "
          f"marks_fair:{fair} only_target_marks:{only_target}")
    print(f"   regrets (driver, controller, inspector) = {dec(reg[0])}, {dec(reg[1])}, {dec(reg[2])}; "
          f"controller BR={dec(res[1][1])} honest={dec(res[1][0])}; all<=e:{max(reg.values()) <= e and tv <= e}"
          f"  [{time.time() - t0:.1f}s]")
    return len(rows), max(reg.values()), tv


def spacing_needed(E):
    """paper: L-1 >= log(4/e)/log(4), i.e. smallest L with 4^(L-1) >= 4E"""
    L = 1
    while 4 ** (L - 1) < 4 * E:
        L += 1
    return L


def main(argv):
    kernel_checks()
    if argv and argv[0] == '--one':
        # --one E L c_numerator/c_denominator : one schedule of the stated family
        E, L, c = int(argv[1]), int(argv[2]), F(argv[3])
        report(E, L, c, False, 'stated schedule with spacing L')
        return
    if argv and argv[0] == '--scan':
        Es = [int(a) for a in argv[1:]]
        print("smallest spacing L (stated schedule family) giving every regret and TV <= e:")
        for E in Es:
            e = F(1, E)
            for c, name in ((F(1, 8), 'control on'), (F(0), 'control off')):
                L = 1
                while True:
                    rows = schedule(e, L, False)
                    res, law, tv = solve(rows, c)
                    worst = max(res[p][2] for p in res)
                    if worst <= e and tv <= e:
                        break
                    L += 1
                H = len(rows)
                import math
                print(f"  e=1/{E} {name}: L={L} deadline H={H} H*e={dec(F(H, E), 3)} "
                      f"H*e/log(1/e)={H / E / math.log(E):.3f} worst regret={dec(worst)}")
        return
    for E in [int(a) for a in argv] or [16, 32]:
        L = spacing_needed(E)
        report(E, L, F(1, 8), False, 'cooled')
        report(E, L, F(1, 8), True, 'cooled + exact completion')
        report(E, 1, F(1, 8), False, 'uncooled, control on')
        report(E, 1, F(0), False, 'uncooled, control off')


if __name__ == '__main__':
    main(sys.argv[1:])
