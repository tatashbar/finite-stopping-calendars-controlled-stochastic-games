# Programs for the paper on finite stopping calendars in controlled stochastic games

This folder contains the programs for the finite computations behind the paper "Finite Stopping Calendars in
Controlled Stochastic Games". The theorems rest on the written proofs; the programs compute the literal
examples of the paper at chosen parameters. The output of each program, as printed by the command given below,
is in the subfolder `outputs`, in the file `outputs/<name>.txt`; the first line of each output file is the
command. The program `check_spacing_example_independently.py` is run with four sets of options and has four
output files, with the suffixes `_16_32`, `_scan`, `_64_3` and `_64_4`.

Section and statement numbers below are those of the paper: Theorem 1 (compression of stopping calendars),
Corollary 6.1 (finite test with a gap), Proposition 7.1 (the three-player quitting game with
1/(405H) <= R_H <= (H+1)/(2H^2)), Proposition 7.3 (the controlled three-player game with a fixed target),
Proposition 8.1 (a reset to one state), Remark 3.3 (primitive stationary choices), Remark 5.10 (isolated dates),
Section 9 and Appendix B (the computed dense calendar).

## Requirements and how to run

- Node.js v26.15.0 was used for the JavaScript programs (any Node.js with BigInt support, version 10.4 or
  later, should do); no packages are needed. Python 3.11.0 was used for the Python programs (any Python 3.8 or
  later should do); standard library only.
- Run every command from this folder. No program reads the network, reads or writes a file, or starts another
  process; everything is printed to the screen. Only `check_horizon_example.py` and
  `check_reset_example_independently.py` use random numbers, from a fixed seed, so the output is the same at
  every run.
- The arithmetic is exact: the JavaScript programs use BigInt integers with explicit common denominators, the
  Python programs use `fractions.Fraction`. Every test is an exact comparison. Decimal numbers in the outputs
  are for display; nine-decimal numbers are truncated (not rounded); the few numbers that the Python programs
  print with three or six decimals are rounded.
- The times below are those of one core of a personal computer. Only `check_spacing_example_independently.py`
  prints run times (seconds per schedule, in brackets); they vary from run to run.

## check_dense_calendar.js (Section 9 and Appendix B)

Builds the two-player, two-state controlled game of Section 9 (next state 1 with probability
(2+s+a+2b)/8, terminal payoffs depending on the executed label of the nonstopper, Never (-2,-2)), the old
calendar of 2,048 dates (16 groups, each with the windows U, V repeated four times, 16 dates per window) and the
packed calendar of 512 dates (the first U and V of each group, all stop probabilities multiplied by four), both
followed by the stationary tail in which both players continue with C0. It checks, exactly: every packed row is
the corresponding old row with the same Continue labels and four times the stop probabilities; the raw stop mass
of each group is the same in both calendars and at most 1/2; every next-state probability is between 1/4 and
3/4 and both labels change the transition; the tail best-response value is 2 for each player; the total
variation between the two marked terminal laws (state, stopping set, executed label of the nonstopper, Never)
is below 1/200; each best-response value rises by less than 1/250; both initial regrets fall; player B's optimal
action, over all dates and states, is Stop at some, C0 at some and C1 at some. It prints the numbers of the
table in Section 9. Command: `node check_dense_calendar.js`. Run time: 0.9 s.

## check_spacing_example.js (Proposition 7.3)

Builds the three-player, two-state game of Proposition 7.3 (driver, controller, inspector; next mark +1 with
probability (1 + x/4)/2 + 1/8 when the controller uses label 1 and the inspector T) and the upper-bound
construction of the proof: driver stop probabilities e/16, e/8, ... doubling up to 1/8, each repeated
ceil(2/h) times, driver dates spaced L apart with 4^(L-1) >= 4/e. For e = 1/16 and 1/32 it computes by exact
backward induction the best-response values of the controller and the inspector and the probability of Never,
for four schedules: spaced ("cooled"); spaced with one final date on which the driver stops for sure (exact
target law); unspaced (L = 1) with the control; unspaced without the control (c = 0). It asserts that the Never
probability and the inspector's regret are at most e, that the controller's regret is at most e in every
schedule except the unspaced one with the control, where it exceeds e, and that Never has probability zero with
the final sure stop. The total variation to the target and the driver's regret are printed as the Never
probability (they are equal because every terminal mark is a target mark with fair state, a fact the program
uses but does not compute; `check_spacing_example_independently.py` computes it). The honest payoffs of the
controller and the inspector are zero, so their printed best-response values are their regrets. Command:
`node check_spacing_example.js`. Run time: 2.5 s.

## check_reset_example.js (Proposition 8.1 and Remark 3.3)

For the two-state reset game it computes, by exact backward induction, the best-response value of player 1 (i in the program)
against the profile of Proposition 8.1(c) (player 2, j in the program, stops for sure at B through the deadline H and with
probability 1/2 at A on date H; i holds), for H = 1, 2, 5, 17, 50: it equals 1 with the point reset (reset
probability 1/2 to A) and (9/10)^(H-1) with the full-support reset (reset mass a = 1/10 on B). The regrets 1/2
and (9/10)^(H-1)/2 in the printed line follow from these values with the honest payoff (v, -v), v equal to
half the best-response value, and j's best value 0; those two facts are stated in the text and not computed by
this program (`check_reset_example_independently.py` computes them). The second part checks a three-state
transition structure (rows with supports {0,1,2} or {1} at state 0, {1,2} or {0,2} at state 1, {0} at state 2):
every stationary choice of rows gives a primitive matrix, while the sets of states from which state 0 can be
avoided at an exact horizon cycle {1,2}, {0,1}, {0,2}; so primitivity of every fixed control does not give
adaptive endpoint minorization. Command: `node check_reset_example.js`. Run time: 0.3 s.

## check_one_date_feasibility.js (Corollary 6.1)

A two-player, two-state example with one date and a stationary Continue-only tail, for the finite test of
Corollary 6.1. It checks the one-step adaptive endpoint minorization (m = 1, a = 1/4) by the minimum over all
control pairs, the marked terminal law of the one-date profile (1/3, 1/6, 1/6 and Never 1/3), the honest
payoffs (-1/2, -1/3), the exact stationary-tail values (3, 2) (each player's best solo payoff over states, which
the tail can reach), the value of each player's three actions at date 1 against the other's prescribed mix
(-1/3, 8/3, 10/3 and 0, 1, 3/2), and the regrets 23/6 and 11/6. It evaluates the polynomial data of the finite
formula for one profile; it is not a quantifier-elimination solver and does not decide feasibility. Command:
`node check_one_date_feasibility.js`. Run time: 0.3 s.

## check_horizon_example.py (Proposition 7.1; also a compression of independent dates for one state)

Exact rational evaluation of finite independent quitting profiles (dates 1..H and Never, with unilateral
deviations at every date 1..H, after the last date, and Never). It checks: an example showing that the deviation
after the last date must be included; the regret of the uniform profile on 1..H in the three-player game is
exactly (H+1)/(2H^2) for H = 1, 2, 3, 8, 16, 32, 64, 128; 140 random finite profiles (fixed seed) compressed by
the block rule obey the stated bounds (n-1)D eta on payoffs and nD eta on best-response values and the bound on
the number of blocks; exact grid minima of regret for the earliest-quitter game (0) and the latest-finite-chooser
game (3/4, 1/2, 23/27, 2/3; equal to 1 - 1/n when H = n). The lower bound 1/(405H) is not computed. Command:
`python3 check_horizon_example.py`. Run time: 29 s.

## check_isolated_dates_example.py (Remark 5.10)

The three-player, two-state game of Remark 5.10 (player 1 steers the state with labels 0 and 1; player 2 may
stop at odd dates, player 3 at even dates; player 1 receives 1 when player 2 stops alone in G or player 3 stops
alone in O). With total stop probability 1/2 per stopper and K = 8 pairs per group, for stop probability 1/16,
1/32 and 1/64 per group and stopper, it computes exactly, for the old calendar, the replacement by isolated
dates (four idle dates after each) and the replacements by windows of lengths 4 and 8: the law of the mark,
its total variation to the old law, and player 1's best-response value by backward induction over Stop and
both labels; it also checks the minorization witness m = 1, a = 1/4. It prints to nine decimals the values of
the total variation and of the best-response increase that Remark 5.10 quotes rounded to four decimals.
Command: `python3 check_isolated_dates_example.py`. Run time: 15 s.

## Second computations, written separately with a different method

- `check_dense_calendar_independently.py`: the two calendars of Section 9 by a generic two-player engine
  (exact fractions; forward marked law; backward best response over Stop, C0, C1). It reproduces every number of
  the table in Section 9 and the three assertions. Command: `python3 check_dense_calendar_independently.py`.
  Run time: 2 min.
- `check_spacing_example_independently.py`: Proposition 7.3 by a generic three-player engine that enumerates every
  own action of each deviator (Stop and every label) and computes the full marked terminal law over (mark,
  stopping set, labels of the nonstoppers). For e = 1/16 and 1/32 it gives the four schedules above with all
  three regrets, the honest payoffs, the total variation to the target computed from the law (equal to the
  Never probability; every terminal mark is a target mark; the two marks are equally likely). With `--scan`
  it finds, for each e, the smallest spacing L of the stated construction for which every regret and the total
  variation are at most e, with the control and without it; with `--one E L c` it evaluates one schedule.
  Commands and run times: `python3 check_spacing_example_independently.py 16 32` (8 min),
  `python3 check_spacing_example_independently.py --scan 4 8 16 32` (5 min). The smallest spacing with the control
  is L = 2, 2, 3, 3 for e = 1/4, 1/8, 1/16, 1/32 (deadlines 479, 991, 3022, 6094); without it L = 1 (deadlines 240,
  496, 1008, 2032). At fixed L = 3 the controller's regret stays near 0.0158 as e falls, so L must grow with
  log(1/e); `--one 64 3 1/8` (10 min) gives 0.015857966 > 1/64 and `--one 64 4 1/8` (22 min) gives 0.003927377
  (saved outputs `outputs/check_spacing_example_independently_64_3.txt` and
  `outputs/check_spacing_example_independently_64_4.txt`).
  These are a few tolerances in one family of schedules, not the minimum over all profiles.
- `check_reset_example_independently.py`: Proposition 8.1 by a generic backward induction for dated current-state
  profiles with a deadline, computing honest payoffs and both players' best-response values. It checks that the
  reference profile is an exact equilibrium; that the two-date profile of the text has regret exactly 1/2; that
  all profiles on a grid (H = 1: stop probabilities k/8; H = 2: stop probabilities 0, 1/2, 1, pure labels, every
  date and state) and 1,800 random rational profiles (H = 1 to 6, mixed labels, fixed seed) have maximum regret
  at least 1/2, for reset probabilities 0, 1/2, 9/10; and, with a full-support reset of mass a on B, that the
  profile of the text has maximum regret exactly (1/2)(1-a)^(H-1) for H = 1 to 8 and that no sampled profile
  does better. Profiles that use more than the date and the current state are not sampled. Command:
  `python3 check_reset_example_independently.py`. Run time: 23 min.
- `check_horizon_example_independently.py`: the three-player quitting game by enumerating date tuples. It checks
  the exact regret (H+1)/(2H^2) of the uniform profile and the tie probabilities 3(H-1)/(2H^2) and 1/H^2 for
  H = 1 to 24; gives for H = 1 a lower bound on R_1 from an exact grid minimum and a Lipschitz margin (R_1 >=
  1151/8000, far above 1/405); and reports the smallest regret found by an exact local search for H = 2 and 3
  (upper bounds on R_H, between the two bounds of the statement). Command:
  `python3 check_horizon_example_independently.py`. Run time: 2 min.

## What the programs do not show

Theorem 1 and its constants (Section 5.9), Lemmas 4.1 to 5.7, Corollary 6.1 (beyond the
one-date evaluation), both orders of Proposition 7.3 (the lower bound e^-1 log(1/e) holds for every profile and
only small e; the programs evaluate one family of schedules at a few tolerances), the regret floor 1/2 for every
finite deadline in Proposition 8.1 (the programs evaluate one profile and samples of Markov profiles), the
memory example of Appendix A (Proposition A.1), the public-memory remark (Remark 7.4),
and the lower bound 1/(405H) for H >= 2 rest on the written proofs only.
