# Finite Stopping Calendars in Controlled Stochastic Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25106403 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25106404 .

## What this is

A paper (`paper/calendars.pdf`, with its LaTeX source `paper/calendars.tex`) and the programs that compute its
examples, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: JavaScript programs (run with Node.js) and Python programs, and `README.md`, which describes every
  program.
- `code/outputs/`: the saved output of each program.

## Summary

The paper studies finite stochastic games in which play continues only while every player chooses a continuation
action. The continuation actions of all players move a public state; the game ends at the first date at which some
player stops, with payoffs that depend on the state, on the set of players who stop and on the continuation actions
of the others. It assumes uniform adaptive minorization: for some m and a > 0, under every adaptive choice of
continuation actions, every state has probability at least a after m transitions. The input is any date-state
profile, in which each player stops and continues independently given the date and the current state; deviations
are unrestricted and may stop at any date.

1. Compression (Theorem 1). For every date-state profile and every epsilon in (0,1] there is a date-state profile
   whose prescribed stops all occur by a deadline of at most C epsilon^-2 dates, followed by a stationary tail
   in which everybody continues, such that the law of the terminal outcome (state, stopping set, executed labels
   of the others, and Never) changes by at most C epsilon in total variation, and no player's best-response value
   rises by more than C D_i epsilon, where D_i is the range of the payoffs of player i. The constant C is explicit
   and depends only on the numbers of players, states and terminal outcomes and on the witness (m, a).
2. A finite test with a gap (Corollary 6.1). For rational data the explicit constants give a procedure that either
   certifies that no date-state profile is within given tolerances of a target law and of a regret level, or returns
   a rational date-state profile with a finite deadline within the tolerances enlarged by a gap g.
3. Lower bounds on the deadline. In a three-player quitting game the least regret of profiles with deadline H lies
   between 1/(405H) and (H+1)/(2H^2), so the deadline cannot be o(1/epsilon) (Proposition 7.1, Corollary 7.2). In
   a three-player game with two controlled states and a fixed target law, the least deadline of date-state profiles
   for tolerance epsilon is of order epsilon^-1 log(1/epsilon), and of order epsilon^-1 when the controlled term of the kernel is removed
   (Proposition 7.3).
4. A reset to one state (Proposition 8.1). In a two-state game in which every continuation row resets to one fixed
   state, there is an exact equilibrium, but every profile with a finite deadline has regret at least 1/2; with a
   reset of full support the least regret at deadline H is exactly (1/2)(1 - a_0)^(H-1).
5. Memory (Appendix A). In a game that satisfies the minorization with m = 1, an exact equilibrium that remembers
   one bit has a terminal law that no date-state profile approaches within total variation 1/100 with regrets at
   most 1/100.

## What is not claimed

The compression keeps the law only approximately; it does not keep stopping dates, exact laws
or regret at later dates, and it does not show that approximate equilibria exist. The order epsilon^-2 is not shown
to be needed. The constants are crude, of order (n+Y)^2 n d m^2 a^-2, they deteriorate with the witness, and the
number Y of terminal outcomes can be exponential in the number of players. The deadline is a bound on the length of
a calendar, not a running-time claim; the test of Corollary 6.1 makes no running-time claim and does not decide
feasibility inside the gap. The lower bounds and the reset example concern single games; the constant 1/405 is not
sharp. The results have not yet been peer reviewed.

## Relation to earlier work

For quitting games (one state and one label per player), compressions with deadlines of order 1/epsilon are
in public notes of E. Gershuni (repository elazarg/UniformEquilibrium, note of 2 October 2026, commit 61bf457, and a
Lean file at commit 8532184, 5 October 2026) and in Part 7 of a series on quitting games (Section 8); there the theorem of this
paper is weaker. A comparison over regeneration blocks for a public state that does not depend on play is in a note
of Gershuni (11 October 2026, commit 16121a7). The order epsilon^-1 log(1/epsilon) for a fixed target, without
controlled states, is in a note of Gershuni (18 November 2026, commit cead5ed), and a one-state game with an exact
equilibrium in which every Nash equilibrium of every finite-deadline restriction has regret 1/2 is in notes of
Gershuni (2 October 2026, commit 61bf457). The proofs of these notes were not verified here, and the paper does not
depend on them.

## How to run

The JavaScript programs need Node.js with BigInt support and no packages; the Python programs need Python 3.8 or
later and use only the standard library. `code/README.md` gives the command of each program, what it checks and its
run time. Run every command from the folder `code/`:

- `node check_dense_calendar.js` computes the dense calendar of Section 9 and its packed calendar.
- `node check_spacing_example.js` computes the schedules of Proposition 7.3 at epsilon = 1/16 and 1/32.
- `node check_reset_example.js` computes best-response values in the reset games of Proposition 8.1 and checks the
  three-state structure of Remark 3.3.
- `node check_one_date_feasibility.js` evaluates the data of the finite test of Corollary 6.1 for one profile.
- `python3 check_horizon_example.py` computes the uniform profiles of the quitting game of Proposition 7.1.
- `python3 check_isolated_dates_example.py` computes the example of Remark 5.10 (isolated dates against windows).
- `python3 check_dense_calendar_independently.py`, `python3 check_spacing_example_independently.py 16 32`,
  `python3 check_reset_example_independently.py` and `python3 check_horizon_example_independently.py` compute the
  same examples a second time with a different method.

All arithmetic is exact (BigInt integers and Python fractions). The saved outputs are in `code/outputs/`.

## How to build the paper

Run `pdflatex calendars.tex` three times in `paper/`. The reference list is written out in the source, so no
bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Finite Stopping Calendars in Controlled Stochastic Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25106403 (all versions); https://github.com/tatashbar/finite-stopping-calendars-controlled-stochastic-games.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
