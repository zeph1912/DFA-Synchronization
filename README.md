# Testing synchronization in deterministic finite automata

**Authors**  Zephyr Yao and Sichao Liu

These programs accompany our paper *A Randomized Subquadratic Test for Synchronization in Deterministic Finite Automata*.

A controller can be in any of several modes, called **states**. Each command, called a **letter**, specifies the next state for every current state. A finite sequence of letters is a **word**. If it brings every starting state to the same final state, it is a **reset word**. The exact solver decides whether a reset word exists. The randomized reference solver can miss one if it runs out of time. Both work without writing out the entire word.

## Follow the four-state example

The file `examples/reset.json` contains the controller from Table 1. Each array in `letters` lists the destinations in order of starting modes 0, 1, 2 and 3. The first array represents button `a`, which rotates the states. Button `b` takes 3 to 0 and leaves every other state unchanged.

| Next presses | Possible states after these presses |
| --- | --- |
| Before any presses | 0, 1, 2, 3 |
| `b` | 0, 1, 2 |
| `aaa` | 0, 1, 3 |
| `b` | 0, 1 |
| `aaa` | 0, 3 |
| `b` | 0 |

The nine presses `baaabaaab` reset the controller to 0. On this input, the first command below reports `true` for both `exact` and `reference.answer`.

## Run the solvers

Use Python 3.10 or later with assertions enabled. No external packages or data are needed.

```sh
python3 -B solve.py examples/reset.json
python3 -B solve.py examples/history.json --seed 0
python3 -B solve.py examples/rank-two.json --mode exact
make check
```

For an automaton with n states, give each letter an array of n destinations in order of starting states 0 through n−1. With an empty alphabet, give the size explicitly, as in `{"states":3,"letters":[]}`. Use `-` as the path to read standard input.

By default, the exact solver checks whether every pair of states can be merged and reports the result in `exact`. `reference.answer` gives the randomized decision. A timeout returns false and can miss a reset. Use `--mode exact` for a conclusive answer or `--mode reference` to skip the pair graph.

With seed 0, the history example reuses a set of possible states from an earlier search. A terminal component is a maximal group of mutually reachable states that no command leaves. The option `--restart` discards history while the current image contains more than half the states of the unique terminal component.

Exit codes are 0 for a completed run, 1 for differing answers and 2 for invalid input.

## Reproduce the checks

`make check` tests the interface, boundary cases, both restart policies and an injected timeout. `make full` also builds the C++ test and compares seven runs byte for byte with `expected/`. Allow several minutes. We used Linux, Python 3.12.16, GNU Make and g++ 14.2.0 with C++17. Without Make, run `python3 -B -m checks.smoke` and `python3 -B verify.py`.

| Make target | Coverage |
| --- | --- |
| `tests` | Rooted contractions, matching, adaptive searches and 2,301 pair-graph comparisons |
| `binary4` | All 65,536 four-state binary tables against the pair graph |
| `reps5` | 47 first letters up to state relabeling, each with all 3,125 second letters, against exact subset search |
| `exact5` | Single-source parity criterion and shortest violation depth in 151,083,225 nonconstant idempotent contexts across all 9,765,625 labeled five-state binary tables |
| `sampler` | 23,424 probability bounds using exact distributions over subsets |
| `generators` | Transitivity and orbit counts on small permutation systems and 300 larger examples |
| `packing` | Grouped Beneš routing and the fourth tensor power of a code over the field of 32 elements |

The first three targets make 214,712 direct solver comparisons. Some cases recur. The five-state exhaustive target compares parity depth with direct subset search. The end-to-end solver runs on the representative set of five-state inputs. Gaussian elimination diagnoses timeouts in the fixed-seed tests and never supplies the solver's answer.

## Scope

`dfa/reference.py` uses explicit maps, checkpoint spacing one, dense random mixtures and deterministic matching. For a terminal component of size n, it tries up to six searches of 4(n+1) steps per invocation and up to 10,000 translation attempts. These budgets and restart thresholds differ from the theoretical schedule. The reference solver finds the terminal component by repeated reachability searches and stores explicit permutation tables. The routing test uses direct matrix transposes. The code omits the fast tape simulation. The time and error bounds in Theorem 1.1 apply to the algorithm in the paper. The reference solver has different resource limits and carries no claim of a two-thirds success probability.

Released under the [MIT License](LICENSE).
