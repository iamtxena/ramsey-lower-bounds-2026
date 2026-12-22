# New lower bounds for three off-diagonal Ramsey numbers

**R(7,27) ≥ 1880, R(5,31) ≥ 1152, R(5,32) ≥ 1166** — each proved by an explicit graph, with no extra hypotheses.

Author (public name): **Txena** (Albert Solana). December 2026.

| Bound | Witness graph | ramseygraphs.org (22 Dec 2026) | Best bound we could derive from earlier sources |
|---|---|---|---|
| R(7,27) ≥ 1880 | 1879 vertices, no K7, no independent 27-set | 1849 (formula, from R(4,26)) | 1871 (DS1 rule 2.3.h from R(7,25) ≥ 1843) |
| R(5,31) ≥ 1152 | 1151 vertices, no K5, no independent 31-set | 901 (graph 5-31-900-1) | 1146 (same rule from R(5,29) ≥ 1129) |
| R(5,32) ≥ 1166 | 1165 vertices, no K5, no independent 32-set | 966 (graph 5-32-965-1) | 1157 (same rule) |

We found no equal or larger value in: Radziszowski's survey DS1 (rev. #18), ramseygraphs.org, leapsinbounds.org, the GitHub repositories of
Petebacher (ramsey-lift2), 8rulerstar, jamesal1 and ste-al, Zenodo records 25476674 and 25480691 (21 Dec 2026; they cover other graph families), and web searches.
That is not a proof of novelty. Please tell us about any earlier or better bound.

## What is new and what is not
This is **not a new method**. Each graph glues two published graphs with **Theorem 3 of Xu, Shao and Radziszowski**
(*SIAM J. Discrete Math.* 25 (2011) 394–400): if G and H share an induced subgraph M, the glued graph F on |G|+|H|+|M| vertices has
α(F) ≤ α(G)+α(H); clique-freeness is checked directly on F.

- **R(7,27):** G = X(613,3,{0}) (1842 vertices, no K7, α = 24), from **Petebacher / ramsey-lift2** (Dec 2026, R(7,25) ≥ 1843), a Mathon-type cyclotomic graph;
  H = complement of a (3,7)-graph on 22 vertices from **Brendan McKay**'s r37_22.g6 (line 13, 0-based); |M| = 15.
- **R(5,31), R(5,32):** G = X(281,4,{0}) (1128 vertices, no K5, α = 28, from ramsey-lift2's R(5,29) ≥ 1129);
  H = circulant C13(2,3,4,6) (|M| = 10) resp. the complement of a (4,5)-graph on 24 vertices from McKay's r45_24.g6 (|M| = 13).
- Our contribution is only the common induced subgraphs M and their splits (witnesses/glue_*.json), found by beam search, and the verification.
- α(X(281,4,{0})) ≤ 28 was previously reported by ramsey-lift2 but is **re-proved here** by an exhaustive orbit search (independent/indep2_target_only.cpp, ~8 min on 12 cores),
  with a positive control that finds an independent 28-set.

## Files
- `graph6/*.g6` — the three witness graphs in graph6 (what ramseygraphs.org accepts).
- `witnesses/*.hex` — the same graphs as adjacency rows in hex; `r7_25_n1842.hex` is the base graph G; `glue_*.json` give M, its split and H.
- `data/glue/r37_22.g6` — McKay's (3,7)-graphs on 22 vertices (source of H).
- `verify.py`, `verify_r5_31.py`, `cliquecheck.c` — first verifier: rebuilds each graph from the definition, compares with the stored file, exhaustive clique search with positive controls.
- `independent/` — second verifier written separately (no shared code): `indep2.cpp`, `indep2_target_only.cpp`, `ctl28.cpp`, `hyp.py`; `independent/logs/` has the original run logs.
- `AUDIT.md` — the full audit report.
- `tools/check_graph6.py` — checks that the graph6 files encode exactly the hex witnesses.

## Reproduce
Needs python3, cc and g++ with OpenMP (tested on x86_64 Linux, 12 cores; about 10–15 minutes):
```
./reproduce.sh
```
It must end with `ALL CHECKS PASSED`. Do not run the Python scripts with `python3 -O` (it strips the assertions).

## AI assistance (full disclosure)
The searches, the gluing, both verifiers and the audit were done by AI agents (Claude Code, Anthropic Claude models for the search and gluing; Claude Opus 5.6 for the separate audit),
directed by Txena. The audit was a separate session with separately written code, but it is the **same model vendor**, and **no human referee has checked this yet**.
All claims rest on the explicit graphs, which anyone can check with the code here or any clique solver.

## Credits
Petebacher (ramsey-lift2), Brendan D. McKay (Ramsey graph collections), Xu Xiaodong, Shao Zehui and Stanisław Radziszowski (gluing theorem), R. Mathon (cyclotomic covers), and S. Radziszowski's survey *Small Ramsey Numbers* (DS1).
