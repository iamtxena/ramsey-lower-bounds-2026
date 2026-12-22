# Independent adversarial audit: R(7,27) >= 1880, R(5,31) >= 1152, R(5,32) >= 1166

Audit date: 22 December 2026. Auditor: a Claude session separate from the one that produced the results. That is separate code and a
separate reading, but the same model vendor, so this is not a substitute for review by a person.

VERDICT: VERIFIED_NEW_RECORD

**Scope of the verdict line.** It applies first to **R(7,27) >= 1880**, and also to **R(5,31) >= 1152** and **R(5,32) >= 1166**, whose missing
hypothesis this audit verified. All three are proved here with new code, and no equal or larger value was found in the sources listed in section 3. "New record" means "not found in those sources"; it cannot mean more than that.

| claim | correct? | new? |
|---|---|---|
| R(7,27) >= 1880 | **Yes, unconditional.** Every hypothesis was re-verified with new code | No equal or better value found. Best earlier value we can derive: 1871 |
| R(5,31) >= 1152 | **Yes, and the condition is now removed**: this audit verified alpha(X(281,4,{0})) <= 28 | No equal or better value found. Best derived: 1146 |
| R(5,32) >= 1166 | **Yes**, same | No equal or better value found. Best derived: 1157 |

**How much is new.** The gain for R(7,27) is +9 over a value that follows in one line from a five-day-old public result, R(7,25) >= 1843
(Petebacher/ramsey-lift2). The large graph and the gluing theorem are other people's work. What this sprint adds is a 15-vertex common induced
subgraph and its split. None of this bears on Erdős Problem 78, which asks for an explicit construction for R(k,k) > C^k; the draft says so too.

---

## 1. Code and witness audit

### 1.1 What the bound rests on
The 1879-vertex graph F is a gluing, so "no independent 27-set" is not searched for directly on F, neither by the authors nor by me. It follows from
alpha(F) <= alpha(G) + alpha(H) = 24 + 2. "No K7" is checked directly on F. The chain has four links, and I checked each one:

1. G, the leading 1842-vertex block of the stored file, has no independent 25-set (exhaustive search).
2. H, on 22 vertices, has no K7 and no independent 3-set (plain enumeration).
3. The stored F is exactly the gluing of G and H along M, checked on all 1,766,260 vertex pairs (diagonal included).
4. F has no K7 (exhaustive search from all 1879 vertices, using no symmetry).

### 1.2 My verification programs
Files are in `audit_work/`. They share no code with `verify.py`, `cliquecheck.c` or `code/`. They read the **stored witness files**, so they test
the artifact that would be submitted and not a rebuilt copy.

- `indep2.cpp`: clique search with greedy colour classes plus recolouring. (`indep.cpp` is a slower first version; `patch.py` turns it into `indep2.cpp`.)
- `indep2_target_only.cpp`: the same program without the "one smaller" control search. Used only for the q = 281 graph.
- `ctl28.cpp`: the q = 281 positive control (section 2.4).
- `hyp.py`: checks the hypotheses of Theorem 3 from the text of the paper.

**Symmetry in the independent-set search on G.**
- Matrices acting on F_q^2 are turned into vertex permutations. Each is tested as an automorphism on the stored adjacency matrix and dropped if it
  fails. The scalar matrix 2I does fail and is dropped, which shows the test can reject.
- Orbits of unordered vertex pairs come from union-find over *all* pairs, so no transitivity or orbit formula is assumed.
- Orbits O1, O2, ... are processed in order: search for a set containing one representative pair of Oi, then delete all pairs of Oi.
  This is valid because each deleted set is a union of orbits, so the remaining graph is still invariant.
- Inside each case, a second reduction uses permutations fixing the representative pair. Each is checked on the *current* graph, after deletions.

**Commands** (run in `audit_work/`, 12 cores):
```
g++ -O3 -march=native -fopenmp -std=c++17 -o indep2 indep2.cpp
./indep2 ../witnesses/r7_27_glued_n1879.hex 1842 613 3 7 25 3      # run2_7_27.log
python3 hyp.py ../witnesses                                         # hyp.log
```
**Output of `indep2`** (16.5 s wall):
```
../witnesses/r7_27_glued_n1879.hex: n=1879 edges=574235 simple symmetric OK
[whole graph, no symmetry] K7 present: 0  (6.4s, 137188068 nodes)
  control K6 found: 1 verified: 1
leading 1842-block equals X(613,3,{0}) entry by entry: OK
  matrix [1 1;0 1] automorphism: 1
  matrix [1 0;1 1] automorphism: 1
  matrix [0 1;612 0] automorphism: 1
  matrix [8 0;0 1] automorphism: 1
  matrix [2 0;0 307] automorphism: 1
  matrix [2 0;0 2] automorphism: 0 (not used)
  non-edges 1130988 fall into 3 orbits: 1842 564573 564573
    stabiliser gens 3, level-2 orbits searched: 613 1 (1.6s)
    target 24, orbit 0, rep (1,0), |common non-nbrs|=614: found=0 (1.6s)
    stabiliser gens 3, level-2 orbits searched: 408 (0.0s)
    target 24, orbit 1, rep (3,1), |common non-nbrs|=816: found=1 (1.6s)
    explicit independent 24-set re-checked: 1
  independent 24-set in G: 1 (18051012 nodes)
    stabiliser gens 3, level-2 orbits searched: 613 1 (1.1s)
    target 25, orbit 0, rep (1,0), |common non-nbrs|=614: found=0 (1.1s)
    stabiliser gens 3, level-2 orbits searched: 408 204 204 (6.9s)
    target 25, orbit 1, rep (3,1), |common non-nbrs|=816: found=0 (8.0s)
    stabiliser gens 3, level-2 orbits searched: 204 (0.0s)
    target 25, orbit 2, rep (3,2), |common non-nbrs|=204: found=0 (8.0s)
  independent 25-set in G: 0 (66987277 nodes)
RESULT PASS

real	0m16.450s
```
**Output of `hyp.py`** (1.8 s):
```
glue_7_27: k=7 s=25 t=3 n(F)=1879
  ok   H_nonedges equals quoted McKay graph6 string
  ok   string is line 13 of r37_22.g6
  ok   H is a (7,3)-graph on 22 vertices
  ok   n(F) = n(G)+n(H)+n(M) = 1842+22+15
  ok   M: both embeddings injective
  ok   M induced in G and in H (same edges)
  ok   W1, W2 nonempty, partition V(M): sizes 13,2
  ok   no K6 in M[W1+v] for v in W2
  ok   no K6 in M[W2+v] for v in W1
  ok   stored F equals the graph F of the proof of Theorem 3, all 1766260 pairs
  ok   arithmetic: R(7,27) >= 1880
glue_5_31: k=5 s=29 t=3 n(F)=1151
  ok   H is a (5,3)-graph on 13 vertices
  ok   n(F) = n(G)+n(H)+n(M) = 1128+13+10
  ok   M: both embeddings injective
  ok   M induced in G and in H (same edges)
  ok   W1, W2 nonempty, partition V(M): sizes 6,4
  ok   no K4 in M[W1+v] for v in W2
  ok   no K4 in M[W2+v] for v in W1
  ok   stored F equals the graph F of the proof of Theorem 3, all 662976 pairs
  ok   arithmetic: R(5,31) >= 1152
glue_5_32: k=5 s=29 t=4 n(F)=1165
  ok   H is a (5,4)-graph on 24 vertices
  ok   n(F) = n(G)+n(H)+n(M) = 1128+24+13
  ok   M: both embeddings injective
  ok   M induced in G and in H (same edges)
  ok   W1, W2 nonempty, partition V(M): sizes 8,5
  ok   no K4 in M[W1+v] for v in W2
  ok   no K4 in M[W2+v] for v in W1
  ok   stored F equals the graph F of the proof of Theorem 3, all 679195 pairs
  ok   arithmetic: R(5,32) >= 1166
HYPOTHESES PASS (alpha(G) checked separately)
```
Both positive controls fired: a K6 in F and an independent 24-set in G were found and re-checked edge by edge. So alpha(G) = 24 exactly.

**An incomplete run, for the record.** My first version, without the second-level reduction, was stopped at its 600 s limit (`run_7_27.log`). By then it
had completed the K7 search and the first pair orbit, with the same results. The complete run above replaces it.

### 1.3 Review of the authors' code
**No bug affecting a claimed bound was found.** What I looked for:

| item | finding |
|---|---|
| `cliquecheck.c`: pruning | Sound. P is covered by need-1 independent classes plus leftovers, so a clique of size `need` must use a leftover. Each leftover is removed after its branch |
| `cliquecheck.c`: roots | Sound. A clique is found at its highest vertex, and the `part/parts` split covers every root |
| `cliquecheck.c`: limits | n <= 2048 matches the 32-word rows; the 2100-byte line buffer is enough; asymmetric input or loops are rejected |
| exit codes | Callers require the set of return codes to equal {0}. A crash, bad input or an empty job list therefore counts as failure |
| `verify.py`: orbit labels | Sound. Labels are merged for (x,y) and (y,x), invariance is tested under every generator, and a final assertion checks that all pair types were covered |
| `verify.py`: level-2 orbits | Sound. Generators must fix both chosen vertices and preserve both adjacency and labels. The `>= i` suffix rule is the right one |
| off-by-one | Targets are K-2 after fixing a pair and K-3 after fixing a triple: correct. n(F) = 1879 gives R >= 1880: correct |
| `glue()` split test | "Every K6 of M has 2 to 4 vertices in each part" is equivalent to the hypothesis of Theorem 3 (section 2) |
| hex padding | My reader requires the padding bits to be zero; they are |

Weaknesses that do not change the result:

1. **"ALL OK" hides a condition.** `verify.py` prints `ALL OK` and exits 0 for the R(5,31) and R(5,32) cases although their independence bound is assumed.
   The condition appears only in the per-case line. The exit code should not be read as unconditional verification of those two.
2. **`cond` is printed but not enforced** in `verify_r5_31.py`. This is harmless, because K5-freeness of F is checked directly.
3. **`python3 -O` would strip the assertions** that carry many of the checks. Run the scripts without `-O`.
4. **`--write` overwrites the witness** just before comparing with it, so "file ok" means nothing in that mode.
5. **`-mcpu=native`** is a deprecated spelling on x86 GCC. It worked here (GCC 15.2). The draft says it was only tested on Apple silicon.

### 1.4 Rerun of the authors' verifiers
```
python3 verify.py 7,25       -> exit 0, 45 s   (audit_work/orig_verify_7_25.log)
   n=1842 degree=613 no K7: True no independent 25-set: True ... => R(7,25)>=1843: True
   GLUED: |M|=15, n=1879, no K7 (all 1879 roots): True control K6 found: True file ok: True => R(7,27)>=1880: True
python3 verify_r5_31.py 31   -> exit 0   (audit_work/orig_verify_r5.log)
python3 verify_r5_31.py 32   -> exit 0
```
**Not audited:** bound B (the 1878-vertex graph over GF(625)), which is weaker and not needed, and the round 1-2 graphs for R(5,13), R(6,18) and R(9,17),
which the draft itself says were already published. I read the glue-related and verification code closely; I did not review the search heuristics in
`code/` line by line, because no bound depends on them: they only propose witnesses.

---

## 2. The construction theorem

### 2.1 Exact statement
The draft's authors had read the theorem only through another repository. I read the original
([author's PDF](https://www.cs.rit.edu/~spr/PUBL/paper68.pdf), pp. 4-6; SIAM J. Discrete Math. 25 (2011) 394-400):

> **Theorem 3.** Let k >= 4 and s, t >= 2. Given a (k,s)-graph G and a (k,t)-graph H, let M be a graph isomorphic to induced subgraphs of G and H.
> If the vertex set VM can be partitioned into two nonempty sets, VM = W1 ∪ W2, so that for every v ∈ VM − Wi and i ∈ {1,2} there is no K_{k−1} in
> M[Wi ∪ {v}], then R(k, s+t−1) >= n(G) + n(H) + n(M) + 1.

Here a (k,s)-graph has no K_k and no independent set of size s. The graph F in the proof has vertex set VG ∪ VH ∪ W1 ∪ W2 and these edges:
- the edges of G, H, M[W1] and M[W2], with nothing between W1 and W2;
- w_i to the G-neighbours of u_i and to the H-neighbours of v_i, but not to u_i or v_i themselves;
- the matching u_i v_i.

The authors' F is this graph, and `hyp.py` confirms it for all three witness files on every pair.

### 2.2 Hypotheses, one by one

| hypothesis | R(7,27) | R(5,31) | R(5,32) |
|---|---|---|---|
| k >= 4; s, t >= 2 | k=7, s=25, t=3: ok | k=5, s=29, t=3: ok | k=5, s=29, t=4: ok |
| G has no K_k | X(613,3,{0}): ok, searched inside F | X(281,4,{0}): ok, searched inside F | same graph: ok |
| G has no independent s-set | none of size 25: **verified here** | none of size 29: **verified here** (2.4) | same |
| H is a (k,t)-graph | 22 vertices, McKay (3,7) complement: ok | C13(2,3,4,6): ok | 24 vertices, McKay (4,5) complement: ok |
| M induced in G and in H, embeddings injective | 15 vertices: ok | 10 vertices: ok | 13 vertices: ok |
| W1, W2 nonempty and partition VM | 13 + 2: ok | 6 + 4: ok | 8 + 5: ok |
| no K_{k-1} in M[W1+v], v in W2 | no K6: ok | no K4: ok | no K4: ok |
| no K_{k-1} in M[W2+v], v in W1 | no K6: ok | no K4: ok | no K4: ok |
| vertex count | 1842+22+15 = 1879 | 1128+13+10 = 1151 | 1128+24+13 = 1165 |
| conclusion | R(7, 25+3-1) >= 1880 | R(5, 29+3-1) >= 1152 | R(5, 29+4-1) >= 1166 |

**Equivalence with the authors' test.** M[Wi + v] contains K_{k-1} for some v outside Wi exactly when some K_{k-1} of M has at most one vertex outside Wi.
So the hypothesis says that every K_{k-1} of M has at least 2 vertices in each part. For k = 7 that means splits 2+4, 3+3 or 4+2 of each K6; for k = 5, 2+2 of each K4.
In the R(7,27) case M contains exactly one K6 and it is split 4+2, so the condition is met non-trivially.

### 2.3 Why the theorem holds: a proof checked independently of the paper's wording
**Independence number.** Let I be independent in F. Take w_x in I.
- If x is in W1, replace w_x by g(x), its copy in G; if g(x) is already in I, replace it by h(x), its copy in H.
- If x is in W2, do the same with G and H exchanged.

Since g(x) ~ h(x), at most one of them is in I, so a free copy always exists, and different w's go to different vertices. |I| is therefore unchanged.
The vertices that end up in G are independent in G:
- *Original against replaced.* w_x has the same neighbours in G as g(x), and w_x was in I. So g(x) has no neighbour among the original vertices of I in G.
- *Two replaced, same part.* w_x and w_y are both in I and non-adjacent. Within a part, adjacency is adjacency in M. So xy is not an edge of M, nor of G.
- *Two replaced, x in W1 and y in W2.* y went to G only because h(y) is in I. w_x is also in I, so w_x is not adjacent to h(y), so xy is not an edge of H, nor of M, nor of G.

The argument in H is symmetric. Hence |I| <= alpha(G) + alpha(H). This holds for *any* split; the split condition is needed only for cliques.

**Cliques.** Let S be a K_k in F.
- If S meets both G and H, it does so in one matched pair u_j, v_j, because the matching gives the only G-H edges. The other k-2 vertices lie in one part Wi and,
  with j, form K_{k-1} in M. Here j is not in S ∩ Wi, since w_j is not adjacent to u_j. That K_{k-1} has at most one vertex outside Wi, which is excluded.
- Otherwise S avoids, say, H, and it uses only one part Wi. Mapping each w_x to g(x) gives a K_k in G. No two vertices collide, since w_x is not adjacent to g(x).

For these three witnesses the clique side does not rest on this argument, because F was searched directly.

### 2.4 What the conditional bounds are conditional on, and its verification
As submitted, exactly one statement: **alpha(X(281,4,{0})) <= 28**, i.e. the 1128-vertex graph has no independent 29-set. This is the content of ramsey-lift2's
R(5,29) >= 1129. Everything else in both constructions is verified above.

**Evidence from the source.** [ramsey-lift2](https://github.com/Petebacher/ramsey-lift2) reports three exhaustive programs (`clq`, `chk.c`, `fclq_fast`; the log
`run_exact_x281.log` shows the target-28 search in the neighbourhood of a vertex ending in NONE, about 1.1e10 nodes). By vertex-transitivity that is the right target.
Its own reviewer checked the reduction but did not repeat this search, and recorded that an earlier script had used a wrong target for this graph
(kept out of the release). The work is unrefereed.

**My own search.** It ran to completion and **confirms the hypothesis**: no independent 29-set exists (7m25.828s wall on 12 cores). The orbits of non-adjacent pairs were all closed:
```
./indep2t ../witnesses/r5_31_glued_n1151.hex 1128 281 4 5 29 2      # run_x281_alpha.log
    target 29, orbit 0, rep (2,0), |common non-nbrs|=564: found=0 (39.4s)
    target 29, orbit 1, rep (1,0), |common non-nbrs|=562: found=0 (115.1s)
    target 29, orbit 2, rep (4,2), |common non-nbrs|=630: found=0 (445.8s)
    target 29, orbit 3, rep (4,1), |common non-nbrs|=280: found=0 (445.8s)
    target 29, orbit 4, rep (4,3), |common non-nbrs|=70: found=0 (445.8s)
  independent 29-set in G: 0 (3312909107 nodes)
RESULT PASS
```
**Positive control.** The same search code with target 28 and the largest orbits first (`ctl28.cpp`, `run_x281_control28.log`) finds an independent 28-set in 19 s,
re-checked pair by pair. So alpha(X(281,4,{0})) = 28 exactly, and the search does find sets of the largest size that exists. (That log ends in `RESULT FAIL` because
the program reports "fail" whenever a set of the target size exists. Here that is the wanted outcome.)

With this verification, both bounds hold unconditionally, resting on ramsey-lift2 only for the idea of the graph.

---

## 3. Novelty

### 3.1 Sources compared (all accessed 22 December 2026)

| source | R(7,27) | R(5,31) | R(5,32) |
|---|---|---|---|
| [DS1.18](https://www.cs.rit.edu/~spr/ElJC/ejcram18.pdf), 24 April 2026 (latest revision) | not tabulated: Table IIa stops at l = 23 | not tabulated | not tabulated |
| [ramseygraphs.org](https://ramseygraphs.org/cell/7/27) cell pages | 1849 (formula, from R(4,26) >= 463); graph on file gives 1009 | [901](https://ramseygraphs.org/cell/5/31) | [966](https://ramseygraphs.org/cell/5/32) |
| [ramsey-lift2](https://github.com/Petebacher/ramsey-lift2) (commit a481b74) | none; gives R(7,25) >= 1843 | none; gives R(5,29) >= 1129 | none |
| [8rulerstar/ramsey-lower-bounds](https://github.com/8rulerstar/ramsey-lower-bounds) (e4f0290, 22 Dec) | none | none | none |
| [jamesal1/ramsey_records](https://github.com/jamesal1/ramsey_records) (b5230ee, 20 Dec) | none | none | none |
| [ste-al/ramsey-zero](https://github.com/ste-al/ramsey-zero) (047d664) | none | 901 | 966 |
| [Petebacher/ramsey-r4-26](https://github.com/Petebacher/ramsey-r4-26) | none; R(4,26) >= 464 gives 4*464-3 = 1853 by rule 2.3.i | - | - |
| [chrispbsmolen/ramsey-witnesses](https://github.com/chrispbsmolen/ramsey-witnesses), [Lachy-Dauth/ramsey-atlas](https://github.com/Lachy-Dauth/ramsey-atlas) | none | none | none |
| arXiv: 40 newest abstracts matching "Ramsey numbers" and "lower bounds"; [2612.34717](https://arxiv.org/abs/2612.34717) in full text | none | none | none |
| Web searches, two of them extended | none | none | none |

For the repositories, "none" means that a text search of a clone found no mention of the cell. The clones were deleted afterwards; the commits are given above
where recorded. Downloaded pages and PDFs are in `audit_work/web/`.

### 3.2 Best values derivable from earlier results
A fair comparison must include what earlier results already imply. I recomputed this by hand from the survey's rules:

**R(7,27)**
- Rule 2.3.h with the k-2 term (Corollary 3 of the 2011 paper): R(7,25) + R(7,3) + 5 = 1843 + 23 + 5 = **1871**. This is the best.
- Two steps of +2k-2 = 12 from 1843: 1867.
- R(7,24) + R(7,4) + 5 = 1645 + 49 + 5 = 1699.
- Rule 2.3.i, 4R(4,26) - 3 with R(4,26) >= 464: 1853. **This route is the main threat:** a published R(4,26) >= 471 would give 1881 and overtake the claim. None was found.
- The multi-copy rules (four, seven or twelve copies) start from R(6,s) with s <= 14 and stay far below.

**R(5,31):** 1129 + R(5,3) + 3 = 1129 + 14 + 3 = **1146**. Two steps of +8 give 1145. 4R(3,30) - 3 = 801.

**R(5,32):** 1129 + R(5,4) + 3 = 1129 + 25 + 3 = **1157**. From the new 1152 one step gives 1160.

These agree with the draft's comparison column. The claims beat them by 9, 6 and 9.

### 3.3 Limits of the novelty check
- **Zenodo refused my automated requests (HTTP 403).** So I did not read two deposits of 21 December, "Witness colourings for
  [13](https://zenodo.org/records/25476674) / [10](https://zenodo.org/records/25480691) new lower bounds on small Ramsey numbers". The one bound visible in a search snippet
  is for wheels, R(W6,K7), which suggests small non-classical cases, but **a person should open both before any submission**. R. Galyavin's Zenodo values I know
  only as quoted by ramsey-lift2.
- For leapsinbounds.org I read only the front page, which mentions none of these cells.
- Not searched: MathSciNet, zbMATH, Chinese-language journals.
- This area is moving daily. The cell pages should be rechecked on the day of any submission.

---

## 4. Verdict and reasoning

**R(7,27) >= 1880 is correct.** The argument in full:
1. The stored 1879-vertex graph F is simple and symmetric, and contains no K7. This was shown by exhaustive search over all vertices with no symmetry assumption.
2. Its leading 1842 vertices induce X(613,3,{0}), checked entry by entry. This graph has no independent 25-set. The search covers all 3 orbits of non-adjacent
   pairs, using only automorphisms tested on the stored matrix.
3. The next 22 vertices induce a graph with no independent 3-set.
4. The last 15 vertices are attached exactly as in the proof of Theorem 3, checked on all pairs. By section 2.3, any independent set of F can be moved, without
   changing its size, into G ∪ H with an independent part in each. So alpha(F) <= 24 + 2 = 26.
5. F therefore has 1879 vertices, no K7 and no independent 27-set, which is the statement R(7,27) >= 1880.

Two implementations with different search code (the authors' and mine) agree on every step, and both find the expected structures one size smaller.

**It is new as far as I could determine.** The best published value for the cell is 1849 and the best derivable one is 1871.

**R(5,31) >= 1152 and R(5,32) >= 1166 are also correct, and no longer conditional.** The one missing hypothesis was verified in this audit (section 2.4). They rest on a single completed search by me plus the three reported by ramsey-lift2; the draft's own verifier still assumes it.

**Recommendations**
1. Describe R(7,27) >= 1880 as "a gluing of known graphs by a known theorem". Credit ramsey-lift2 for G, McKay for H, and Xu, Shao and Radziszowski for the construction.
2. State the novelty relative to 1871, not only relative to the listed 1849.
3. Cite the original Theorem 3, whose text is now checked, and drop the note that it was read second-hand.
4. The two R(5,.) bounds can be stated without the condition if this audit's search is included as evidence, ideally after one more independent run.
5. Open the two Zenodo deposits in section 3.3 and recheck ramseygraphs.org immediately before submitting.
