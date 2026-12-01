# Perfect Code Edge Repair Bounds

Analytic proofs and an independent computational verifier resolving Problems 1 and 2 (Part 2) and contributing to Problem 4 of L. M. Paleta, *Maximum Edge Repair Costs of Perfect Codes in Graphs* ([arXiv:2611.41121](https://arxiv.org/abs/2611.41121), November 30, 2026).

## Main Results

Let $\Gamma = (V, E)$ be a finite simple graph of order $n \ge 2$, $\mathrm{PC}(\Gamma)$ its family of perfect codes (efficient dominating sets), $r(\Gamma, C; e) = \min_{D \in \mathrm{PC}(\Gamma - e)} |C \triangle D|$ the single-edge repair cost, $R(\Gamma, C) = \max_{e \in E} r(\Gamma, C; e)$, $\sigma_R(\Gamma) = R_{\max}(\Gamma) - R_{\min}(\Gamma)$, and $M(n)$ the maximum finite $R(\Gamma, C)$ over connected graphs of order $n$.

1. **Theorem 1 & Corollary 1 (Exact $M(n)$ for all $n \ge 2$, Problem 1):** For every finite simple graph $\Gamma$ of order $n \ge 2$ (connected or disconnected), every $C \in \mathrm{PC}(\Gamma)$, and every repairable edge $e \in E(\Gamma)$,

```math
r(\Gamma, C; e) \le \left\lceil \frac{2n - 1}{3} \right\rceil.
```

Combined with Paleta's lower bound, this gives the exact value for all $n \ge 2$:

```math
M(n) = \left\lceil \frac{2n - 1}{3} \right\rceil.
```

The proof partitions $V(\Gamma)$ into $(C \setminus D, D \setminus C, C \cap D, U)$, observes that $(\Gamma - e)[(C \setminus D) \cup (D \setminus C)]$ is a perfect matching plus at most one isolated vertex, and shows that an auxiliary multigraph $H$ on $k + 1$ vertices with at most $|U|$ edges must be connected (otherwise flipping a component away from the root yields a strictly closer repair).

2. **Corollary 2 (Structural Equality Rigidity):** Whenever $r(\Gamma, C; e) = \lceil (2n - 1)/3 \rceil$ for $n = 3q$ or $n = 3q + 1$, every optimal repair $D$ satisfies $C \cap D = \varnothing$, $|U| = q$, and the auxiliary multigraph $H$ is a tree on $q + 1$ vertices.

3. **Theorem 2 (Unbounded Spread, Problem 2 Part 2):** For every integer $t \ge 1$, the connected graph $\Gamma_t$ of order $n = 5t + 4$ (a clique $K_4$ with $t$ vertex-disjoint 5-vertex $(z_i, K_4^{(i)})$ gadgets attached at a single vertex $x \in K_4$) is fully edge-repairable with $1 + 3^{t+1}$ perfect codes and satisfies

```math
R_{\min}(\Gamma_t) = 2, \qquad R_{\max}(\Gamma_t) = 2t + 2, \qquad \sigma_R(\Gamma_t) = 2t = \frac{2}{5}(n - 4) \to \infty.
```

4. **Theorem 3 (Degree Threshold for Non-Repairable Regular Graphs, Problem 4):** Every connected $2$-regular graph admitting a perfect code is fully edge-repairable, whereas for every $d \ge 3$ there exists a connected $d$-regular graph $R_d$ of order $2(d + 1)$ admitting a perfect code that fails to be fully edge-repairable ($R_{\max}(R_d) = \infty$; for $d \ge 4$, $R_d$ has a unique perfect code).

## Remaining Open Questions

- Complete isomorphism classification of all connected fully edge-repairable pairs $(\Gamma, C)$ attaining $M(n)$ for $n \ge 8$.
- Characterization of all connected graphs with $R_{\min}(\Gamma) = R_{\max}(\Gamma) < \infty$ (Problem 2, Part 1).
- Complete characterization of fully edge-repairable trees (Problem 3) and of all non-repairable and extremal regular graphs (Problem 4).

## Files

- `proof.tex` -- self-contained LaTeX proofs of Theorems 1--3 and Corollaries 1--2.
- `verify.py` -- independent verifier checking Theorem 1 & Corollary 2 across all 1,252 graphs of order $n \le 7$ (8,491 triples) plus 1,500 random graphs ($8 \le n \le 12$), Theorem 2 exhaustively for $t \in \{1, 2, 3\}$, and Theorem 3 exhaustively for $3 \le d \le 9$.
- `test_verify.py` -- unit tests.

## Running Verification

```bash
python3 -W error verify.py
python3 -W error -m unittest -v test_verify.py
```
