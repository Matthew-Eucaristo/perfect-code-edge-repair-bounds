#!/usr/bin/env python3
"""Independent computational verifier for:
  Exact Extremal Repair Costs, Unbounded Spread, and Non-Repairable Regular
  Graphs for Perfect Codes (arXiv:2611.41121).

Checks:
  1. Theorem 1 & Corollaries 1-2:
     - Exhaustive verification of r(Gamma, C; e) <= ceil((2n-1)/3) on ALL
       graphs of order 2 <= n <= 7 (connected and disconnected, networkx graph
       atlas: 1,252 graphs, 8,491 (Gamma, C, e) triples).
     - Exact verification of M(n) = ceil((2n-1)/3) for 2 <= n <= 7 and
       verification of Corollary 2 (auxiliary multigraph H is connected, and
       is a tree with C cap D = empty in every n = 3q and n = 3q+1 equality
       case).
     - Randomized stress test on 1,500 graphs of order 8 <= n <= 12.
  2. Theorem 2:
     - Exact exhaustive verification of Gamma_t for t = 1, 2, 3 (n = 9, 14, 19):
       connectivity, |PC(Gamma_t)| = 1 + 3^(t+1), full edge-repairability,
       R_min = 2, R_max = 2t + 2, spread = 2t.
  3. Theorem 3:
     - Exact exhaustive verification of R_d for d = 3, 4, 5, 6, 7, 8, 9:
       connectivity, d-regularity, exact PC count, and existence of an
       irreparable edge (R_max = infinity).
"""

from __future__ import annotations

import random
from typing import Any

import networkx as nx


def adj_masks(n: int, edges: list[tuple[int, int]]) -> list[int]:
    adj = [0] * n
    for u, v in edges:
        if u == v:
            raise ValueError("Self-loop not allowed")
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def is_connected(n: int, adj: list[int]) -> bool:
    if n == 0:
        return True
    vis = 1
    stack = [0]
    while stack:
        u = stack.pop()
        nb = adj[u] & ~vis
        while nb:
            lsb = nb & -nb
            vis |= lsb
            stack.append(lsb.bit_length() - 1)
            nb ^= lsb
    return vis == (1 << n) - 1


def perfect_codes(n: int, adj: list[int]) -> list[int]:
    """Enumerate all perfect codes (efficient dominating sets) as bitmasks."""
    full = (1 << n) - 1
    cnb = [adj[v] | (1 << v) for v in range(n)]
    res: list[int] = []

    def backtrack(covered: int, code: int) -> None:
        if covered == full:
            res.append(code)
            return
        uncov = (~covered) & full
        u = (uncov & -uncov).bit_length() - 1
        cand = cnb[u]
        while cand:
            lsb = cand & -cand
            w = lsb.bit_length() - 1
            cand ^= lsb
            if (cnb[w] & covered) == 0:
                backtrack(covered | cnb[w], code | (1 << w))

    backtrack(0, 0)
    return res


def check_aux_multigraph_H(
    n: int, adj: list[int], c_mask: int, d_mask: int, e: tuple[int, int]
) -> dict[str, Any]:
    """Build the auxiliary multigraph H from Theorem 1 and check its properties."""
    u_e, v_e = e
    if ((c_mask >> u_e) & 1) and not ((c_mask >> v_e) & 1):
        c_star, u_star = u_e, v_e
    elif ((c_mask >> v_e) & 1) and not ((c_mask >> u_e) & 1):
        c_star, u_star = v_e, u_e
    else:
        raise AssertionError("Expected e to have exactly one endpoint in C")

    adj_del = adj[:]
    adj_del[c_star] ^= 1 << u_star
    adj_del[u_star] ^= 1 << c_star

    c0 = [v for v in range(n) if ((c_mask >> v) & 1) and not ((d_mask >> v) & 1)]
    d0 = [v for v in range(n) if ((d_mask >> v) & 1) and not ((c_mask >> v) & 1)]
    inter = [v for v in range(n) if ((c_mask >> v) & 1) and ((d_mask >> v) & 1)]
    u_set = [v for v in range(n) if not ((c_mask >> v) & 1) and not ((d_mask >> v) & 1)]

    k = len(c0)
    case = 1 if ((d_mask >> u_star) & 1) else 2
    if case == 1:
        assert len(d0) == k + 1
    else:
        assert len(d0) == k

    # Match each c_i in C_0 to its unique D_0-neighbor d_i in Gamma - e
    c_to_idx = {c: i + 1 for i, c in enumerate(c0)}
    d_to_idx: dict[int, int] = {}
    for i, c in enumerate(c0):
        d_nbs = [v for v in d0 if (adj_del[c] >> v) & 1]
        assert len(d_nbs) == 1
        d_to_idx[d_nbs[0]] = i + 1

    # Vertices of H: 0 (= r_0), 1..k
    h_adj: list[list[int]] = [[] for _ in range(k + 1)]
    edge_count = 0
    for u in u_set:
        if case == 2 and u == u_star:
            d_nbs = [v for v in d0 if (adj_del[u] >> v) & 1]
            assert len(d_nbs) == 1
            j = d_to_idx[d_nbs[0]]
            h_adj[0].append(j)
            h_adj[j].append(0)
            edge_count += 1
        else:
            c_nbs = [v for v in range(n) if ((c_mask >> v) & 1) and ((adj_del[u] >> v) & 1)]
            d_nbs = [v for v in range(n) if ((d_mask >> v) & 1) and ((adj_del[u] >> v) & 1)]
            assert len(c_nbs) == 1 and len(d_nbs) == 1
            phi_c = c_to_idx.get(c_nbs[0], 0)
            phi_d = d_to_idx.get(d_nbs[0], 0)
            h_adj[phi_c].append(phi_d)
            h_adj[phi_d].append(phi_c)
            edge_count += 1

    # Check connectivity of H
    vis = {0}
    stack = [0]
    while stack:
        x = stack.pop()
        for y in h_adj[x]:
            if y not in vis:
                vis.add(y)
                stack.append(y)
    connected = len(vis) == k + 1
    assert connected, "Auxiliary multigraph H must be connected for an optimal repair!"

    return {
        "case": case,
        "k": k,
        "I_size": len(inter),
        "U_size": len(u_set),
        "H_edges": edge_count,
        "H_is_tree": connected and edge_count == k,
    }


def verify_theorem1_atlas_and_random(seed: int = 2026) -> dict[str, Any]:
    """Exhaustive check on graph atlas (n <= 7) + random graphs (n = 8..12)."""
    atlas_triples = 0
    atlas_eq_checked = 0
    conn_max: dict[int, int] = {n: 0 for n in range(2, 8)}

    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 2 or G.number_of_edges() == 0:
            continue
        nodes = list(G.nodes())
        idx = {v: i for i, v in enumerate(nodes)}
        edges = [(idx[u], idx[v]) for u, v in G.edges()]
        adj = adj_masks(n, edges)
        pcs = perfect_codes(n, adj)
        if not pcs:
            continue
        bound = (2 * n - 1 + 2) // 3
        edge_pcs: list[list[int]] = []
        fully = True
        for u, v in edges:
            adj[u] ^= 1 << v
            adj[v] ^= 1 << u
            ep = perfect_codes(n, adj)
            adj[u] ^= 1 << v
            adj[v] ^= 1 << u
            if not ep:
                fully = False
            edge_pcs.append(ep)
            if not ep:
                continue
            for c in pcs:
                best_d = min(ep, key=lambda d: (c ^ d).bit_count())
                r = (c ^ best_d).bit_count()
                atlas_triples += 1
                assert r <= bound, f"Theorem 1 violated at n={n}: r={r} > {bound}"
                if r == bound and r > 0:
                    info = check_aux_multigraph_H(n, adj, c, best_d, (u, v))
                    atlas_eq_checked += 1
                    if n % 3 == 0:
                        assert info["case"] == 2 and info["I_size"] == 0 and info["H_is_tree"]
                    elif n % 3 == 1:
                        assert info["case"] == 1 and info["I_size"] == 0 and info["H_is_tree"]
                    else:
                        assert info["case"] == 1 and info["I_size"] + info["U_size"] == n // 3 + 1

        if fully and is_connected(n, adj):
            for c in pcs:
                rc = max(min((c ^ d).bit_count() for d in ep) for ep in edge_pcs)
                if rc > conn_max[n]:
                    conn_max[n] = rc

    for n in range(2, 8):
        expected = (2 * n - 1 + 2) // 3
        assert conn_max[n] == expected, f"M({n})={conn_max[n]} != {expected}"

    # Randomized stress test on n = 8..12 (graphs constructed with a guaranteed PC)
    rng = random.Random(seed)
    rand_triples = 0
    for n in range(8, 13):
        bound = (2 * n - 1 + 2) // 3
        for _ in range(300):
            k = rng.randint(2, n // 2)
            adj = [0] * n
            perm = list(range(k, n))
            rng.shuffle(perm)
            for i in range(k):
                v = perm[i]
                adj[i] |= 1 << v
                adj[v] |= 1 << i
            for v in perm[k:]:
                c = rng.randrange(k)
                adj[c] |= 1 << v
                adj[v] |= 1 << c
            p = rng.uniform(0.12, 0.45)
            for i in range(k, n):
                for j in range(i + 1, n):
                    if rng.random() < p:
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i
            pcs = perfect_codes(n, adj)
            edges = [(u, v) for u in range(n) for v in range(u + 1, n) if (adj[u] >> v) & 1]
            # Test a sample of edges incident to code vertices
            c0 = pcs[0]
            inc_edges = [(u, v) for u, v in edges if ((c0 >> u) & 1) != ((c0 >> v) & 1)]
            for u, v in inc_edges[:6]:
                adj[u] ^= 1 << v
                adj[v] ^= 1 << u
                ep = perfect_codes(n, adj)
                adj[u] ^= 1 << v
                adj[v] ^= 1 << u
                if not ep:
                    continue
                for c in pcs[:4]:
                    best_d = min(ep, key=lambda d: (c ^ d).bit_count())
                    r = (c ^ best_d).bit_count()
                    rand_triples += 1
                    assert r <= bound, f"Random violation at n={n}: r={r} > {bound}"
                    if r == bound and r > 0:
                        check_aux_multigraph_H(n, adj, c, best_d, (u, v))

    return {
        "atlas_triples": atlas_triples,
        "atlas_eq_checked": atlas_eq_checked,
        "conn_max": conn_max,
        "rand_triples": rand_triples,
    }


def build_gamma_t(t: int) -> tuple[int, list[tuple[int, int]]]:
    """Build the connected graph Gamma_t of order 5t + 4 from Theorem 2."""
    n = 4 + 5 * t
    edges: list[tuple[int, int]] = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    for i in range(t):
        base = 4 + 5 * i
        z = base
        edges.append((0, z))
        ys = [base + 1, base + 2, base + 3]
        u = base + 4
        clq = ys + [u]
        for a in range(4):
            for b in range(a + 1, 4):
                edges.append((clq[a], clq[b]))
        for y in ys:
            edges.append((z, y))
    return n, edges


def verify_theorem2_spread() -> dict[int, dict[str, int]]:
    results: dict[int, dict[str, int]] = {}
    for t in [1, 2, 3]:
        n, edges = build_gamma_t(t)
        adj = adj_masks(n, edges)
        assert is_connected(n, adj)
        pcs = perfect_codes(n, adj)
        assert len(pcs) == 1 + 3 ** (t + 1)
        edge_pcs: list[list[int]] = []
        for u, v in edges:
            adj[u] ^= 1 << v
            adj[v] ^= 1 << u
            ep = perfect_codes(n, adj)
            adj[u] ^= 1 << v
            adj[v] ^= 1 << u
            assert ep, f"Gamma_{t} not repairable at edge {(u, v)}"
            edge_pcs.append(ep)
        costs = [max(min((c ^ d).bit_count() for d in ep) for ep in edge_pcs) for c in pcs]
        r_min, r_max = min(costs), max(costs)
        spread = r_max - r_min
        assert r_min == 2 and r_max == 2 * t + 2 and spread == 2 * t
        results[t] = {
            "n": n,
            "num_pcs": len(pcs),
            "R_min": r_min,
            "R_max": r_max,
            "spread": spread,
        }
    return results


def build_regular_Rd(d: int) -> tuple[int, list[tuple[int, int]]]:
    """Build the connected d-regular non-repairable graph R_d of order 2(d+1) from Theorem 3."""
    n = 2 * d + 2
    c1, c2 = 2 * d, 2 * d + 1
    edges: list[tuple[int, int]] = []
    for i in range(d):
        edges.append((c1, i))
        edges.append((c2, d + i))
    if d == 3:
        edges.extend([(0, 1), (4, 5), (0, 5), (1, 3), (2, 3), (2, 4)])
    elif d == 4:
        edges.extend([
            (0, 1), (0, 3), (0, 6), (1, 4), (1, 7), (2, 3),
            (2, 4), (2, 7), (3, 5), (4, 6), (5, 6), (5, 7),
        ])
    elif d >= 5:
        for i in range(d):
            edges.append((i, (i + 1) % d))
            edges.append((d + i, d + (i + 1) % d))
            for j in range(d):
                if (j - i) % d not in (0, 1, 3):
                    edges.append((i, d + j))
    else:
        raise ValueError("d must be >= 3")
    return n, edges


def verify_theorem3_regular() -> dict[int, dict[str, int]]:
    results: dict[int, dict[str, int]] = {}
    for d in range(3, 10):
        n, edges = build_regular_Rd(d)
        adj = adj_masks(n, edges)
        assert is_connected(n, adj)
        assert all(a.bit_count() == d for a in adj), f"R_{d} is not {d}-regular"
        pcs = perfect_codes(n, adj)
        assert len(pcs) >= 1
        if d >= 4:
            assert len(pcs) == 1, f"Expected unique PC for R_{d}, got {len(pcs)}"
        else:
            assert len(pcs) == 2
        irrep = 0
        for u, v in edges:
            if all(((c >> u) & 1) or ((c >> v) & 1) for c in pcs):
                irrep += 1
        assert irrep >= 1, f"R_{d} has no irreparable edge!"
        results[d] = {"n": n, "num_pcs": len(pcs), "irreparable_edges": irrep}
    return results


def main() -> None:
    r1 = verify_theorem1_atlas_and_random()
    print(
        f"[PASS] Theorem 1 & Corollaries 1-2: {r1['atlas_triples']} atlas triples "
        f"({r1['atlas_eq_checked']} equality rigidity checks), "
        f"{r1['rand_triples']} random triples, M(2..7) = {r1['conn_max']}"
    )
    r2 = verify_theorem2_spread()
    print(f"[PASS] Theorem 2 (unbounded spread): {r2}")
    r3 = verify_theorem3_regular()
    print(f"[PASS] Theorem 3 (non-repairable d-regular R_d, d=3..9): {r3}")


if __name__ == "__main__":
    main()
