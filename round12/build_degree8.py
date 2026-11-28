"""Construct and solve the order-eight ball SOS feasibility system."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as C
import gzip
from itertools import permutations, product
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.linalg import qr
from scipy.sparse import coo_matrix


ROOT = Path(__file__).resolve().parent.parent
COUNTS = (0, 0, 2, 4, 19, 60, 301, 1325, 6612)
G = 40320
OFF = np.array([(i, j) for i in range(8) for j in range(8) if i != j], dtype=np.int32)


def integer_points(rng, n):
    raw = rng.normal(size=(n, 8, 8))
    diag = np.arange(8)
    raw[:, diag, diag] = 0
    rows = raw.sum(axis=2)
    cols = raw.sum(axis=1)
    total = rows.sum(axis=1)
    row_bias = (49 * rows + 7 * cols - total[:, None]) / 336
    col_bias = (rows + 7 * cols - total[:, None]) / 48
    a = np.rint(96 * (raw - row_bias[:, :, None] - col_bias[:, None, :])).astype(np.int64)
    a[:, diag, diag] = 0
    rows = -a.sum(axis=2)
    cols = -a.sum(axis=1)
    a[:, 1, 0] += cols[:, 0]
    a[:, 1, 2] += rows[:, 1] - cols[:, 0]
    a[:, 2:, 1] += rows[:, 2:]
    a[:, 0, 1:] -= a[:, :, 1:].sum(axis=1)
    assert not a.sum(axis=1).any() and not a.sum(axis=2).any()
    return a


def pointers(*arrays):
    return [C.c_void_p(a.ctypes.data) for a in arrays]


class Evaluator:
    def __init__(self, library):
        self.lib = C.CDLL(str(library.resolve()))
        perms = np.array(list(permutations(range(8))), dtype=np.int32)
        self.perms = perms.astype(np.uint8)
        self.perms32 = perms
        self.codes = np.array([8**i for i in range(7, -1, -1)], dtype=np.int32)
        self.index = np.full(8**8, -1, dtype=np.int32)
        self.index[perms @ self.codes] = np.arange(G)
        self.symmetrizers = {}
        self.kernels = {}
        self.lib.eval_Q_homog_n8.argtypes = [C.c_int, C.c_void_p, C.c_void_p]
        p, i = C.c_void_p, C.c_int
        self.lib.eval_candidates_at_id_n8_deg8.argtypes = [
            i, p, p, p, p, i, p, p, i, i, i, i, p, p,
        ]
        self.lib.eval_gram_subset.argtypes = [
            i, i, p, p, p, p, i, p, p, i, i, i, p, p, i, p, p, p, p, p,
        ]
        if hasattr(self.lib, "eval_gram_contracted"):
            self.lib.eval_gram_contracted.argtypes = [
                i, i, p, p, p, p, i, i, i, p, p, i, p, p, p, p, p, p, p, p, p, p,
            ]
            self.lib.eval_gram_contracted.restype = None
        if hasattr(self.lib, "eval_gram_exact_subset"):
            self.lib.eval_gram_exact_subset.argtypes = self.lib.eval_gram_subset.argtypes + [p]
            self.lib.eval_gram_exact_subset.restype = None
        self.lib.eval_Q_homog_n8.restype = None
        self.lib.eval_candidates_at_id_n8_deg8.restype = None
        self.lib.eval_gram_subset.restype = None

    def factors(self, shape):
        shape = tuple(shape)
        if shape in self.symmetrizers:
            return self.symmetrizers[shape]
        rows = []
        pos = 0
        for length in shape:
            rows.append(list(range(pos, pos + length)))
            pos += length
        cols = [[row[j] for row in rows if len(row) > j] for j in range(shape[0])]

        def subgroup(parts, alternating):
            out, signs = [], []
            for choice in product(*[permutations(part) for part in parts]):
                perm = np.arange(8, dtype=np.int32)
                inversions = 0
                for src, dst in zip(parts, choice, strict=True):
                    perm[src] = dst
                    if alternating:
                        inversions += sum(x > y for i, x in enumerate(dst) for y in dst[i + 1:])
                out.append(perm)
                signs.append((-1)**(inversions % 2))
            return np.array(out), np.array(signs, dtype=np.int8)

        inner, outer = subgroup(rows, False), subgroup(cols, True)
        if len(inner[0]) < len(outer[0]):
            inner, outer = outer, inner
        cosets = np.full(G, 65535, dtype=np.uint16)
        sign = np.empty(G, dtype=np.int8)
        ncosets = 0
        for i, g in enumerate(self.perms32):
            if cosets[i] != 65535:
                continue
            idx = self.index[g[inner[0]] @ self.codes]
            cosets[idx] = ncosets
            sign[idx] = inner[1]
            ncosets += 1
        composition = np.array(
            [self.index[self.perms32[:, h] @ self.codes] for h in outer[0]], dtype=np.uint16,
        )
        result = (outer[0], outer[1], composition, cosets, sign, ncosets)
        self.symmetrizers[shape] = result
        return result

    def kernel(self, shape):
        shape = tuple(shape)
        if shape not in self.kernels:
            outer, signs, composition, cosets, cs, nc = self.factors(shape)
            target = cosets[composition]
            entries = (signs[:, None] * cs[composition]).astype(np.int64)
            rows = np.tile(np.arange(G, dtype=np.int32), len(outer))
            M = coo_matrix((entries.ravel(), (rows, target.ravel())), shape=(G, nc)).tocsr()
            K = (M.T @ M).tocsr()
            K.eliminate_zeros()
            self.kernels[shape] = (np.ascontiguousarray(K.indptr, dtype=np.int32),
                                   np.ascontiguousarray(K.indices, dtype=np.int32), K.data)
        return self.kernels[shape]

    def candidates(self, points, shape, tsign, candidates, degree):
        outer, os, _, coset, cs, nc = self.factors(shape)
        idx = np.ascontiguousarray(self.index[outer @ self.codes], dtype=np.int32)
        sign = os.astype(np.int32)
        values = np.empty((len(candidates), len(points)), dtype=np.float64)
        self.lib.eval_candidates_at_id_n8_deg8(
            len(points), *pointers(points, self.perms, idx, sign), len(outer),
            *pointers(coset, cs), nc, tsign, len(candidates), degree,
            *pointers(candidates, values),
        )
        return values

    def grams(self, pool, threads, points, block, limits, exact=False):
        shape, tsign, degrees, edges = block
        outer, os, composition, coset, cs, nc = self.factors(shape)
        dim = len(degrees)
        ui, uj = (x.astype(np.int32) for x in np.triu_indices(dim))
        sums = degrees[ui] + degrees[uj]
        count = np.array([max(limits[d], limits[d + 2] if degrees[j] <= 3 else 0)
                          for d, j in zip(sums, uj, strict=True)], dtype=np.int32)
        offsets = np.cumsum(np.r_[0, count[:-1]], dtype=np.int32)
        if exact:
            low = np.empty(int(count.sum()), dtype=np.uint64)
            high = np.empty_like(low, dtype=np.int64)
            targets = (low, high)
            function = self.lib.eval_gram_exact_subset
        else:
            out = np.empty(int(count.sum()), dtype=np.float64)
            targets = (out,)
            function = self.lib.eval_gram_subset

        contracted = hasattr(self.lib, "eval_gram_contracted")
        if contracted:
            kernel = self.kernel(shape)

        def evaluate(bounds):
            begin, end = bounds
            if contracted:
                outputs = (None, *pointers(*targets)) if exact else (*pointers(*targets), None, None)
                self.lib.eval_gram_contracted(
                    begin, end, *pointers(points, self.perms, coset, cs), nc,
                    tsign, dim, *pointers(degrees, edges), len(ui),
                    *pointers(ui, uj, count, offsets, *kernel), *outputs,
                )
                return
            function(
                begin, end, *pointers(points, self.perms, composition, os), len(outer),
                *pointers(coset, cs), nc, tsign, dim, *pointers(degrees, edges),
                len(ui), *pointers(ui, uj, count, offsets, *targets),
            )

        npoints = int(count.max())
        step = max(1, min(128, (npoints + 4 * threads - 1) // (4 * threads)))
        list(pool.map(evaluate, [(a, min(a + step, npoints)) for a in range(0, npoints, step)]))
        return ui, uj, sums, count, offsets, targets


def edge_patterns(d):
    """Restricted-growth labels on 2d positions include every monomial orbit."""
    def visit(labels, largest):
        if len(labels) == 2 * d:
            yield tuple(sorted(zip(labels[::2], labels[1::2], strict=True)))
            return
        for label in range(largest + 2):
            if len(labels) % 2 and label == labels[-1]:
                continue
            yield from visit([*labels, label], max(largest, label))
    return np.array(sorted(set(visit([], -1))), dtype=np.int32)


def select_blocks(ev, selection, rng, cap):
    rep = json.loads((ROOT / "round9/data/s8_z2_rep_theory.json").read_text(encoding="utf-8"))
    patterns = {d: edge_patterns(d) for d in (2, 3, 4)}
    # Candidates are selected by pivoted QR on exact-tangent sample directions.
    for ir in rep["irreps"]:
        shape, tsign = ir["lambda"], ir["tau_sign"]
        degrees, edges = [], []
        for d in range(1, 5):
            num = min(ir[f"m{d}"], cap) if d == 4 else ir[f"m{d}"]
            if not num:
                continue
            if d == 1:
                cand = OFF
            else:
                choices = rng.integers(len(OFF), size=(max(350, 15 * num), d))
                ordinary = OFF[choices]
                variants = np.array([rng.permutation(8)[pat] for pat in patterns[d]])
                cand = np.ascontiguousarray(np.concatenate((ordinary, variants)).reshape(-1, 2 * d),
                                            dtype=np.int32)
            vals = ev.candidates(selection, shape, tsign, cand, d)
            _, R, piv = qr(vals.T, pivoting=True, mode="economic")
            if abs(R[num - 1, num - 1]) <= 1e-8 * abs(R[0, 0]):
                raise ValueError(f"basis selection rank failure: {shape} {tsign} d{d}")
            for e in cand[piv[:num]]:
                degrees.append(d)
                edges.append([*e, *([0] * (8 - len(e)))])
        if edges:
            yield shape, tsign, np.array(degrees, dtype=np.int32), np.array(edges, dtype=np.int32)


def extend_blocks(ev, selection, rng, cap, blocks):
    rep = json.loads((ROOT/"round9/data/s8_z2_rep_theory.json").read_text(encoding="utf-8"))
    sizes = {(tuple(r["lambda"]),r["tau_sign"]):r["m4"] for r in rep["irreps"]}
    templates = edge_patterns(4)
    for shape, sign, degrees, edges in blocks:
        num = min(sizes[tuple(shape),sign],cap) - int(np.count_nonzero(degrees==4))
        if num <= 0:
            yield shape,sign,degrees,edges
            continue
        matching = []
        while len(matching)<500:
            i,j = rng.permutation(8)[:4],rng.permutation(8)[:4]
            if np.all(i!=j):
                matching.append(np.column_stack((i,j)).ravel())
        variations = [rng.permutation(8)[t].ravel() for t in templates]
        cands = np.asarray(matching+variations,dtype=np.int32)
        old = np.ascontiguousarray(edges[degrees==4])
        values = ev.candidates(selection,shape,sign,old,4).T
        Q,_=qr(values,mode="economic")
        V=ev.candidates(selection,shape,sign,cands,4).T
        V-=Q@(Q.T@V)
        _,R,piv=qr(V,pivoting=True,mode="economic")
        assert abs(R[num-1,num-1]) > 1e-9*abs(R[0,0]), (shape,sign)
        yield shape,sign,np.r_[degrees,np.full(num,4,dtype=np.int32)],np.vstack((edges,cands[piv[:num]]))


def build(ev, cache, seed, cap, threads, limit, reuse, exact_mode, extend, node_seed):
    cache.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    limits = tuple(min(c, limit) for c in COUNTS)
    node_seed = seed + 1 if node_seed is None else node_seed
    exact = integer_points(np.random.default_rng(node_seed), max(limits))
    points = np.ascontiguousarray(exact / np.linalg.norm(exact.reshape(-1, 64), axis=1)[:, None, None])
    basis = integer_points(rng, 90)
    selection = np.ascontiguousarray(basis / np.linalg.norm(basis.reshape(-1, 64), axis=1)[:, None, None])
    metadata = cache / "basis.json"
    params = {"seed": seed, "node_seed": node_seed, "cap": cap, "limit": limit, "exact": exact_mode}
    if metadata.exists():
        stored = json.loads(metadata.read_text(encoding="utf-8"))
        if {**{"exact": False, "node_seed": seed+1}, **stored["params"]} != params:
            raise ValueError("cache parameters differ")
        blocks = [(a, b, np.array(c, dtype=np.int32), np.array(d, dtype=np.int32))
                  for a, b, c, d in stored["blocks"]]
    else:
        if reuse is None:
            blocks = list(select_blocks(ev, selection, rng, cap))
        else:
            if reuse.suffix == ".gz":
                with gzip.open(reuse, "rt", encoding="utf-8") as file:
                    previous = json.load(file)["layout"]
            else:
                previous = json.loads(reuse.read_text(encoding="utf-8"))
            assert previous["params"]["seed"] == seed
            assert extend or previous["params"]["cap"] == cap
            blocks = [(a, b, np.array(c, dtype=np.int32), np.array(d, dtype=np.int32))
                      for a, b, c, d in previous["blocks"]]
            if extend:
                blocks = list(extend_blocks(ev,selection,rng,cap,blocks))
        stored = {"params": params, "blocks": [[a,b,c.tolist(),d.tolist()] for a,b,c,d in blocks]}
        metadata.write_text(json.dumps(stored), encoding="utf-8")
        np.save(cache / "sample_int.npy", exact)
    print(f"Basis ready: {len(blocks)} blocks, {len(points)} points", flush=True)
    q = np.empty((len(points), 7), dtype=np.float64)
    ev.lib.eval_Q_homog_n8(len(points), *pointers(points, q))
    np.save(cache / "targets.npy", q)
    if exact_mode:
        assert int(np.abs(exact).max()) <= 512
        points = np.ascontiguousarray(exact, dtype=np.float64)
    start = perf_counter()
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for b, block in enumerate(blocks):
            file = cache / f"block{b:02d}.npz"
            if file.exists():
                continue
            ui, uj, sums, count, offsets, out = ev.grams(pool, threads, points, block, limits, exact_mode)
            temp = file.with_suffix(".part.npz")
            values = dict(zip(("low", "high") if exact_mode else ("gram",), out, strict=True))
            np.savez(temp, ui=ui, uj=uj, sums=sums, count=count, offsets=offsets, **values)
            temp.replace(file)
            print(f"Gram {b + 1}/{len(blocks)} {block[0]} sign={block[1]:+d}, "
                  f"features={len(block[2])}, {perf_counter() - start:.1f}s", flush=True)
    return blocks


def run():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--cap", type=int, default=24)
    p.add_argument("--threads", type=int, default=12)
    p.add_argument("--limit", type=int, default=6612)
    p.add_argument("--seed", type=int, default=2026112912)
    p.add_argument("--basis", type=Path)
    p.add_argument("--exact", action="store_true")
    p.add_argument("--extend", action="store_true")
    p.add_argument("--node-seed", type=int)
    a = p.parse_args()
    build(Evaluator(a.lib), a.cache, a.seed, a.cap, a.threads, a.limit, a.basis, a.exact, a.extend, a.node_seed)


if __name__ == "__main__":
    run()
