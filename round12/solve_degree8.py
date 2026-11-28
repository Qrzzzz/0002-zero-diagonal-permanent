"""Numerical Douglas–Rachford solve for the order-eight Gram system."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.linalg import cho_factor, cho_solve, eigh
from threadpoolctl import threadpool_limits

from build_degree8 import COUNTS, G


def signed_magnitude_to_float(low, high):
    negative = high < 0
    high_bits = high.view(np.uint64)
    mag_low = np.where(negative, ~low + np.uint64(1), low)
    mag_high = np.where(negative, ~high_bits + (low == 0), high_bits)
    mag = mag_high.astype(np.float64) * 2.0**64 + mag_low.astype(np.float64)
    return np.where(negative, -mag, mag)


def system(cache, radius_squared, margin, inner_squared=None):
    description = json.loads((cache / "basis.json").read_text(encoding="utf-8"))
    limit = description["params"]["limit"]
    available = tuple(min(c, limit) for c in COUNTS)
    q = np.load(cache / "targets.npy")
    exact = description["params"].get("exact", False)
    if exact:
        samples = np.load(cache / "sample_int.npy")
        norm2 = np.sum(samples**2, axis=(1, 2))
        norm = np.sqrt(norm2)
        powers = [np.ones_like(norm), norm]
        for d in range(2, 9):
            powers.append(powers[-1] * norm)
    degrees_by_parity = ((2, 4, 6, 8), (3, 5, 7))
    constraints = [{}, {}]
    for parity, degrees in enumerate(degrees_by_parity):
        off = 0
        for d in degrees:
            constraints[parity][d] = slice(off, off + available[d])
            off += available[d]

    counts = [0, 0]
    variables = []
    for b, (_, _, deg, _) in enumerate(description["blocks"]):
        deg = np.array(deg)
        for local in ((0, 1, 2) if inner_squared is not None else (0, 1)):
            size = len(deg) if local == 0 else int(np.count_nonzero(deg <= 3))
            if not size:
                continue
            ui, uj = np.triu_indices(size)
            weights = deg[ui] + deg[uj]
            idx = np.empty(len(ui), dtype=np.int32)
            for parity in (0, 1):
                mask = weights % 2 == parity
                m = int(np.count_nonzero(mask))
                idx[mask] = np.arange(counts[parity], counts[parity] + m)
                counts[parity] += m
            variables.append((b, local, size, ui, uj, weights, idx))
    arrays = [np.zeros((sum(available[d] for d in ds), counts[p])) for p, ds in enumerate(degrees_by_parity)]
    rhs = [np.concatenate([q[:available[d], d - 2] - (margin if d == 2 else 0) for d in ds])
           for ds in degrees_by_parity]
    scales = []
    b_current = -1
    for b, local, size, ui, uj, weights, idx in variables:
        if b != b_current:
            b_current = b
            with np.load(cache / f"block{b:02d}.npz") as data:
                offsets, row, col, lengths, deg_sums = (data[x] for x in ("offsets", "ui", "uj", "count", "sums"))
                if exact:
                    gram = signed_magnitude_to_float(data["low"], data["high"])
                    for offset, length, degree in zip(offsets, lengths, deg_sums, strict=True):
                        gram[offset:offset + length] /= powers[degree][:length]
                else:
                    gram = data["gram"]
            base = np.array([np.sqrt(np.mean(gram[a:a + min(l, 96)]) / G)
                             for a, l in zip(offsets[row == col], lengths[row == col], strict=True)])
            if not np.all(base > 0):
                raise ValueError(f"zero-norm projected feature in block {b}")
            full = np.zeros((len(base), len(base)), dtype=np.int32)
            full[row, col] = np.arange(len(row))
        scales.append(base[:size])
        for i, j, d, c in zip(ui, uj, weights, idx, strict=True):
            group = int(d % 2)
            start = offsets[full[i, j]]
            factor = (1 if i == j else 2 * (1 / np.sqrt(2.0))) / (G * base[i] * base[j])
            arr = arrays[group]
            direct = (1, radius_squared, -inner_squared if inner_squared is not None else 0)[local]
            arr[constraints[group][d], c] = gram[start:start + available[d]] * factor * direct
            if local:
                shift = -1 if local == 1 else 1
                arr[constraints[group][d + 2], c] = gram[start:start + available[d + 2]] * factor * shift
    row_scales = []
    for a, b in zip(arrays, rhs, strict=True):
        rnorm = np.linalg.norm(a, axis=1)
        a /= rnorm[:, None]
        b /= rnorm
        row_scales.append(rnorm)
    return variables, arrays, rhs, scales, row_scales


def localizer_columns(cache, row_scales, mode):
    if not mode:
        return [np.empty((len(r), 0)) for r in row_scales], [], np.empty(0)
    raw = np.load(cache / "sample_int.npy").astype(np.float64)
    E = raw / np.linalg.norm(raw.reshape(-1, 64), axis=1)[:, None, None]
    powers = {d: np.sum(E**d, axis=(1, 2)) for d in range(2, 9)}
    row_mass = np.sum(E**2, axis=2)
    col_mass = np.sum(E**2, axis=1)
    half = {d: (np.sum(row_mass**d, axis=1) + np.sum(col_mass**d, axis=1)) / 2
            for d in range(1, 5)}
    order = ((2, 4, 6, 8), (3, 5, 7))
    available = [min(d, len(E)) for d in COUNTS]
    specs = []
    columns = []

    def add(name, k, m, polynomials):
        specs.append((name, k, m))
        columns.append([np.concatenate([
            polynomials[d][:available[d]] if d in polynomials else np.zeros(available[d])
            for d in ds
        ]) for ds in order])

    for k in range(1, 4):
        for m in range(4-k):
            d = 2*k + 2*m
            if mode in ("entry", "all"):
                add("entry", k, m, {d: powers[2*k]/7, d+1: powers[2*k+1]})
                add("two-sided", k, m, {
                    d: powers[2*k]/21, d+1: (1/3 - 1/7)*powers[2*k+1], d+2: -powers[2*k+2],
                })
            if mode in ("norm", "all"):
                add("norm", k, m, {d: half[k]/9, d+2: -half[k+1]})
    mats = [np.stack([c[p] for c in columns], axis=1) / row_scales[p][:, None] for p in range(2)]
    scale = np.sqrt(sum(np.sum(m**2, axis=0) for m in mats))
    return [m / scale for m in mats], specs, scale


def solve(a):
    start = perf_counter()
    variables, arrays, rhs, scales, rs = system(a.cache, a.radius_squared, a.margin, a.inner_squared)
    loc, specs, loc_scale = localizer_columns(a.cache, rs, a.localizers)
    nl = len(specs)
    if nl:
        print(f"Using {nl} nonnegative scalar localizer multipliers", flush=True)
    print(f"Equation shapes {[A.shape for A in arrays]}; assembled in {perf_counter()-start:.1f}s", flush=True)
    with threadpool_limits(limits=a.factor_threads, user_api="blas"):
        factors = []
        for A in arrays:
            mat = A @ A.T
            try:
                factors.append(cho_factor(mat, check_finite=False))
            except np.linalg.LinAlgError:
                raise RuntimeError("affine system Cholesky failed: use rank-revealing preprocessing") from None
            print(f"Factored {len(A)} rows at {perf_counter()-start:.1f}s", flush=True)
    sizes = [A.shape[1] for A in arrays]
    split, n_gram = sizes[0], sum(sizes)
    if nl:
        inv_B = [cho_solve(L, B, check_finite=False) for L,B in zip(factors,loc,strict=True)]
        small = cho_factor(np.eye(nl) + sum(B.T @ U for B,U in zip(loc,inv_B,strict=True)),
                           check_finite=False)

    def affine(x):
        pieces = (x[:split], x[split:n_gram])
        y = x[n_gram:]
        residuals = [A @ data + B @ y - target
                     for A,B,data,target in zip(arrays,loc,pieces,rhs,strict=True)]
        ls = [cho_solve(L, v, check_finite=False) for L,v in zip(factors,residuals,strict=True)]
        if nl:
            pivot = cho_solve(small, sum(B.T @ v for B,v in zip(loc,ls,strict=True)),
                              check_finite=False)
            ls = [v - U @ pivot for v,U in zip(ls,inv_B,strict=True)]
        return np.concatenate([
            *(data - A.T @ l for A,data,l in zip(arrays,pieces,ls,strict=True)),
            y - sum(B.T @ l for B,l in zip(loc,ls,strict=True)),
        ])

    transform = []
    for _, _, size, i, j, weights, idx in variables:
        maps = idx + split * (weights % 2)
        off = np.where(i == j, 1.0, 1 / np.sqrt(2.0))
        transform.append((size, i, j, maps, off))

    def project(x, output=True):
        out = np.empty_like(x) if output else None
        smallest = np.inf
        for size, i, j, indices, off in transform:
            mat = np.empty((size, size))
            mat[i, j] = mat[j, i] = x[indices] * off
            if output:
                eigen, vec = eigh(mat, check_finite=False)
                m = (vec * np.maximum(eigen, a.floor)) @ vec.T
                out[indices] = m[i, j] / off
            else:
                eigen = eigh(mat, eigvals_only=True, subset_by_index=(0, 0), check_finite=False)
            smallest = min(smallest, float(eigen[0]))
        if nl:
            smallest = min(smallest, float(np.min(x[n_gram:])))
            if output:
                out[n_gram:] = np.maximum(x[n_gram:], a.floor)
        return out, smallest

    def residual(x):
        return max(float(np.max(np.abs(A @ data + B @ x[n_gram:] - t))) for A, B, data, t in
                   zip(arrays, loc, (x[:split], x[split:n_gram]), rhs, strict=True))

    initial = np.zeros(n_gram + nl)
    if a.warm:
        old = np.load(a.warm)
        old_ids = [tuple(v) for v in old["block_ids"]] if "block_ids" in old else [
            (b,kind) for b,kind,*_ in variables if kind<2
        ]
        for k, ((size,i,j,indices,off),sc) in enumerate(zip(transform,scales,strict=True)):
            ident = variables[k][:2]
            if ident not in old_ids:
                continue
            old_k = old_ids.index(ident)
            dims = len(old[f"scale{old_k:02d}"])
            active = j < dims
            weights = old[f"upper{old_k:02d}"]
            initial[indices[active]] = weights * sc[i[active]]*sc[j[active]] / off[active]
        if nl and "localizer_weights" in old:
            for spec, w in zip(old["localizer_specs"],old["localizer_weights"],strict=True):
                key = (spec[0],int(spec[1]),int(spec[2]))
                if key in specs:
                    j=specs.index(key)
                    initial[n_gram+j] = w*loc_scale[j]
    with threadpool_limits(limits=a.iteration_threads, user_api="blas"):
        z = affine(initial)
        best = -np.inf
        for iteration in range(1, a.iterations + 1):
            x, _ = project(z)
            y = affine(2*x - z)
            z += 1.5 * (y - x)
            if iteration % 25 == 0 or iteration == a.iterations:
                _, value = project(y, output=False)
                if value > best:
                    best = value
                    vals = {}
                    for k, ((size, i, j, indices, off), scale) in enumerate(zip(transform, scales, strict=True)):
                        vals[f"scale{k:02d}"] = scale
                        vals[f"upper{k:02d}"] = y[indices] * off / (scale[i] * scale[j])
                    vals["block_ids"] = np.array([v[:2] for v in variables])
                    vals["inner_squared"] = -1.0 if a.inner_squared is None else a.inner_squared
                    vals["localizer_specs"] = np.asarray(specs, dtype=str)
                    vals["localizer_weights"] = y[n_gram:] / loc_scale
                    np.savez(a.output, **vals, min_eigenvalue=value, iterations=iteration,
                             radius_squared=a.radius_squared, margin=a.margin,
                             residual=residual(y))
                print(f"Step {iteration}: min eigenvalue {value:+.4e}, best {best:+.4e}, "
                      f"residual {residual(y):.2e}, {perf_counter()-start:.1f}s", flush=True)
                if best >= a.floor / 2 and residual(y) < 1e-10 and iteration >= 100:
                    break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--radius-squared", type=float, default=0.59)
    p.add_argument("--inner-squared", type=float)
    p.add_argument("--margin", type=float, default=1e-6)
    p.add_argument("--floor", type=float, default=1e-7)
    p.add_argument("--localizers", choices=("entry", "norm", "all"))
    p.add_argument("--iterations", type=int, default=5000)
    p.add_argument("--warm", type=Path)
    p.add_argument("--factor-threads", type=int, default=12)
    p.add_argument("--iteration-threads", type=int, default=4)
    solve(p.parse_args())
