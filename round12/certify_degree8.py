"""Certify an order-eight Gram candidate by exact residuals and a checked right inverse."""
import argparse
import ctypes as C
from fractions import Fraction as F
from itertools import permutations
import gzip
import json
import math
from pathlib import Path
import sys
from time import perf_counter

from flint import fmpz_mat
import numpy as np
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from threadpoolctl import threadpool_limits

from build_degree8 import COUNTS, G, ROOT, pointers
from solve_degree8 import system


DEN = 2**96
MASK = 2**64 - 1
PARITY = ((2, 4, 6, 8), (3, 5, 7))
QOFF = F(float(1 / np.sqrt(2.0)))
ERROR = F(1, 2**34)
TINY = F(1,2**800)


def up(x):
    return F(float(x)) * (1 + ERROR) + TINY


def pair_bits(values):
    assert max(map(abs, values), default=0) < 2**127
    return np.array([v & MASK for v in values], dtype=np.uint64), np.array(
        [v >> 64 for v in values], dtype=np.int64)


def signed256(words):
    return [sum(int(v) << (64*j) for j,v in enumerate(row[:3]))
            + (int(row[3]) if row[3] < 2**63 else int(row[3])-2**64)*2**192 for row in words]


def exact_q(points, library):
    lib = C.CDLL(str(library.resolve()))
    lib.eval_Q_homog_n8_int128.argtypes = [C.c_int, C.c_void_p, C.c_void_p, C.c_void_p]
    lib.eval_Q_homog_n8_int128.restype = None
    lo = np.zeros((len(points), 7), dtype=np.uint64)
    hi = np.zeros(lo.shape, dtype=np.int64)
    lib.eval_Q_homog_n8_int128(len(points), *pointers(points,lo,hi))
    values = [[(int(h) << 64) + int(l) for h,l in zip(hr,lr,strict=True)]
              for hr,lr in zip(hi,lo,strict=True)]
    # Cross-check the exact Gray-code Ryser coefficient evaluator via the
    # direct permutation formula at eight distinct real interpolation nodes.
    derangements = [p for p in permutations(range(8)) if all(i!=p[i] for i in range(8))]
    for a in (0, len(points)//2, len(points)-1):
        terms = [[int(points[a,i,p[i]]) for i in range(8)] for p in derangements]
        for x in (-4,-3,-2,-1,1,2,3,4):
            direct = sum(math.prod(1+x*e for e in row) for row in terms)
            assert direct == len(derangements) + sum(v*x**d for d,v in enumerate(values[a],2))
    return values


def exact_localizer(spec, raw, norm2, d):
    name, k, m = spec
    order = 2*k+2*m
    if d < order or d > order+2:
        return 0
    n2 = int(norm2)
    if name == "norm":
        if d == order+1:
            return 0
        p = k + (d-order)//2
        mass = (sum(int(x)**p for x in (raw**2).sum(axis=0))
                + sum(int(x)**p for x in (raw**2).sum(axis=1)))
        return F(mass*n2**m, 18) if d == order else -F(mass*n2**m, 2)
    power = sum(int(e)**(2*k+d-order) for e in raw.ravel()) * n2**m
    if name == "entry":
        return F(power, 7) if d == order else (F(power) if d == order+1 else 0)
    assert name == "two-sided"
    return (F(power, 21), F(4*power, 21), -F(power))[d-order]


def exact_residual(cache, points, q, norm2, variables, nums, local, radius, inner, margin, lib):
    den = math.lcm(radius.denominator, 1 if inner is None else inner.denominator)
    outer_num = int(radius * den)
    inner_num = 0 if inner is None else int(inner * den)
    blocks = {}
    for desc, values in zip(variables,nums,strict=True):
        b, kind = desc[:2]
        blocks.setdefault(b,{})[kind] = values
    assert sum(len(pair[0]) for pair in blocks.values()) < 2**16
    start = np.cumsum([0,*COUNTS[:-1]], dtype=np.int32)
    limits = np.asarray(COUNTS,dtype=np.int32)
    sums0 = np.zeros((sum(COUNTS),4),dtype=np.uint64)
    sums1 = np.zeros_like(sums0)
    for b, pair in blocks.items():
        with np.load(cache/f"block{b:02d}.npz") as D:
            low, high, offsets, degree, i, j = [D[k] for k in ("low","high","offsets","sums","ui","uj")]
        outer = iter(pair.get(1,[]))
        inner_values = iter(pair.get(2,[]))
        sizes = {k:(math.isqrt(8*len(v)+1)-1)//2 for k,v in pair.items()}
        u0, u1 = [], []
        for x,jj,ii,d in zip(pair[0], j, i, degree, strict=True):
            y = next(outer) if jj < sizes.get(1,0) else 0
            z = next(inner_values) if jj < sizes.get(2,0) else 0
            weight = 1 if ii == jj else 2
            u0.append(weight*(den*x+outer_num*y-inner_num*z))
            u1.append(weight*den*(z-y))
        max_bits = int(np.max(np.abs(high))).bit_length() + 65
        assert max_bits + max(map(abs,u0+u1),default=0).bit_length() + 16 < 255
        x0lo,x0hi = pair_bits(u0)
        x1lo,x1hi = pair_bits(u1)
        lib.accumulate_residual_block(len(i), *pointers(offsets,degree,limits,start,low,high,
                                          x0lo,x0hi,x1lo,x1hi,sums0,sums1))
    s0,s1 = signed256(sums0),signed256(sums1)
    residual = [{},{}]
    for d in range(2,9):
        vals = []
        for a in range(COUNTS[d]):
            i = int(start[d])+a
            rhs = F(q[a][d-2],7**(8-d))
            n2 = int(norm2[a])
            if d == 2:
                rhs -= margin*n2
            lhs = F(s0[i]+s1[i]*n2,G*DEN*den)
            lhs += sum(w*exact_localizer(spec,points[a],n2,d) for spec,w in local)
            vals.append(rhs-lhs)
        residual[d%2][d] = vals
    return residual


def scaled_residual(r, norm2, row_scales):
    finite = []
    norm = np.sqrt(norm2)
    powers = [np.ones_like(norm),norm]
    for d in range(2,9):
        powers.append(powers[-1]*norm)
    for p, ds in enumerate(PARITY):
        val = np.concatenate([np.array(list(map(float,r[p][d]))) / powers[d][:COUNTS[d]]
                              for d in ds])
        finite.append(val / row_scales[p])
    return finite


def check_binary_range(array):
    """Bound operand exponents so products and cancellations stay normal."""
    for chunk in np.array_split(array, max(1,len(array)//256)):
        magnitudes = np.abs(chunk)
        assert np.max(magnitudes) < 2.0**150
        assert np.min(magnitudes, where=magnitudes!=0, initial=np.inf) >= 2.0**-400


def certify_inverse(A):
    """Checked right inverse for an entrywise relative enclosure of A."""
    m,n = A.shape
    assert max(m,n) <= 60000
    factor = cho_factor(A @ A.T,check_finite=False)
    inv = cho_solve(factor,np.eye(m),check_finite=False)
    W = A.T @ inv
    del inv
    check_binary_range(A)
    check_binary_range(W)
    norma = up(np.max(np.sum(np.abs(A),axis=1)))
    normw = up(np.max(np.sum(np.abs(W),axis=1)))
    result = 0.0
    for first in range(0,m,256):
        last = min(first+256,m)
        err = A[first:last] @ W
        err[np.arange(last-first),np.arange(first,last)] -= 1
        result = max(result,float(np.max(np.sum(np.abs(err),axis=1))))
    rho = up(result) + ERROR*norma*normw + TINY
    print(f"Rank check {m}x{n}: rho <= {float(rho):.6e}, ||W||_inf <= {float(normw):.3e}",flush=True)
    if rho >= 1:
        raise ValueError("uncertified right inverse")
    return W,rho,normw


def gram_lower(variables, nums, scales, required):
    for desc, values, sc in zip(variables,nums,scales,strict=True):
        _, _, size, row, col, *_ = desc
        scaled = [F(v,DEN)*F(float(sc[i]))*F(float(sc[j]))-(required if i==j else 0)
                  for v,i,j in zip(values,row,col,strict=True)]
        D = max(v.denominator for v in scaled)
        assert all(D%v.denominator==0 for v in scaled)
        floats = np.empty((size,size))
        floats[row,col] = floats[col,row] = [float(v) for v in scaled]
        try:
            L = np.linalg.cholesky(floats)
        except np.linalg.LinAlgError:
            return False
        W = solve_triangular(L,np.eye(size),lower=True)
        M = [0]*(size*size)
        for value,i,j in zip(scaled,row,col,strict=True):
            M[i*size+j] = M[j*size+i] = value.numerator*(D//value.denominator)
        proposed = [int(round(float(x)*2**32)) for x in W.ravel()]
        assert all(proposed[i*size+j]==0 for i in range(size) for j in range(i+1,size))
        if any(proposed[i*size+i]==0 for i in range(size)):
            return False
        B = fmpz_mat(size,size,proposed)
        exact = B*fmpz_mat(size,size,M)*B.transpose()
        if any(exact[i,i] <= sum(abs(exact[i,j]) for j in range(size) if i != j)
               for i in range(size)):
            return False
    return True


def check_local_domain(radius, local):
    sys.path.insert(0,str(ROOT/"round9/verification"))
    from verify_r8_1_strict_interval import exact_k1_iv, iv
    assert radius > F(586214,10**6)
    if local:
        col_upper = exact_k1_iv(8)[2].b
        assert col_upper < iv.mpf(1)/9
        assert F(6,7)*F(1,9) < F(1,3)**2
        assert all(w >= 0 for _,w in local)


def check_dimensions():
    sys.path.insert(0,str(ROOT/"round9/verification"))
    from verify_n8_deg6_cert_pure_python import verify_molien_dims_n8
    assert list(COUNTS[1:]) == verify_molien_dims_n8()


def certify(args):
    t = perf_counter()
    check_dimensions()
    meta = json.loads((args.cache/"basis.json").read_text(encoding="utf-8"))
    assert meta["params"]["exact"] and meta["params"]["limit"] == COUNTS[-1]
    points = np.load(args.cache/"sample_int.npy")
    assert points.dtype == np.int64 and points.shape == (COUNTS[-1],8,8)
    assert np.max(np.abs(points)) <= 512 and not points.sum(axis=1).any() and not points.sum(axis=2).any()
    assert not np.diagonal(points,axis1=1,axis2=2).any()
    norm2 = np.sum(points**2,axis=(1,2))
    assert np.all(norm2>0)

    if args.rank_only:
        _, A, *_ = system(args.cache,0.59,1e-6)
        with threadpool_limits(limits=args.threads,user_api="blas"):
            for matrix in A:
                certify_inverse(matrix)
        print("CERTIFIED: entire invariant coefficient evaluation map is surjective at R^2=59/100",
              flush=True)
        return
    if args.certificate:
        with gzip.open(args.certificate,"rt",encoding="utf-8") as file:
            recorded = json.load(file)
        assert recorded["layout"]["blocks"] == meta["blocks"]
        assert int(recorded["denominator"]) == DEN
        radius = F(recorded["radius_squared"])
        margin = F(recorded["margin"])
        inner = None if recorded["inner_squared"] == "None" else F(recorded["inner_squared"])
        local = [(tuple(x),F(w)) for x,w in recorded["localizers"]]
    else:
        saved = np.load(args.candidate)
        radius = F(str(float(saved["radius_squared"])))
        margin = F(str(float(saved["margin"])))
        inner = F(str(float(saved["inner_squared"]))) if "inner_squared" in saved else F(-1)
        inner = None if inner < 0 else inner
        local = []
        if "localizer_specs" in saved:
            for (name,k,m),w in zip(saved["localizer_specs"],saved["localizer_weights"],strict=True):
                local.append(((name,int(k),int(m)),F(round(F(float(w))*DEN),DEN)))
    assert F(1,2**100) <= radius <= F(2**100)
    assert margin > 0 and (inner is None or F(1,2**100) <= inner <= F(12321,40000))
    for (name,k,m),_ in local:
        assert name in ("entry","two-sided","norm") and 1<=k<=3 and 0<=m<=3-k
    check_local_domain(radius,local)
    variables,A,_,scales,rs = system(args.cache,float(radius),float(margin),None if inner is None else float(inner))
    for values in (*scales,*rs):
        assert np.min(values) >= 2.0**-100 and np.max(values) <= 2.0**100
    if args.certificate:
        nums = [list(map(int,values)) for values in recorded["gram_numerators"]]
    else:
        nums = [[round(F(float(v))*DEN) for v in saved[f"upper{i:02d}"]] for i in range(len(variables))]
    assert len(nums)==len(variables) and all(len(x)==len(v[3]) for x,v in zip(nums,variables,strict=True))
    if not gram_lower(variables,nums,scales,F(0)):
        raise ValueError("candidate blocks are not certified positive definite")
    print(f"Exact Gram positivity passed in {perf_counter()-t:.1f}s",flush=True)

    lib = C.CDLL(str(args.lib.resolve()))
    lib.accumulate_residual_block.argtypes = [C.c_int]+[C.c_void_p]*12
    lib.accumulate_residual_block.restype = None
    q = exact_q(points,args.q_lib)
    with threadpool_limits(limits=args.threads,user_api="blas"):
        operators = [certify_inverse(a) for a in A]
    del A

    for iteration in range(1 if args.certificate else 6):
        r_exact = exact_residual(args.cache,points,q,norm2,variables,nums,local,radius,inner,margin,lib)
        for rows in r_exact:
            assert all(v == 0 or F(1,2**400) <= abs(v) <= 2**150
                       for entries in rows.values() for v in entries)
        r = scaled_residual(r_exact,norm2,rs)
        for v in r:
            check_binary_range(v)
        greatest = F(0)
        corrections = []
        with threadpool_limits(limits=args.threads,user_api="blas"):
            for (W,rho,normw),v in zip(operators,r,strict=True):
                w = W @ v
                corrections.append(w)
                r_bound = up(np.max(np.abs(v)))
                w_bound = up(np.max(np.abs(w)))+ERROR*normw*r_bound
                greatest = max(greatest,w_bound+rho*normw*r_bound/(1-rho))
        count = max(v[2] for v in variables)
        bound = count*greatest
        print(f"Correction {iteration}: scaled residual <= {max(np.max(np.abs(v)) for v in r):.3e}, "
              f"Gram eigenvalue loss <= {float(bound):.3e}, {perf_counter()-t:.1f}s",flush=True)
        shift = F(math.ceil(bound*2**80),2**80)+F(1,2**60)
        if gram_lower(variables,nums,scales,shift):
            if args.certificate:
                print("CERTIFIED: stored Gram data pass the full order-eight ball verification",flush=True)
                return
            result = {"radius_squared":str(radius),"margin":str(margin),"denominator":str(DEN),
                      "layout":meta,"inner_squared":str(inner),"localizers":[[list(spec),str(w)] for spec,w in local],
                      "gram_numerators":[[str(v) for v in a] for a in nums]}
            with gzip.open(args.output,"wt",encoding="utf-8") as out:
                json.dump(result,out,separators=(",",":"))
            print("CERTIFIED: continuous order-eight ball, full coefficient identity and strict margin",flush=True)
            return
        if args.certificate:
            break
        for v, desc, scale in zip(nums,variables,scales,strict=True):
            _,_,_,ii,jj,weights,idx=desc
            for a,(i,j,d,c) in enumerate(zip(ii,jj,weights,idx,strict=True)):
                change=F(float(corrections[d%2][c]))*(1 if i==j else QOFF)
                change/=F(float(scale[i]))*F(float(scale[j]))
                v[a]+=round(change*DEN)
    raise ValueError("correction could not be bounded inside the Gram cone")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the verifier with Python assertions enabled.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache",required=True,type=Path)
    p.add_argument("--rank-only",action="store_true")
    for name in ("candidate","certificate","lib","q-lib","output"):
        p.add_argument("--"+name,type=Path)
    p.add_argument("--threads",type=int,default=12)
    certify(p.parse_args())
