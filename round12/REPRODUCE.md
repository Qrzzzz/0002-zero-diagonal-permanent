# Round 12 reproduction

The order-eight [certificate](n8_degree8_certificate.json.gz) has SHA-256
`6fa1356ade0b7044b97b3ce8a8cd4b840405bd9acb74a38128335ce6449f1afe`
and Git blob SHA-1 `ae756ed77ae929804568e7cdbc403b26ebaf8955`.
The archive contains all basis data, 41,157 rational upper-triangular Gram
entries with common denominator $2^{96}$, and 18 rational scalar multipliers.
The two sets of Gram matrices contain 42 and 36 blocks, respectively.
The 1,634 and 300 feature coordinates refer to the dimensions of those
blocks before the linear identity correction.

Run from the public repository root with CPython 3.13.18,
NumPy 2.5.5, SciPy 1.18.1, python-flint 0.9.0, threadpoolctl 3.8.0, and
mpmath 1.3.0. A 64-bit machine with about 8 GiB of available RAM and
at least 4 GiB of temporary space is suitable. The measured Windows
machine used Zig 0.17.1 and a 24-logical-processor CPU. Use an empty
or freshly created cache and keep Python assertions enabled. The
solver is optional for checking the stored certificate.

```powershell
$round12Build = Join-Path $env:TEMP ('aimath-0002-r12-check-' + [Guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Force $round12Build | Out-Null
Set-Content -Encoding ascii (Join-Path $round12Build 'omp.h') '/* Serial kernels. Point ranges are scheduled from Python. */'
$degree8 = Join-Path $round12Build 'degree8.dll'
$exactQ = Join-Path $round12Build 'exact-q.dll'
$cache = Join-Path $round12Build 'exact'
$cert = 'round12/n8_degree8_certificate.json.gz'
$env:OPENBLAS_NUM_THREADS = '2'

python -m ziglang c++ -O3 -march=native -ffast-math -Wno-unknown-pragmas -I $round12Build -shared round12/degree8_orbits.cpp -o $degree8
python -m ziglang c++ -O3 -march=native -Wno-unknown-pragmas -I $round12Build -shared round9/code/n8_deg6_orbit.cpp -o $exactQ
python round12/build_degree8.py --lib $degree8 --cache $cache --basis $cert --node-seed 2026112999 --exact --cap 40 --limit 6612 --threads 16
python round12/certify_degree8.py --cache $cache --certificate $cert --lib $degree8 --q-lib $exactQ --threads 12
python round9/verification/verify_r8_1_strict_interval.py --order 8
```

The only fast-math C++ operations involved in certification act on integer-valued
inputs with proved exact intermediate bounds. NumPy/SciPy binary64 products in
the residual check are covered by the error bounds in [the proof](PROOF.md).
The orbit source includes the upstream kernels at `round8/code/fast_orbit_n8_deg8.cpp` and `round6/code/exact_i256_matvec.cpp`. Each command must exit successfully. The exact corpus is reconstructed
from the basis archive and seed; the checker should not be run against a
substituted cache. Different valid CPU kernels can produce different right
inverses and still pass the verification inequalities.

## Observed output and coverage

| Run | Result |
| --- | --- |
| 96-node numerical pilot | 42 blocks assembled; positive trial Gram matrices. This sampled system has fewer equations than the invariant-space dimension. |
| 12-node exact differential calibration | All 42 contracted-coset blocks agreed limb-for-limb with the full-orbit limb-splitting implementation. |
| Full cap-24 system | The verified interpolation defect upper bounds were $4.517\cdot10^{-4}$ and $2.264\cdot10^{-4}$ for the even and odd systems. The unconstrained search was stopped at iteration 750 after a plateau, with best minimum eigenvalue about $-7.806\cdot10^{-6}$. |
| Cap-24 with scalar domain localizers | 1,000 iterations reached best minimum eigenvalue about $-6.039\cdot10^{-6}$. |
| Cap-24 with additional inner radial localizer | Stopped at iteration 500 after a plateau, with best minimum eigenvalue about $-6.054\cdot10^{-6}$. |
| Enriched cap-40, 6,612 exact nodes | Added degree-four edge features. Full systems had shapes $6934\times29834$ and $1389\times11323$. The solve terminated at iteration 100 with numerical minimum eigenvalue $+1.0021\cdot10^{-7}$ and numerical affine residual below $8\cdot10^{-19}$. |
| Certificate verification on generating nodes | Exact positivity passed. Defect upper bounds below $2.336\cdot10^{-4}$ and $2.052\cdot10^{-4}$; loss in the smallest scaled Gram eigenvalue below $1.515\cdot10^{-14}$. The verifier finished in 41.5 s. |
| Stored certificate replay on independent nodes | Node seed 2026112999; all 6,612 points regenerated from the new seed. Exact orbit preparation took 119.5 s. Defect upper bounds below $4.667\cdot10^{-4}$ and $3.334\cdot10^{-5}$; smallest-eigenvalue loss below $2.946\cdot10^{-14}$. The full checker passed in 39.5 s and again in 37.7 s with additional exponent-range checks. |
| Existing exterior, rerun at order eight | 25,000 boxes in 50.45 s. Strict comparison $s^2<586214/10^6$ passed. |

The generating basis seed was 2026112912 and the original node seed
2026112913. The failed feasibility searches only characterize those
recorded runs. The successful proof uses all 8,323 homogeneous
invariant equations, exact orbit and permanent residuals, and a
checked correction preserving Gram positivity.


## Public repository replay

Starting from a clean public checkout, the restored C++ source dependencies
compiled with the commands above. The replay regenerated 6,612 exact
nodes with seed 2026112999 and a fresh cache. Cache preparation took
154.9 seconds with 12 threads. The certificate check passed in 42.8 seconds
with 10 threads, with defect bounds below $4.635\cdot10^{-4}$ and
$3.335\cdot10^{-5}$. Its Gram eigenvalue loss was below $2.931\cdot10^{-14}$.
The revised exterior checker independently certified
$s^2<585934/10^6<586214/10^6$ and $v_*<1/9$ with 25,000 boxes.
