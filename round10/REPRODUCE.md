# Round 10 reproduction

This file records the upstream Round 10 experiments. For the complete public replay of the published orders, use [the repository instructions](../README.md) and [Round 12](../round12/REPRODUCE.md).

Run commands from `problems/0002-zero-diagonal-permanent`. The source baseline was `b24c642d9e68eae1d55ea230e81a0127c68cf305`. The Windows run used CPython 3.13.18, NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, mpmath 1.3.0, and Zig 0.17.1. The certificate checker needs NumPy and SciPy. The interval check needs mpmath. The analytic constants and obstruction checker uses the standard library.

## Exact arithmetic checks and the order-eight certificate

```powershell
python round10/verify.py
python round9/verification/verify_r8_1_strict_interval.py --order 8
python round9/verification/verify_n8_deg6_cert_pure_python.py --cert round10/n8_deg6_cert_r0555.json.gz
```

The exact arithmetic script checked the Hessian and confinement constants, compared two expansion methods on 25 seeded zero-sum matrices of orders 2 through 6, and checked the circulant degree-six obstruction by a direct polynomial expansion and a Ryser permanent evaluation. The strict order-eight outer comparison passed in 53.09 s with a budget of 25,000 boxes. The verifier keeps the upper-bound queue ordered by interval endpoints, and checks the inequality with $586214/10^6$ directly. The preceding R9 figure displayed as $0.586213$ was rounded to nearest from approximately $0.5862130703$.

The radius $111/200$ certificate has Git blob SHA-1 `395e4bb92504a240ddbeeb70a67b68a9776d7dda` and file SHA-256 `3032c26415661fa3ebecb77fdf911b0ef434239705117677ee9d781e7606abff`. Generation used 320 integer points, seed 2026112708 and 5,300 Douglas–Rachford iterations, taking 267.81 s. Independent verification used seed 2026112709 and passed in 261.89 s. All 52 rational blocks and all 328 pivots passed, with an exact global residual bound below $1.583\cdot10^{-18}$. The 19 extra generated evaluations are diagnostic, and the interpolating invariants are justified by the invariant dimensions and exact rank. The old radius $1/2$ artifact also passed the updated exact residual path in 256.41 s with residual bound $8.163\cdot10^{-19}$.

### Rebuild the order-eight certificate on Windows

Zig uses an empty compatibility header below to compile the serial fallback, because the C++ sources use OpenMP pragmas only. Keep the compilation products in a temporary directory.

```powershell
$round10Build = Join-Path $env:TEMP 'aimath-0002-round10-build'
New-Item -ItemType Directory -Force $round10Build | Out-Null
Set-Content -Encoding ascii (Join-Path $round10Build 'omp.h') '/* Serial fallback for OpenMP pragmas. */'
$env:OPENBLAS_NUM_THREADS = '4'
$env:N8_DEG6_ORBIT_LIB = Join-Path $round10Build 'libn8_deg6_orbit.dll'
python -m ziglang c++ -O3 -Wno-unknown-pragmas -I $round10Build -shared round9/code/n8_deg6_orbit.cpp -o $env:N8_DEG6_ORBIT_LIB
python round9/code/certify_n8_deg6_exact.py --radius 111/200 --output (Join-Path $round10Build 'n8_rebuilt.json.gz')
python round9/verification/verify_n8_deg6_cert_pure_python.py --cert (Join-Path $round10Build 'n8_rebuilt.json.gz')
```

The numerical search may produce different rational Gram entries or gzip metadata across platforms. The independent checker is the acceptance test. With GCC on Linux use `g++ -O3 -fopenmp -shared -fPIC` and set `N8_DEG6_ORBIT_LIB` to the resulting absolute library path.

## Full order-seven rerun

Using the same Windows build directory and Python environment, compile the untouched Round 7 verifier in strict floating-point mode.

```powershell
$round10N7 = Join-Path $round10Build 'libexact_orbit_n7_int128_v2.dll'
python -m ziglang c++ -O3 -frounding-math -Wno-unknown-pragmas -I $round10Build -shared round7/verification/exact_orbit_n7_int128_v2.cpp -o $round10N7
python round7/verification/verify_round7_n7.py round6/data/n7_deg8_exact_cert.json.gz $round10N7
```

The run exited successfully in 387.45 s. It verified the unchanged certificate blob `c9c2ed606672232ba260654b70d3815202ca9dff`, the strict outer overlap, all 56 Gram blocks and 1,256 pivots, the Molien dimensions, and exact integer orbit evaluations at 3,683 independent points (seed 20260707). All 618,026 live interval audits passed. The rational residual bound was approximately $7.709274\cdot10^{-8}<10^{-4}$.
