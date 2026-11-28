# Minc's zero-diagonal permanent conjecture at orders seven and eight

This verification repository contains the manuscript, certificate archives and checker sources for orders seven and eight. Over the real nonnegative doubly stochastic matrices with zero diagonal, the respective minima are `103/15552` and `14833/5764801`. At both orders the unique minimizer has every off-diagonal entry equal to `1/(n-1)`. The general conjecture for arbitrary order remains open.

- [Manuscript (PDF)](paper/minc44_n7_n8.pdf) and [LaTeX source](paper/minc44_n7_n8.tex)
- [Order-seven proof and verifier description](round7/PROOF.md)
- [Order-eight proof](round12/PROOF.md) and [reproduction instructions](round12/REPRODUCE.md)
- [Unordered two-column capacity correction](round9/PROOF_FIXES.md)

## Reproduce the checks

Run the PowerShell commands in Appendix A.2 of the manuscript from this repository root. The original path in the manuscript identifies this project's location in its source repository. Use a 64-bit CPython 3.13.18 virtual environment and install the pinned dependencies with `python -m pip install -r requirements.txt`. Keep Python assertions enabled. For the order-eight independent-node run, start with an empty cache outside the repository. Both proof replays can take several minutes.

The two certificate archives have the following SHA-256 hashes.

| Archive | SHA-256 |
| --- | --- |
| `round6/data/n7_deg8_exact_cert.json.gz` | `8538565692b721bd86aa25d8c76e3e72dda471662c1d5af47b31b41435e29641` |
| `round12/n8_degree8_certificate.json.gz` | `6fa1356ade0b7044b97b3ce8a8cd4b840405bd9acb74a38128335ce6449f1afe` |

The verifier and certificate sources come from upstream revision `dccc26908568b444f9f4cd2463846639fe8a3a24`. The historical proof notes also discuss additional results and may refer to files outside this verification snapshot.
