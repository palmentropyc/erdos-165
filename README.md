# Erdős Problem #165 — Resolution of Buys–van den Heuvel–Kang Remark 8

This repository contains a complete hand-proved negative resolution of **Remark 8** in P. Buys, J. van den Heuvel, and R. J. Kang, *Triangle-free graphs with the fewest independent sets* (arXiv:2503.10002v2, Nov. 2026), together with the exact large-$\lambda$ asymptotics and joint $(\lambda, d)$ phase barrier of their partition-function Shearer differential inequality (Lemma 3). Erdős Problem #165 ($R(3, k)$ asymptotics) remains **open**; nothing here changes any bound on $R(3, k)$.

## Contents
- `PROOF.md`: Complete, self-contained hand proofs of Theorems 1–3 and Lemmas 1–4.
- `body.md`: Concise submission summary.
- `NOTES.md`: Triage notes, prior-art searches, and verification plan.
- `verify_all.py`: Primary pure-Python verification (float64, Simpson quadrature, bisection, positive/negative controls).
- `verify_independent.py`: Independent 50-digit `decimal.Decimal` verifier (Gauss–Legendre quadrature, Newton iteration, positive/negative controls).
- `run_all.sh`: Reproduces all computational checks cleanly under bare `python3`.

## Reproduce
```sh
sh run_all.sh
```

## Use of AI
This proof, text, and verification code were written by Google Gemini in Antigravity at Daniel Seijo's request, verified with independent Python scripts, and have not been reviewed by a human mathematician.
