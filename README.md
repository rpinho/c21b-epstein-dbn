# Certified 160-Digit Lower Bound for $C_{21b}$ (de Bruijn-Newman Constant of $Q_{15}$)

Certified strict lower bound for constant `21b` on Terence Tao's Table of Constants (`teorth/optimizationproblems`), doubling the prior 80-digit record (`[Du2026-21b]`) to **160 exact decimal digits**:

$$C_{21b} > \frac{3052707130243073402593374142166894993691966245997154950376738445118955114616104581031679428439791293414065621928401495220578842620425701433571041055687937336836}{10^{160}}$$

## Contents
- `PROOF.md`: Self-contained analytic proof (2D self-dual Poisson summation, explicit error lemmas, complex Rouche certification of a simple nonreal zero in $D(z_0, 10^{-83})$ with 2,013.7x margin).
- `cert_c21b_160d.json`: Pure integer/rational-string certificate (0 floats).
- `verify_c21b_arb.py`: Independent 300-dps `python-flint` Arb/Acb verifier (`ast.Assert == 0`, 8/8 negative controls rejected).
- `verify_c21b_mpmath.py`: Zero-shared-code 260-dps `mpmath.iv` verifier (`ast.Assert == 0`, 8/8 negative controls rejected).
- `generate_c21b_cert.py` & `run_logs.txt`: Certificate generator and verbatim `python3 -O` execution logs.

## Reproduce
```bash
uv run --with python-flint python3 -O verify_c21b_arb.py
uv run --with mpmath python3 -O verify_c21b_mpmath.py
```

## Original reference

- D. J. Raymond, *An exact positive de Bruijn–Newman constant for an Epstein zeta function* (2026). [DOI: 10.5281/zenodo.24741562](https://doi.org/10.5281/zenodo.24741562). Original two-sided enclosure in the heat normalisation used here.
