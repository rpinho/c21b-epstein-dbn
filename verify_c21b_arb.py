#!/usr/bin/env python3
"""
Hardened python-flint (Arb/Acb) verifier for the 160-digit lower bound on C_21b
(de Bruijn-Newman constant of the principal Epstein zeta function of discriminant -15).

Passes identically under `python3 -O` (zero assert-based checks; all checks raise RuntimeError).
Includes strict JSON/domain validation and 8/8 planted negative controls.
"""

import copy
import json
import math
import sys
import time
from fractions import Fraction

import flint
from flint import arb, acb

DU2026_RECORD = Fraction(
    "30527071302430734025933741421668949936919662459971549503767384451189551146161044"
) / (10**80)


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def reject_floats(obj, path="root") -> None:
    if isinstance(obj, float):
        raise RuntimeError(f"VERIFICATION FAILED: float found in certificate at {path}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            reject_floats(v, f"{path}[{i}]")


def parse_pos_int_str(s: str, name: str) -> int:
    check(isinstance(s, str) and s.isdigit(), f"{name} must be a non-negative integer string")
    val = int(s)
    check(val > 0, f"{name} must be strictly positive")
    return val


def representation_counts(K: int) -> list[tuple[int, int]]:
    """Exact half-representation counts a(k) = 1/2 #{(m,n) != (0,0) : m^2 + mn + 4n^2 = k}."""
    check(isinstance(K, int) and K >= 10, "K must be an integer >= 10")
    nmax = math.isqrt(4 * K // 15) + 1
    counts: dict[int, int] = {}
    for n in range(-nmax, nmax + 1):
        rem4 = 4 * K - 15 * n * n
        if rem4 < 0:
            continue
        # (2m + n)^2 <= rem4
        r = math.isqrt(rem4) + 1
        m_lo = (-n - r) // 2 - 1
        m_hi = (-n + r) // 2 + 1
        for m in range(m_lo, m_hi + 1):
            if m == 0 and n == 0:
                continue
            k = m * m + m * n + 4 * n * n
            if k <= K:
                counts[k] = counts.get(k, 0) + 1
    out = []
    for k in sorted(counts.keys()):
        c = counts[k]
        check(c % 2 == 0, f"Representation count for k={k} must be even")
        out.append((k, c // 2))
    # Sanity check first few values: k=1 -> a(1)=1, k=4 -> a(4)=3
    check(counts.get(1) == 2 and counts.get(4) == 6, "Lattice representation sanity check failed")
    return out


def upper_bound_arb(x: arb) -> arb:
    """Return a rigorous upper endpoint of an arb ball as a midpoint-only arb >= upper(x)."""
    check(x.is_finite(), "Non-finite arb encountered in upper_bound_arb")
    # arb.upper() returns an arf; wrap via arb(x.upper()) or mid + rad
    return arb(x.upper())


def lower_bound_arb(x: arb) -> arb:
    check(x.is_finite(), "Non-finite arb encountered in lower_bound_arb")
    return arb(x.lower())


def verify_certificate(cert: dict, dps: int = 300, verbose: bool = True) -> dict:
    t_start = time.time()
    flint.ctx.dps = dps

    reject_floats(cert)
    check(cert.get("constant") == "C_21b", "constant must be C_21b")

    t0_num = parse_pos_int_str(cert["t0_num"], "t0_num")
    t0_pow = cert["t0_den_pow10"]
    check(isinstance(t0_pow, int) and t0_pow >= 1, "t0_den_pow10 must be positive int")
    expected_dec = "0." + str(t0_num).zfill(t0_pow)
    check(cert.get("t0_decimal") == expected_dec, "t0_decimal mismatch with t0_num / 10^t0_den_pow10")

    t0_frac = Fraction(t0_num, 10**t0_pow)
    check(t0_frac > DU2026_RECORD, "t0 does not strictly exceed previous [Du2026-21b] record")

    x0_num = parse_pos_int_str(cert["x0_num"], "x0_num")
    x0_pow = cert["x0_den_pow10"]
    y0_num = parse_pos_int_str(cert["y0_num"], "y0_num")
    y0_pow = cert["y0_den_pow10"]
    r_num = parse_pos_int_str(cert["r_num"], "r_num")
    r_pow = cert["r_den_pow10"]
    for nm, pw in [("x0_den_pow10", x0_pow), ("y0_den_pow10", y0_pow), ("r_den_pow10", r_pow)]:
        check(isinstance(pw, int) and pw >= 1, f"{nm} must be positive int")

    y0_frac = Fraction(y0_num, 10**y0_pow)
    r_frac = Fraction(r_num, 10**r_pow)
    check(y0_frac > r_frac, f"Disk D(z0, r) not strictly in upper half-plane: y0={y0_frac} <= r={r_frac}")

    q = cert["quadrature"]
    U_num = q["U_num"]
    U_den = q["U_den"]
    N = q["N"]
    K = q["K"]
    v0_num = q["v0_num"]
    v0_den = q["v0_den"]
    for nm, val in [("U_num", U_num), ("U_den", U_den), ("N", N), ("K", K), ("v0_num", v0_num), ("v0_den", v0_den)]:
        check(isinstance(val, int) and val > 0, f"quadrature.{nm} must be positive int")
    check(Fraction(U_num, U_den) >= 2, "U must be >= 2 for tail dominance")
    check(K >= 10, "K must be >= 10")
    check(N >= 10, "N must be >= 10")

    # Construct exact arb/acb parameters
    pi = arb.pi()
    c0 = 2 * pi / arb(15).sqrt()
    t0 = arb(t0_num) / (arb(10) ** t0_pow)
    x0 = arb(x0_num) / (arb(10) ** x0_pow)
    y0 = arb(y0_num) / (arb(10) ** y0_pow)
    r = arb(r_num) / (arb(10) ** r_pow)
    U = arb(U_num) / arb(U_den)
    h = U / arb(N)
    v0 = arb(v0_num) / arb(v0_den)

    check(bool(t0 > 0), "t0 must be > 0")
    check(bool(c0 > 1), "c0 = 2*pi/sqrt(15) must be > 1")
    check(bool(2 * c0 * arb(K + 1) > 5), "2*c0*(K+1) must be > 5 for theta-tail monotonicity")
    check(bool(v0 > 0) and bool(v0 < pi / 4), "v0 must lie strictly in (0, pi/4)")
    sigma = (2 * v0).cos()
    check(bool(sigma > 0), "sigma = cos(2*v0) must be strictly positive")

    # Disk enclosure Z_disk = [x0 - r, x0 + r] + i [y0 - r, y0 + r]
    # Note: arb(mid, rad) creates a ball [mid - rad, mid + rad]!
    x_disk = x0 + arb(0, upper_bound_arb(r))
    y_disk = y0 + arb(0, upper_bound_arb(r))
    check(bool(y_disk > 0), "Disk imaginary part must be strictly positive")
    z0 = acb(x0, y0)
    z_disk = acb(x_disk, y_disk)

    X_max = upper_bound_arb(abs(x_disk))
    Y_max = upper_bound_arb(abs(y_disk))

    # --- Analytic Error Bounds (Lemmas 1-4 in PROOF.md) ---
    # 1. Theta-series truncation error E_theta^(m)
    rho_K = (arb(1) + arb(1) / arb(K + 1)) ** 3 * (-c0).exp()
    check(bool(rho_K < 1), f"rho_K >= 1: {rho_K}")
    E_theta_sup = 36 * c0 * c0 * (arb(K + 1) ** 3) * (-c0 * arb(K + 1)).exp() / (1 - rho_K)
    cosh_YU = (Y_max * U).cosh()
    exp_tU2 = (t0 * U * U).exp()
    E_theta = [upper_bound_arb(E_theta_sup * U * (U ** m) * exp_tU2 * cosh_YU) for m in (0, 1, 2)]

    # 2. Discrete trapezoidal tail E_disc^(m) for j >= N
    c0_e2U = c0 * (2 * U).exp()
    check(bool(4 * c0_e2U - 2 * t0 > 0), "4*c0*e^(2U) - 2*t0 must be > 0 for concavity of tail exponent")
    denom_tail = 1 - 8 * (-c0_e2U).exp()
    check(bool(denom_tail > 0), "8 * exp(-c0 * e^(2U)) must be < 1")
    C_tail = 36 * c0 * c0 / denom_tail
    E_disc = []
    for m in (0, 1, 2):
        lam_U = 2 * c0_e2U - (arb(m) / U + 5 + 2 * t0 * U + Y_max)
        check(bool(lam_U > 0), f"Discrete tail decay rate lam_U <= 0 for m={m}")
        gU = C_tail * (U ** m) * (5 * U + t0 * U * U + Y_max * U - c0_e2U).exp()
        e_lU_h = (-lam_U * h).exp()
        check(bool(e_lU_h < 1), f"exp(-lam_U * h) >= 1 for m={m}")
        E_disc.append(upper_bound_arb(h * gU * (arb(1) / 2 + e_lU_h / (1 - e_lU_h))))

    # 3. Strip-holomorphic trapezoidal quadrature error E_quad^(m)
    r0 = (-c0 * sigma).exp()
    check(bool(r0 < 1), "r0 = exp(-c0 * sigma) must be < 1")
    e4 = arb(4).exp()
    c0_sig_e4 = c0 * sigma * e4
    check(bool(2 * c0_sig_e4 - t0 > 0), "2*c0*sigma*e^4 - t0 must be > 0")
    pref_strip = 216 * c0 * c0 / ((1 - r0) ** 4) * (X_max * v0).exp()
    denom_strip = (2 * pi * v0 / h).exp() - 1
    check(bool(denom_strip > 0), "exp(2*pi*v0/h) - 1 must be > 0")

    E_quad = []
    for m in (0, 1, 2):
        alpha_2 = 2 * c0_sig_e4 - (5 + Y_max + 4 * t0 + m)
        check(bool(alpha_2 > 0), f"Strip tail exponent alpha_2 <= 0 for m={m}")
        # Integral on [0, 2]
        I_02 = 2 * ((2 + v0) ** m) * (2 * (5 + Y_max) + 4 * t0 - c0 * sigma).exp()
        # Integral on [2, inf)
        I_2inf = ((2 + v0) ** m) * (2 * (5 + Y_max) + 4 * t0 - c0_sig_e4).exp() / alpha_2
        M_m = 2 * pref_strip * (I_02 + I_2inf)
        E_quad.append(upper_bound_arb(M_m / denom_strip))

    E_tot = [upper_bound_arb(E_theta[m] + E_disc[m] + E_quad[m]) for m in (0, 1, 2)]

    # --- Evaluate Truncated Trapezoidal Sums for H(z0), H'(z0), and H''(z_disk) ---
    ak = representation_counts(K)
    H0 = acb(0)
    Hp0 = acb(0)
    Hpp_disk = acb(0)

    for j in range(N + 1):
        u = arb(j) * h
        e2u = (2 * u).exp()
        eu = u.exp()
        s_phi = arb(0)
        for k, a in ak:
            xv = (c0 * arb(k)) * e2u
            s_phi += arb(a) * (4 * xv * xv - 8 * xv) * (-xv).exp()
        w = (h / 2 if (j == 0 or j == N) else h) * (t0 * u * u).exp() * s_phi * eu
        zu = z0 * u
        H0 += w * zu.cos()
        Hp0 += -w * u * zu.sin()
        zd_u = z_disk * u
        Hpp_disk += -w * u * u * zd_u.cos()

    # Add total analytic error balls
    abs_H0_ub = upper_bound_arb(abs(H0) + E_tot[0])
    abs_Hp0_lb = lower_bound_arb(abs(Hp0) - E_tot[1])
    M2_ub = upper_bound_arb(abs(Hpp_disk) + E_tot[2])

    check(bool(abs_Hp0_lb > 0), f"|H'(z0)| lower bound not positive: {abs_Hp0_lb}")

    # Rouché condition: |H(z0)| + 1/2 * M2 * r^2 < |H'(z0)| * r
    rouche_lhs = upper_bound_arb(abs_H0_ub + (M2_ub * r * r) / 2)
    rouche_rhs = lower_bound_arb(abs_Hp0_lb * r)
    check(bool(rouche_lhs < rouche_rhs), f"Rouché inequality failed: LHS={rouche_lhs} >= RHS={rouche_rhs}")

    margin_ratio = float(rouche_rhs / rouche_lhs)
    elapsed = time.time() - t_start
    result = {
        "engine": "python-flint (Arb/Acb)",
        "dps": dps,
        "elapsed_s": elapsed,
        "t0_decimal": cert["t0_decimal"],
        "gain_over_du2026": float(t0_frac - DU2026_RECORD),
        "E_theta_0": float(E_theta[0]),
        "E_disc_0": float(E_disc[0]),
        "E_quad_0": float(E_quad[0]),
        "E_tot_0": float(E_tot[0]),
        "abs_H0_ub": float(abs_H0_ub),
        "abs_Hp0_lb": float(abs_Hp0_lb),
        "M2_ub": float(M2_ub),
        "rouche_lhs": float(rouche_lhs),
        "rouche_rhs": float(rouche_rhs),
        "rouche_margin_x": margin_ratio,
        "y0_minus_r": float(y0_frac - r_frac),
    }
    if verbose:
        print(f"[Arb {dps} dps] PASS in {elapsed:.2f}s | C_21b > {cert['t0_decimal']}")
        print(f"  Gain over [Du2026-21b]: +{result['gain_over_du2026']:.6e}")
        print(f"  Errors (m=0): E_theta={result['E_theta_0']:.3e}, E_disc={result['E_disc_0']:.3e}, E_quad={result['E_quad_0']:.3e}")
        print(f"  |H(z0)| <= {result['abs_H0_ub']:.3e}, |H'(z0)| >= {result['abs_Hp0_lb']:.3e}, M2 <= {result['M2_ub']:.3e}")
        print(f"  Rouché: LHS={result['rouche_lhs']:.3e} < RHS={result['rouche_rhs']:.3e} (margin {margin_ratio:.1f}x)")
        print(f"  Im(z0) - r = {result['y0_minus_r']:.6e} > 0")
    return result


def run_negative_controls(cert: dict) -> None:
    controls = []

    # 1. Push t0 above t_* (add 10^-160 to t0)
    c1 = copy.deepcopy(cert)
    t_inc = int(c1["t0_num"]) + 1
    c1["t0_num"] = str(t_inc)
    c1["t0_decimal"] = "0." + str(t_inc).zfill(c1["t0_den_pow10"])
    controls.append(("t0_above_tstar", c1))

    # 2. Disk crosses real axis (r >= y0)
    c2 = copy.deepcopy(cert)
    c2["r_den_pow10"] = 79
    controls.append(("disk_crosses_real_axis", c2))

    # 3. Perturb x0 outside zero disk
    c3 = copy.deepcopy(cert)
    c3["x0_num"] = str(int(c3["x0_num"]) + 10**95)
    controls.append(("perturbed_x0", c3))

    # 4. Perturb y0 outside zero disk
    c4 = copy.deepcopy(cert)
    c4["y0_num"] = str(int(c4["y0_num"]) + 10**95)
    controls.append(("perturbed_y0", c4))

    # 5. Insufficient N (coarse trapezoidal step makes strip error overwhelm Rouché)
    c5 = copy.deepcopy(cert)
    c5["quadrature"]["N"] = 100
    controls.append(("insufficient_N_strip_error", c5))

    # 6. Float injected into JSON
    c6 = copy.deepcopy(cert)
    c6["quadrature"]["bad_float"] = 0.5
    controls.append(("float_in_json", c6))

    # 7. Insufficient K (theta tail overwhelms Rouché)
    c7 = copy.deepcopy(cert)
    c7["quadrature"]["K"] = 100
    controls.append(("insufficient_K", c7))

    # 8. Invalid strip width v0 >= pi/4
    c8 = copy.deepcopy(cert)
    c8["quadrature"]["v0_num"] = 4
    c8["quadrature"]["v0_den"] = 5
    controls.append(("invalid_strip_v0", c8))

    passed = 0
    for name, mutated in controls:
        try:
            verify_certificate(mutated, dps=260, verbose=False)
        except RuntimeError:
            passed += 1
        else:
            raise RuntimeError(f"NEGATIVE CONTROL FAILED: {name} was unexpectedly ACCEPTED!")
    print(f"[Arb] Negative controls: {passed}/{len(controls)} hostile mutations REJECTED.")


if __name__ == "__main__":
    cert_path = sys.argv[1] if len(sys.argv) > 1 else str(__import__("pathlib").Path(__file__).resolve().with_name("cert_c21b_160d.json"))
    with open(cert_path, "r") as f:
        data = json.load(f)
    verify_certificate(data, dps=300, verbose=True)
    run_negative_controls(data)
