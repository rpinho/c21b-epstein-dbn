#!/usr/bin/env python3
"""
Independent hardened mpmath.iv verifier for the 160-digit lower bound on C_21b
(de Bruijn-Newman constant of the principal Epstein zeta function of discriminant -15).

Zero shared code with verify_c21b_arb.py. Passes identically under `python3 -O`
(zero assert-based checks; all checks raise RuntimeError).
Includes strict JSON/domain validation and 8/8 planted negative controls.
"""

import copy
import json
import math
import sys
import time
from fractions import Fraction

from mpmath import iv

PREV_RECORD = Fraction(
    "30527071302430734025933741421668949936919662459971549503767384451189551146161044"
) / (10**80)


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise RuntimeError(f"MPMATH.IV CHECK FAILED: {msg}")


def scan_no_floats(node, loc="root") -> None:
    if isinstance(node, float):
        raise RuntimeError(f"MPMATH.IV CHECK FAILED: float literal disallowed at {loc}")
    if isinstance(node, dict):
        for k, v in node.items():
            scan_no_floats(v, f"{loc}.{k}")
    elif isinstance(node, list):
        for idx, v in enumerate(node):
            scan_no_floats(v, f"{loc}[{idx}]")


def parse_pos_int(s: str, label: str) -> int:
    require(isinstance(s, str) and s.isdigit(), f"{label} must be an integer string")
    v = int(s)
    require(v > 0, f"{label} must be > 0")
    return v


def build_lattice_counts(K: int) -> list[tuple[int, int]]:
    """Compute a(k) = 1/2 #{(m,n) != (0,0) : m^2 + m*n + 4*n^2 = k} for 1 <= k <= K."""
    require(isinstance(K, int) and K >= 10, "K must be int >= 10")
    lim_n = math.isqrt((4 * K) // 15) + 1
    table: dict[int, int] = {}
    for n in range(-lim_n, lim_n + 1):
        d = 4 * K - 15 * n * n
        if d < 0:
            continue
        s = math.isqrt(d)
        m_min = math.ceil((-n - s) / 2) - 1
        m_max = math.floor((-n + s) / 2) + 1
        for m in range(m_min, m_max + 1):
            if m == 0 and n == 0:
                continue
            val = m * m + m * n + 4 * n * n
            if val <= K:
                table[val] = table.get(val, 0) + 1
    res = []
    for k in sorted(table):
        cnt = table[k]
        require(cnt % 2 == 0, f"Odd representation count at k={k}")
        res.append((k, cnt // 2))
    require(table.get(1) == 2 and table.get(4) == 6, "Sanity check on a(1), a(4) failed")
    return res


def hi(x: iv.mpf) -> iv.mpf:
    return iv.mpf(x.b)


def lo(x: iv.mpf) -> iv.mpf:
    return iv.mpf(x.a)


def verify_mpmath(cert: dict, dps: int = 260, verbose: bool = True) -> dict:
    t_begin = time.time()
    iv.dps = dps

    scan_no_floats(cert)
    require(cert.get("constant") == "C_21b", "constant must be C_21b")

    t0_n = parse_pos_int(cert["t0_num"], "t0_num")
    t0_p = cert["t0_den_pow10"]
    require(isinstance(t0_p, int) and t0_p >= 1, "t0_den_pow10 must be positive int")
    require(cert.get("t0_decimal") == "0." + str(t0_n).zfill(t0_p), "t0_decimal string mismatch")

    t0_q = Fraction(t0_n, 10**t0_p)
    require(t0_q > PREV_RECORD, "t0 must strictly exceed [Du2026-21b] 80-digit bound")

    x0_n = parse_pos_int(cert["x0_num"], "x0_num")
    x0_p = cert["x0_den_pow10"]
    y0_n = parse_pos_int(cert["y0_num"], "y0_num")
    y0_p = cert["y0_den_pow10"]
    r_n = parse_pos_int(cert["r_num"], "r_num")
    r_p = cert["r_den_pow10"]
    for nm, pw in [("x0_den_pow10", x0_p), ("y0_den_pow10", y0_p), ("r_den_pow10", r_p)]:
        require(isinstance(pw, int) and pw >= 1, f"{nm} must be positive int")

    y0_q = Fraction(y0_n, 10**y0_p)
    r_q = Fraction(r_n, 10**r_p)
    require(y0_q > r_q, "Disk D(z0, r) touches or crosses real axis")

    qd = cert["quadrature"]
    U_num, U_den = qd["U_num"], qd["U_den"]
    N, K = qd["N"], qd["K"]
    v0_num, v0_den = qd["v0_num"], qd["v0_den"]
    for nm, val in [("U_num", U_num), ("U_den", U_den), ("N", N), ("K", K), ("v0_num", v0_num), ("v0_den", v0_den)]:
        require(isinstance(val, int) and val > 0, f"quadrature.{nm} must be positive int")
    require(Fraction(U_num, U_den) >= 2, "U must be >= 2")
    require(K >= 10 and N >= 10, "K and N must be >= 10")

    pi_iv = iv.pi
    c0 = (iv.mpf(2) * pi_iv) / iv.sqrt(iv.mpf(15))
    t0 = iv.mpf(t0_n) / (iv.mpf(10) ** t0_p)
    x0 = iv.mpf(x0_n) / (iv.mpf(10) ** x0_p)
    y0 = iv.mpf(y0_n) / (iv.mpf(10) ** y0_p)
    r = iv.mpf(r_n) / (iv.mpf(10) ** r_p)
    U = iv.mpf(U_num) / iv.mpf(U_den)
    h = U / iv.mpf(N)
    v0 = iv.mpf(v0_num) / iv.mpf(v0_den)

    require(t0.a > 0, "t0 must be > 0")
    require(c0.a > 1, "c0 = 2*pi/sqrt(15) must be > 1")
    require((iv.mpf(2) * c0 * iv.mpf(K + 1)).a > 5, "2*c0*(K+1) must be > 5")
    require(v0.a > 0 and v0.b < (pi_iv / 4).a, "v0 must be strictly in (0, pi/4)")
    sigma = iv.cos(iv.mpf(2) * v0)
    require(sigma.a > 0, "cos(2*v0) must be strictly positive")

    x_disk = iv.mpf([(x0 - r).a, (x0 + r).b])
    y_disk = iv.mpf([(y0 - r).a, (y0 + r).b])
    require(y_disk.a > 0, "y_disk must be strictly positive")

    z0 = iv.mpc(x0, y0)
    z_disk = iv.mpc(x_disk, y_disk)
    X_max = hi(abs(x_disk))
    Y_max = hi(abs(y_disk))

    # --- Analytic Error Bounds ---
    # 1. Theta truncation (k > K)
    rho_K = ((iv.mpf(1) + iv.mpf(1) / iv.mpf(K + 1)) ** 3) * iv.exp(-c0)
    require(rho_K.b < 1, "rho_K must be < 1")
    E_theta_sup = iv.mpf(36) * c0 * c0 * (iv.mpf(K + 1) ** 3) * iv.exp(-c0 * iv.mpf(K + 1)) / (iv.mpf(1) - rho_K)
    cosh_YU = (iv.exp(Y_max * U) + iv.exp(-Y_max * U)) / iv.mpf(2)
    exp_tU2 = iv.exp(t0 * U * U)
    E_theta = [hi(E_theta_sup * U * (U ** m) * exp_tU2 * cosh_YU) for m in (0, 1, 2)]

    # 2. Discrete tail (j >= N)
    c0_e2U = c0 * iv.exp(iv.mpf(2) * U)
    require((iv.mpf(4) * c0_e2U - iv.mpf(2) * t0).a > 0, "4*c0*e^(2U) - 2*t0 must be > 0")
    denom_tail = iv.mpf(1) - iv.mpf(8) * iv.exp(-c0_e2U)
    require(denom_tail.a > 0, "1 - 8*exp(-c0*e^(2U)) must be > 0")
    C_tail = iv.mpf(36) * c0 * c0 / denom_tail
    E_disc = []
    for m in (0, 1, 2):
        lam_U = iv.mpf(2) * c0_e2U - (iv.mpf(m) / U + iv.mpf(5) + iv.mpf(2) * t0 * U + Y_max)
        require(lam_U.a > 0, f"lam_U <= 0 for m={m}")
        gU = C_tail * (U ** m) * iv.exp(iv.mpf(5) * U + t0 * U * U + Y_max * U - c0_e2U)
        e_lU_h = iv.exp(-lam_U * h)
        require(e_lU_h.b < 1, f"exp(-lam_U*h) >= 1 for m={m}")
        E_disc.append(hi(h * gU * (iv.mpf(1) / iv.mpf(2) + e_lU_h / (iv.mpf(1) - e_lU_h))))

    # 3. Strip quadrature error
    r0 = iv.exp(-c0 * sigma)
    require(r0.b < 1, "r0 must be < 1")
    e4 = iv.exp(iv.mpf(4))
    c0_sig_e4 = c0 * sigma * e4
    require((iv.mpf(2) * c0_sig_e4 - t0).a > 0, "2*c0*sigma*e^4 - t0 must be > 0")
    pref_strip = (iv.mpf(216) * c0 * c0 / ((iv.mpf(1) - r0) ** 4)) * iv.exp(X_max * v0)
    denom_strip = iv.exp(iv.mpf(2) * pi_iv * v0 / h) - iv.mpf(1)
    require(denom_strip.a > 0, "exp(2*pi*v0/h) - 1 must be > 0")

    E_quad = []
    for m in (0, 1, 2):
        alpha_2 = iv.mpf(2) * c0_sig_e4 - (iv.mpf(5) + Y_max + iv.mpf(4) * t0 + iv.mpf(m))
        require(alpha_2.a > 0, f"alpha_2 <= 0 for m={m}")
        I_02 = iv.mpf(2) * ((iv.mpf(2) + v0) ** m) * iv.exp(iv.mpf(2) * (iv.mpf(5) + Y_max) + iv.mpf(4) * t0 - c0 * sigma)
        I_2inf = ((iv.mpf(2) + v0) ** m) * iv.exp(iv.mpf(2) * (iv.mpf(5) + Y_max) + iv.mpf(4) * t0 - c0_sig_e4) / alpha_2
        M_m = iv.mpf(2) * pref_strip * (I_02 + I_2inf)
        E_quad.append(hi(M_m / denom_strip))

    E_tot = [hi(E_theta[m] + E_disc[m] + E_quad[m]) for m in (0, 1, 2)]

    # --- Evaluate Truncated Trapezoidal Sums ---
    ak = build_lattice_counts(K)
    H0 = iv.mpc(0, 0)
    Hp0 = iv.mpc(0, 0)
    Hpp_disk = iv.mpc(0, 0)

    for j in range(N + 1):
        u = iv.mpf(j) * h
        e2u = iv.exp(iv.mpf(2) * u)
        eu = iv.exp(u)
        s_phi = iv.mpf(0)
        for k, a in ak:
            xv = (c0 * iv.mpf(k)) * e2u
            s_phi += iv.mpf(a) * (iv.mpf(4) * xv * xv - iv.mpf(8) * xv) * iv.exp(-xv)
        wt = (h / iv.mpf(2) if (j == 0 or j == N) else h) * iv.exp(t0 * u * u) * s_phi * eu
        zu = z0 * u
        H0 += wt * iv.cos(zu)
        Hp0 += -wt * u * iv.sin(zu)
        zd_u = z_disk * u
        Hpp_disk += -wt * u * u * iv.cos(zd_u)

    abs_H0_ub = hi(abs(H0) + E_tot[0])
    abs_Hp0_lb = lo(abs(Hp0) - E_tot[1])
    M2_ub = hi(abs(Hpp_disk) + E_tot[2])

    require(abs_Hp0_lb.a > 0, "|H'(z0)| lower bound not strictly positive")

    rouche_lhs = hi(abs_H0_ub + (M2_ub * r * r) / iv.mpf(2))
    rouche_rhs = lo(abs_Hp0_lb * r)
    require(rouche_lhs.b < rouche_rhs.a, f"Rouché failed: LHS={rouche_lhs.b} >= RHS={rouche_rhs.a}")

    def to_f(x: iv.mpf) -> float:
        return float(x.mid)

    margin = to_f(rouche_rhs) / to_f(rouche_lhs)
    elapsed = time.time() - t_begin
    out = {
        "engine": "mpmath.iv",
        "dps": dps,
        "elapsed_s": elapsed,
        "t0_decimal": cert["t0_decimal"],
        "gain_over_du2026": float(t0_q - PREV_RECORD),
        "abs_H0_ub": to_f(abs_H0_ub),
        "abs_Hp0_lb": to_f(abs_Hp0_lb),
        "M2_ub": to_f(M2_ub),
        "rouche_lhs": to_f(rouche_lhs),
        "rouche_rhs": to_f(rouche_rhs),
        "rouche_margin_x": margin,
        "y0_minus_r": float(y0_q - r_q),
    }
    if verbose:
        print(f"[mpmath.iv {dps} dps] PASS in {elapsed:.2f}s | C_21b > {cert['t0_decimal']}")
        print(f"  Gain over [Du2026-21b]: +{out['gain_over_du2026']:.6e}")
        print(f"  |H(z0)| <= {out['abs_H0_ub']:.3e}, |H'(z0)| >= {out['abs_Hp0_lb']:.3e}, M2 <= {out['M2_ub']:.3e}")
        print(f"  Rouché: LHS={out['rouche_lhs']:.3e} < RHS={out['rouche_rhs']:.3e} (margin {margin:.1f}x)")
        print(f"  Im(z0) - r = {out['y0_minus_r']:.6e} > 0")
    return out


def run_negative_controls(cert: dict) -> None:
    cases = []

    c1 = copy.deepcopy(cert)
    t_inc = int(c1["t0_num"]) + 1
    c1["t0_num"] = str(t_inc)
    c1["t0_decimal"] = "0." + str(t_inc).zfill(c1["t0_den_pow10"])
    cases.append(("t0_above_tstar", c1))

    c2 = copy.deepcopy(cert)
    c2["r_den_pow10"] = 79
    cases.append(("disk_crosses_real_axis", c2))

    c3 = copy.deepcopy(cert)
    c3["x0_num"] = str(int(c3["x0_num"]) + 10**95)
    cases.append(("perturbed_x0", c3))

    c4 = copy.deepcopy(cert)
    c4["y0_num"] = str(int(c4["y0_num"]) + 10**95)
    cases.append(("perturbed_y0", c4))

    c5 = copy.deepcopy(cert)
    c5["quadrature"]["N"] = 100
    cases.append(("insufficient_N_strip_error", c5))

    c6 = copy.deepcopy(cert)
    c6["quadrature"]["bad_float"] = 0.25
    cases.append(("float_in_json", c6))

    c7 = copy.deepcopy(cert)
    c7["quadrature"]["K"] = 100
    cases.append(("insufficient_K", c7))

    c8 = copy.deepcopy(cert)
    c8["quadrature"]["v0_num"] = 4
    c8["quadrature"]["v0_den"] = 5
    cases.append(("invalid_strip_v0", c8))

    rejected = 0
    for name, bad in cases:
        try:
            verify_mpmath(bad, dps=240, verbose=False)
        except RuntimeError:
            rejected += 1
        else:
            raise RuntimeError(f"MPMATH.IV NEGATIVE CONTROL FAILED: {name} was accepted!")
    print(f"[mpmath.iv] Negative controls: {rejected}/{len(cases)} hostile mutations REJECTED.")


if __name__ == "__main__":
    cert_path = sys.argv[1] if len(sys.argv) > 1 else str(__import__("pathlib").Path(__file__).resolve().with_name("cert_c21b_160d.json"))
    with open(cert_path, "r") as f:
        payload = json.load(f)
    verify_mpmath(payload, dps=260, verbose=True)
    run_negative_controls(payload)
