import json, math, time
import flint
from flint import arb, acb

flint.ctx.dps = 300

def get_ak(K):
    nmax = int(math.isqrt(4 * K // 15)) + 1
    counts = {}
    for n in range(-nmax, nmax + 1):
        rem = K - 15 * n * n / 4.0
        if rem < 0:
            continue
        r = int(math.sqrt(rem)) + 2
        m_lo = int(math.floor(-n / 2.0 - r))
        m_hi = int(math.ceil(-n / 2.0 + r))
        for m in range(m_lo, m_hi + 1):
            if m == 0 and n == 0:
                continue
            k = m*m + m*n + 4*n*n
            if k <= K:
                counts[k] = counts.get(k, 0) + 1
    return [(k, counts[k] // 2) for k in sorted(counts.keys())]

t_start = time.time()
K = 360
U_num, U_den = 3, 1
N = 450
ak = get_ak(K)
c0 = 2 * arb.pi() / arb(15).sqrt()
h = arb(U_num) / (U_den * N)

us = [j * h for j in range(N + 1)]
phis = []
for j, u in enumerate(us):
    e2u = (2 * u).exp()
    eu = u.exp()
    s = arb(0)
    for k, a in ak:
        xv = (c0 * k) * e2u
        if float(xv) > 720:
            break
        s += a * (4 * xv * xv - 8 * xv) * (-xv).exp()
    w = (h / 2 if (j == 0 or j == N) else h)
    phis.append(w * s * eu)

def eval_real(t, x):
    H = arb(0); Hp = arb(0); Hpp = arb(0); Ht = arb(0); Htp = arb(0)
    for u, pw in zip(us, phis):
        u2 = u * u
        val = (t * u2).exp() * pw
        xu = x * u
        cx, sx = xu.cos(), xu.sin()
        H += val * cx
        Hp += -val * u * sx
        Hpp += -val * u2 * cx
        Ht += val * u2 * cx
        Htp += -val * u2 * u * sx
    return H, Hp, Hpp, Ht, Htp

# 1. Solve double zero (t_*, x_*) using midpoint Newton
t = arb("0.3052707130243073402593374142167")
x = arb("30.43467")
for it in range(12):
    H, Hp, Hpp, Ht, Htp = eval_real(t, x)
    det = Ht * Hpp - Hp * Htp
    dt = -(H * Hpp - Hp * Hp) / det
    dx = -(Ht * Hp - Htp * H) / det
    t = (t + dt).mid()
    x = (x + dx).mid()
    if float(abs(dt)) < 1e-240 and float(abs(dx)) < 1e-240:
        break

t_star_str = t.str(220, radius=False)
x_star_str = x.str(220, radius=False)
print("t_* =", t_star_str[:175])
print("x_* =", x_star_str[:100])

assert t_star_str.startswith("0.")
digits_160 = t_star_str[2:162]
t0_num = int(digits_160)
t0_den_exp = 160
t0_arb = arb(t0_num) / arb(10)**t0_den_exp
delta_t = t - t0_arb
print(f"t_* - t_0 = {float(delta_t):.6e}")

# 2. Find exact complex zero z_0 = x_0 + i * y_0 of H_{t_0}(z) in upper half-plane!
def eval_complex(t_val, z_val):
    H = acb(0); Hp = acb(0)
    for u, pw in zip(us, phis):
        val = (t_val * u * u).exp() * pw
        zu = z_val * u
        H += val * zu.cos()
        Hp += -val * u * zu.sin()
    return H, Hp

y_guess = (2 * delta_t).sqrt().mid()
z = acb(x.mid(), y_guess)
for it in range(10):
    Hz, Hpz = eval_complex(t0_arb, z)
    dz = -Hz / Hpz
    z = acb((z.real + dz.real).mid(), (z.imag + dz.imag).mid())
    print(f"complex Newton {it}: |dz|={float(abs(dz)):.2e}, |H|={float(abs(Hz)):.2e}, Im(z)={float(z.imag):.6e}")
    if float(abs(dz)) < 1e-180:
        break

# Extract exact 175-digit rational strings for x0, y0 via str()
x0_s = z.real.str(185, radius=False)
y0_s = z.imag.str(105, radius=False) # scientific notation like 1.00685...e-80
# Convert exact decimal strings to exact integers scaled by 10^175
from decimal import Decimal, getcontext
getcontext().prec = 250
x0_dec = Decimal(x0_s)
y0_dec = Decimal(y0_s)
x0_int = int((x0_dec * Decimal(10)**175).to_integral_value())
y0_int = int((y0_dec * Decimal(10)**175).to_integral_value())
print(f"x0_int digits: {len(str(x0_int))}, y0_int digits: {len(str(y0_int))}")

cert = {
    "constant": "C_21b",
    "description": "de Bruijn-Newman constant of the principal Epstein zeta function of discriminant -15",
    "t0_decimal": f"0.{digits_160}",
    "t0_num": str(t0_num),
    "t0_den_pow10": t0_den_exp,
    "x0_num": str(x0_int),
    "x0_den_pow10": 175,
    "y0_num": str(y0_int),
    "y0_den_pow10": 175,
    "r_num": "1",
    "r_den_pow10": 83,
    "quadrature": {
        "U_num": U_num,
        "U_den": U_den,
        "N": N,
        "K": K,
        "v0_num": 13,
        "v0_den": 20
    },
    "previous_record_du2026": "0.30527071302430734025933741421668949936919662459971549503767384451189551146161044"
}
out_path = str(__import__("pathlib").Path(__file__).resolve().with_name("cert_c21b_160d.json"))
with open(out_path, "w") as f:
    json.dump(cert, f, indent=2)
print(f"Wrote {out_path} in {time.time()-t_start:.2f}s")
