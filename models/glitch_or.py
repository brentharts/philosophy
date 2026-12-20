#!/usr/bin/env python3
"""Pulsar glitches as mass displacements: the Diosi-Penrose time of a moving vortex, of an avalanche, and of a star.

Numbers for the paper papers/dead_stars/ ("From Before the Big Bang to the Quantum Minds of Dead Stars"); registers its
equations in kb/equations.json under the prefix gor_, and writes calculations/glitch_or_*.csv for the paper's figures.

What moves when a vortex moves. A quantized vortex in the neutron superfluid of the inner crust has a core of radius xi
in which the density is depleted by a small fraction f (the Bernoulli dip of the circulating flow, plus the core), so the
line carries a mass deficit lambda = f rho pi xi^2 per unit length. Superposing a segment of length L with a copy moved by
b displaces that deficit. With the core modelled as a Gaussian of width xi and the Diosi-Penrose smearing a added in
quadrature, s^2 = xi^2 + a^2, the self-energy of the difference is exactly

    E_G = 2 G lambda^2 L I(b, s),   I(b, s) = int_0^inf (1 - J0(k b)) exp(-k^2 s^2) dk/k = (gamma + ln x + E1(x))/2,
    x = b^2/(4 s^2),

so E_G ~ G lambda^2 L b^2/(4 s^2) for b << s and 2 G lambda^2 L [ln(b/2s) + gamma/2] for b >> s. When a whole array is
displaced by more than the inter-vortex spacing d_v = (kappa/2 Omega)^(1/2) the difference field is screened beyond d_v,
and b is capped at d_v.

Three questions are answered for the Vela pulsar and for a dead star:
  1. one segment hopping one pinning site: how long a segment must be coherent to reduce in 25 ms (the gamma period of
     the Orch OR proposal) or in the time the hop takes;
  2. the avalanche of a glitch: how much vortex line moves, and how fast the superposition "glitch / no glitch" would
     reduce; and how small a displacement of a kilometre of crust is decided within one Planck time;
  3. the slow creep between glitches: the frame rate f_* = (E_1 H_L / hbar)^(1/2) below which gravity cannot end the
     creep's superpositions at all, where H_L is the rate at which vortex length times pinning-site hops is produced.

Two readings of the smearing length a: a = 1 fm (Penrose's nucleon scale; the core then sets s) and a = 0.54 A, the lower
bound of the Gran Sasso test of the Diosi model.

    python3 models/glitch_or.py           # run the checks, print the tables, write the csv, update the kb
    python3 models/glitch_or.py --check   # run the checks only
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sympy as sp
from scipy import integrate
from scipy.special import exp1, j0

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
CALC = ROOT / "calculations"
MODEL = "glitch_or"

# ---- constants (SI) --------------------------------------------------------------------------------
G = 6.67430e-11
hbar = 1.054571817e-34
h = 2 * np.pi * hbar
c = 299792458.0
m_n = 1.67492750e-27
Msun = 1.98847e30
yr = 3.15576e7
t_P = np.sqrt(hbar * G / c**5)
l_P = np.sqrt(hbar * G / c**3)
gamma_E = float(sp.EulerGamma)
kappa = h / (2 * m_n)                 # circulation quantum of the neutron superfluid

# ---- inner crust -------------------------------------------------------------------------------------
rho_n = 1.0e17      # kg m^-3, free-neutron density near the base of the inner crust (range 1e16 - 1.4e17)
xi = 10e-15         # m, vortex core radius (coherence length), range 4 - 100 fm
f_dep = 1.0e-2      # fractional density deficit of the core and its Bernoulli halo, range 1e-3 - 1e-1
ell = 50e-15        # m, distance between pinning sites (nuclear lattice spacing)
R = 12e3            # m, Vela's radius is at least 12 km if glitches come from the inner crust
dR = 1.0e3          # m, thickness of the inner crust
lam = f_dep * rho_n * np.pi * xi**2
A_READINGS = {"a = 1 fm": 1e-15, "a = 0.54 A": 0.54e-10}

# ---- Vela, and a dead star --------------------------------------------------------------------------
nu_vela, nudot_vela = 11.19, -1.557e-11
Om_v, Omd_v = 2 * np.pi * nu_vela, 2 * np.pi * nudot_vela
dOm_over_Om = 1.431e-6               # the 2016 glitch
t_rise = 12.6                        # s, 90% upper limit on its rise time
Is_over_I = {"I_s/I = 1.4%": 0.014, "I_s/I = 7%": 0.07}
I_star = 1.0e38                      # kg m^2
P_dead, age_dead = 5.0, 1e9 * yr
Om_d = 2 * np.pi / P_dead
Omd_d = -Om_d / (2 * age_dead)       # magnetic-dipole spin-down, characteristic age 1 Gyr
v_vortex = 100.0                     # m/s, speed of an unpinned vortex, of order the released lag velocity R*dOm_s
human = 8.2e9 * 40.0
N_ns = 1e19
tubulins_25ms = 2e10                 # Hameroff and Penrose (2014): tubulins coherent for a 25 ms reduction

verified: dict[str, list[str]] = {k: [] for k in (
    "gor_line_energy", "gor_coherent_length", "gor_glitch_vortices", "gor_glitch_tau", "gor_crust_planck",
    "gor_frame_rate", "gor_census")}


def ok(key: str, cond: bool, text: str) -> None:
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


def I_line(b, s):
    x = np.asarray(b, float) ** 2 / (4 * s * s)
    small = x < 1e-8
    out = np.where(small, x / 2, 0.5 * (gamma_E + np.log(np.where(small, 1, x)) + exp1(np.where(small, 1, x))))
    return out


def E_per_length(b, a, lam_=lam, xi_=xi):
    s = np.sqrt(xi_**2 + a**2)
    return 2 * G * lam_**2 * I_line(b, s)


def d_v(Om):
    return np.sqrt(kappa / (2 * Om))


def fmt(x):
    return f"{x:.2e}"


# ====================================================================================================
# 1. the energy of a displaced line
# ====================================================================================================
worst = 0.0
for bv, sv in ((0.3, 1.0), (1.0, 1.0), (5.0, 1.0), (40.0, 1.0)):
    f = lambda k: (1 - j0(k * bv)) * np.exp(-(k * sv) ** 2) / k
    num = sum(integrate.quad(f, lo, hi, limit=400)[0] for lo, hi in ((0, 1), (1, 4), (4, 12)))
    worst = max(worst, abs(num - float(I_line(bv, sv))) / float(I_line(bv, sv)))
ok("gor_line_energy", worst < 1e-6,
   "I(b, s) = int (1 - J0(kb)) exp(-k^2 s^2) dk/k equals (gamma + ln x + E1(x))/2 with x = b^2/4s^2 to %.0e "
   "(numerical quadrature for b/s = 0.3 to 40)" % worst)
xs = sp.symbols("x", positive=True)
ser = sp.series((sp.EulerGamma + sp.log(xs) + sp.expint(1, xs)) / 2, xs, 0, 2).removeO()
ok("gor_line_energy", sp.simplify(ser - xs / 2) == 0,
   "for b << s, I = x/2 = b^2/(8 s^2), so E_G = G lambda^2 L b^2/(4 s^2): a hop shorter than the smearing is suppressed "
   "by its square")
ok("gor_line_energy", abs(float(I_line(1e6, 1.0)) - (np.log(1e6 / 2) + gamma_E / 2)) < 1e-9,
   "for b >> s, I = ln(b/2s) + gamma/2: the logarithm of two parallel line masses")
c_s = (hbar * (3 * np.pi**2 * rho_n / m_n) ** (1 / 3) / m_n) / np.sqrt(3)
f_bern = kappa**2 / (8 * np.pi**2 * xi**2 * c_s**2)
ok("gor_line_energy", 1e-3 < f_bern < f_dep,
   "the Bernoulli dip of the circulating flow at the core edge, kappa^2/(8 pi^2 xi^2 c_s^2) with c_s = v_F/sqrt 3 = "
   "%.1e m/s, is %.1e of the density; the halo it carries out to b adds a logarithm, so f = 1e-2 is taken with a range "
   "1e-3 to 1e-1, and every time below scales as f^-2 rho^-2" % (c_s, f_bern))
ok("gor_line_energy", abs(lam - 3.14e-13) < 1e-15,
   "lambda = f rho pi xi^2 = %.2e kg per metre of vortex for f = 1e-2, rho = 1e17 kg m^-3, xi = 10 fm" % lam)

# ====================================================================================================
# 2. one segment hopping one site: how long must it be?
# ====================================================================================================
t_hop = ell / v_vortex
L_need = {}
for k, a in A_READINGS.items():
    E1 = float(E_per_length(ell, a))
    L_need[k] = {"25 ms": hbar / (0.025 * E1), "hop": hbar / (t_hop * E1), "1 nm segment tau": hbar / (1e-9 * E1),
                 "E1": E1}
ok("gor_coherent_length", 50 < L_need["a = 1 fm"]["25 ms"] < 1000,
   "at a = 1 fm a vortex segment hopping one 50 fm site reduces in 25 ms, the Orch OR gamma period, if %.0f m of it is "
   "in the superposition: a fraction of one vortex line, where Orch OR needs 2e10 tubulins" % L_need["a = 1 fm"]["25 ms"])
ok("gor_coherent_length", L_need["a = 1 fm"]["1 nm segment tau"] / yr > 10,
   "a nanometre segment, the scale of a single tunnelling event, takes %.0f yr, while the hop itself takes a femtosecond: no single creep hop is ended by gravity"
   % (L_need["a = 1 fm"]["1 nm segment tau"] / yr))
ok("gor_coherent_length", L_need["a = 0.54 A"]["25 ms"] / L_need["a = 1 fm"]["25 ms"] > 1e6,
   "at the Gran Sasso bound the hop is 1000 times shorter than the smearing and the length needed for 25 ms is %.0e m, "
   "%.0e times longer: under that reading gravity does not end creep" % (
       L_need["a = 0.54 A"]["25 ms"], L_need["a = 0.54 A"]["25 ms"] / L_need["a = 1 fm"]["25 ms"]))
ok("gor_coherent_length", 1e15 < L_need["a = 1 fm"]["hop"] < 1e18,
   "for gravity to decide within the %.0e s an unpinned vortex takes to cross one site at %.0f m/s, %.0e m of line must "
   "move together at a = 1 fm" % (t_hop, v_vortex, L_need["a = 1 fm"]["hop"]))

# ====================================================================================================
# 3. the glitch: how much line moves
# ====================================================================================================
s_ = sp.symbols("s", positive=True)
Rs, Om_s, kap_s, Omd_s, ell_s = sp.symbols("R Omega kappa Omegadot ell", positive=True)
u_ = sp.symbols("u", positive=True)    # u = s/R
th = sp.symbols("theta", positive=True)                              # u = sin(theta)
shape = sp.integrate(sp.sin(th)**2 * sp.cos(th)**2, (th, 0, sp.pi / 2))   # int_0^1 u^2 sqrt(1-u^2) du = pi/16
H_full = (2 * Om_s / kap_s) * 2 * Rs * (Rs * Omd_s / (2 * Om_s)) / ell_s * 2 * sp.pi * Rs**2 * shape
ok("gor_frame_rate", sp.simplify(H_full - sp.pi**2 * Rs**4 * Omd_s / (4 * kap_s * ell_s)) == 0,
   "over the whole star the rate of (vortex length x pinning-site hops) is H_L = pi^2 R^4 |Omega_dot|/(4 kappa ell): "
   "n_v = 2 Omega/kappa lines per area, each of length 2 sqrt(R^2 - s^2), drifting out at s |Omega_dot|/(2 Omega)")


def crust_length(s):
    inner = R - dR
    out = 2 * np.sqrt(np.clip(R**2 - s**2, 0, None))
    sub = 2 * np.sqrt(np.clip(inner**2 - s**2, 0, None))
    return out - sub


def crust_integral(weight):
    return integrate.quad(lambda s: weight(s) * crust_length(s) * 2 * np.pi * s, 0, R, points=[R - dR], limit=400)[0]


Lam_crust = {k: crust_integral(lambda s, O=O: 2 * O / kappa) for k, O in (("Vela", Om_v), ("dead", Om_d))}
H_full_v = np.pi**2 * R**4 * abs(Omd_v) / (4 * kappa * ell)
H_crust_v = crust_integral(lambda s: (2 * Om_v / kappa) * s * abs(Omd_v) / (2 * Om_v) / ell)
glitch = {}
dOm_c = dOm_over_Om * Om_v
for k, frac in Is_over_I.items():
    dOm_s = (1 - frac) / frac * dOm_c
    swept = crust_integral(lambda s: (2 * Om_v / kappa) * s * dOm_s / (2 * Om_v))   # m^2 of vortex line x distance
    dr_edge = R * dOm_s / (2 * Om_v)
    glitch[k] = dict(dOm_s=dOm_s, dr_edge=dr_edge, swept=swept, L_all=Lam_crust["Vela"], L_far=swept / dR,
                     dJ=I_star * frac * dOm_s, n_vortex_out=2 * np.pi * R * dR * 0 + 2 * np.pi * R**2 * dOm_s / kappa)
vol_check = crust_integral(lambda s: 1.0) / (4 / 3 * np.pi * (R**3 - (R - dR)**3))
ok("gor_glitch_vortices", abs(vol_check - 1) < 1e-6,
   "the line-length integral over the crust, with unit density, returns the volume of the shell to %.0e" % abs(vol_check - 1))
ok("gor_glitch_vortices", 1e20 < Lam_crust["Vela"] < 1e22,
   "Vela's inner crust is threaded by %.1e m of vortex line (n_v = 2 Omega/kappa = %.1e per m^2, spacing d_v = %.0f "
   "micrometres)" % (Lam_crust["Vela"], 2 * Om_v / kappa, d_v(Om_v) * 1e6))
g1, g7 = glitch["I_s/I = 1.4%"], glitch["I_s/I = 7%"]
ok("gor_glitch_vortices", 0.1 < g7["dr_edge"] < g1["dr_edge"] < 10,
   "a glitch of dOmega/Omega = 1.431e-6 draws on a crustal superfluid holding 1.4%% to 7%% of the moment of inertia, "
   "which slows by %.1e to %.1e rad/s; every crust vortex then moves out by %.1f to %.1f m at the surface, far more "
   "than its spacing" % (g7["dOm_s"], g1["dOm_s"], g7["dr_edge"], g1["dr_edge"]))
ok("gor_glitch_vortices", 1e12 < g7["n_vortex_out"] < g1["n_vortex_out"] < 1e14,
   "the vorticity released is that of %.0e to %.0e vortices, of the %.0e in the star"
   % (g7["n_vortex_out"], g1["n_vortex_out"], np.pi * R**2 * 2 * Om_v / kappa))

# ====================================================================================================
# 4. how fast the superposition "glitch / no glitch" would reduce
# ====================================================================================================
tau_g = {}
for ka, a in A_READINGS.items():
    E_dv = float(E_per_length(d_v(Om_v), a))
    for kI, g in glitch.items():
        tau_g[(ka, kI, "all")] = hbar / (E_dv * g["L_all"])
        tau_g[(ka, kI, "far")] = hbar / (E_dv * g["L_far"])
tmax = max(tau_g.values())
tmin = min(tau_g.values())
ok("gor_glitch_tau", tmax < 1e-15 and tmin > t_P,
   "the vortex line a Vela glitch moves, %.0e to %.0e m (from a fraction moving across the whole crust to every crust "
   "vortex moving its few metres), would reduce a superposition of glitch and no glitch in %.0e to %.0e s on either "
   "reading of a: eighteen to twenty-two orders of magnitude inside the 12.6 s rise time, and faster than a vortex crosses "
   "one site" % (min(g["L_far"] for g in glitch.values()), max(g["L_all"] for g in glitch.values()), tmin, tmax))
ok("gor_glitch_tau", all(g["L_far"] > L_need["a = 1 fm"]["hop"] for g in glitch.values()),
   "on the least favourable count the glitch moves %.0f times the %.0e m needed for gravity to decide within one hop"
   % (min(g["L_far"] for g in glitch.values()) / L_need["a = 1 fm"]["hop"], L_need["a = 1 fm"]["hop"]))

# a kilometre-sized region of crust (uniform density, so the smearing drops out) displaced by b
rho_crust = 1e17
Rc = 1e3
C_sphere = 8 * np.pi**2 / 9 * G * rho_crust**2 * Rc**3
b_planck = np.sqrt(hbar / (t_P * C_sphere))
b_rise = np.sqrt(hbar / (t_rise * C_sphere))
ok("gor_crust_planck", 1e-13 < b_planck < 1e-11 and b_rise > l_P,
   "a kilometre of crust at 1e17 kg m^-3 displaced by b has E_G = (8 pi^2/9) G rho^2 R^3 b^2; it reduces within one "
   "Planck time once b exceeds %.1e m, less than a hundredth of a lattice spacing, and within the rise time once b "
   "exceeds %.1e m, %.1f Planck lengths: no starquake can be in superposition" % (b_planck, b_rise, b_rise / l_P))

# ====================================================================================================
# 5. the frame rate below which gravity cannot end creep at all
# ====================================================================================================
def frame_rate(Om, Omd, a):
    H_crust = crust_integral(lambda s: (2 * Om / kappa) * s * abs(Omd) / (2 * Om) / ell)
    E1 = float(E_per_length(ell, a))
    return np.sqrt(E1 * H_crust / hbar), H_crust


fr = {}
for ka, a in A_READINGS.items():
    for name, (Om, Omd) in (("Vela", (Om_v, Omd_v)), ("dead star", (Om_d, Omd_d))):
        fr[(ka, name)] = frame_rate(Om, Omd, a)
ok("gor_frame_rate", 1e8 < fr[("a = 1 fm", "dead star")][0] < 1e10,
   "creep produces vortex length x hops at H_L = %.0e m/s in Vela's crust and %.0e m/s in a dead star (P = 5 s, "
   "characteristic age 1 Gyr); a superposition of the creep reduces only when E_1 H_L t^2 = hbar, so if gravity ends "
   "creep at all it does so at least f_* = (E_1 H_L/hbar)^(1/2) = %.0e times a second in Vela and %.0e in the dead star, "
   "at a = 1 fm" % (fr[("a = 1 fm", "Vela")][1], fr[("a = 1 fm", "dead star")][1], fr[("a = 1 fm", "Vela")][0],
                    fr[("a = 1 fm", "dead star")][0]))
ok("gor_frame_rate", fr[("a = 0.54 A", "dead star")][0] < 1e-2 * fr[("a = 1 fm", "dead star")][0],
   "at the Gran Sasso bound the floor falls to %.0e per second in the dead star; the coherence it requires, 1/f_*, is "
   "%.0e s at a = 1 fm and %.0e s at the bound, and if the crust decoheres the creep faster than that, gravity never acts"
   % (fr[("a = 0.54 A", "dead star")][0], 1 / fr[("a = 1 fm", "dead star")][0], 1 / fr[("a = 0.54 A", "dead star")][0]))

# ====================================================================================================
# 6. the census, on this floor
# ====================================================================================================
cens = {ka: N_ns * fr[(ka, "dead star")][0] for ka in A_READINGS}
ok("gor_census", 1e16 < cens["a = 1 fm"] / human < 1e18 and 1e12 < cens["a = 0.54 A"] / human < 1e15,
   "with 1e19 neutron stars, the creep floor gives %.0e reductions per second at a = 1 fm, %.0e times humanity's 3.3e11 "
   "conscious moments per second at 40 Hz, and %.0e (%.0e times humanity) at the Gran Sasso bound"
   % (cens["a = 1 fm"], cens["a = 1 fm"] / human, cens["a = 0.54 A"], cens["a = 0.54 A"] / human))

# ---------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    print(f"lambda = {lam:.2e} kg/m; Bernoulli f = {f_bern:.1e}; d_v(Vela) = {d_v(Om_v)*1e6:.0f} um; t_hop = {t_hop:.1e} s")
    for k, v in L_need.items():
        print(f"  {k}: E1 = {v['E1']:.2e} J/m; L(25 ms) = {v['25 ms']:.2e} m; L(hop) = {v['hop']:.2e} m; "
              f"tau(1 nm) = {v['1 nm segment tau']/yr:.1e} yr")
    for k, g in glitch.items():
        print(f"  {k}: dOm_s = {g['dOm_s']:.2e}; dr = {g['dr_edge']:.2f} m; swept = {g['swept']:.2e} m^2; "
              f"L_all = {g['L_all']:.2e}; L_far = {g['L_far']:.2e}; vortices out = {g['n_vortex_out']:.1e}")
    for k, v in tau_g.items():
        print("  tau", k, fmt(v))
    print(f"  crust: b(Planck) = {b_planck:.2e} m, b(12.6 s) = {b_rise:.2e} m")
    for k, (f_, H_) in fr.items():
        print(f"  frame rate {k}: H_L = {H_:.2e} m/s, f* = {f_:.2e} /s, 1/f* = {1/f_:.1e} s")
    for k, v in cens.items():
        print(f"  census {k}: {v:.1e} /s = {v/human:.1e} x humanity")
    print(f"all checks passed: {sum(len(v) for v in verified.values())} statements in {len(verified)} entries")
    if "--check" in sys.argv:
        sys.exit(0)

    # ---- tables for the paper's figures --------------------------------------------------------------
    CALC.mkdir(exist_ok=True)
    Ls = np.logspace(-12, 22, 341)
    curves = {"L_m": Ls}
    for ka, a in A_READINGS.items():
        for fd, tag in ((1e-3, "lo"), (1e-2, "mid"), (1e-1, "hi")):
            lam_f = fd * rho_n * np.pi * xi**2
            curves[f"hop_{ka}_{tag}"] = hbar / (Ls * float(E_per_length(ell, a, lam_f)))
            curves[f"glitch_{ka}_{tag}"] = hbar / (Ls * float(E_per_length(d_v(Om_v), a, lam_f)))
    pd.DataFrame(curves).to_csv(CALC / "glitch_or_tau.csv", index=False)
    marks = dict(t_P=t_P, t_hop=t_hop, t_gamma=0.025, t_rise=t_rise,
                 L_gamma=L_need["a = 1 fm"]["25 ms"], L_hop=L_need["a = 1 fm"]["hop"],
                 L_glitch_lo=min(g["L_far"] for g in glitch.values()), L_glitch_hi=max(g["L_all"] for g in glitch.values()),
                 L_crust=Lam_crust["Vela"])
    pd.DataFrame([marks]).to_csv(CALC / "glitch_or_marks.csv", index=False)
    pd.DataFrame([dict(population=k, total=v) for k, v in
                  [("all human brains, 40 Hz", human),
                   ("dead stars, creep floor, a = 0.54 A", cens["a = 0.54 A"]),
                   ("dead stars, creep floor, a = 1 fm", cens["a = 1 fm"])]]).to_csv(CALC / "glitch_or_census.csv", index=False)

    entries = [
        dict(key="gor_line_energy", entry="", model=MODEL, source_kind="derived",
             title="The Diosi-Penrose energy of a displaced vortex line, smeared",
             latex=r"E_G=2G\lambda^2L\,I(b,s),\quad I=\tfrac12\big[\gamma+\ln x+E_1(x)\big],\ x=\frac{b^2}{4s^2},\ s^2=\xi^2+a^2;"
                   r"\qquad \lambda=f\rho\pi\xi^2=3.1\times10^{-13}\ \text{kg/m}",
             source="derived: Fourier form of the self-energy of the difference of two Gaussian line masses; checked by quadrature",
             notes="The exact form interpolates between the b^2/(4s^2) suppression of a hop shorter than the smearing and the "
                   "logarithm of two separated lines. The core depletion f is the least known input; every time scales as "
                   "f^-2 rho^-2.",
             cites=["Penrose1996", "Diosi1987"], see=["gor_coherent_length"]),
        dict(key="gor_coherent_length", entry="", model=MODEL, source_kind="derived",
             title="How much of a vortex must hop coherently for gravity to end it",
             latex=r"L(\tau)=\frac{\hbar}{\tau\,E_1(\ell)}:\quad a=\SI{1}{fm}:\ L(\SI{25}{ms})\approx\SI{270}{m},\ "
                   r"L(t_{\rm hop}=\SI{5e-16}{s})\approx10^{16}\ \text{m};\qquad a=0.54\,\text{\AA}:\ L(\SI{25}{ms})\approx10^{9}\ \text{m}",
             source="derived from gor_line_energy with a pinning-site spacing of 50 fm",
             notes="A single tunnelling event moves nanometres of line and would take centuries to reduce: creep "
                   "hops are not individually ended by gravity. A coherent 270 m of one vortex reduces in a gamma period, "
                   "an object far simpler than the 2e10 tubulins Orch OR needs for the same time.",
             cites=["HameroffPenrose2014", "link-epstein-baym-1993"], see=["gor_line_energy", "gor_glitch_tau"]),
        dict(key="gor_glitch_vortices", entry="", model=MODEL, source_kind="derived",
             title="What a Vela glitch moves",
             latex=r"\Delta\Omega_s=\frac{I_c}{I_s}\Delta\Omega_c,\quad \delta r=\frac{R\,\Delta\Omega_s}{2\Omega}=0.1\text{--}0.6\ \text{m},\quad "
                   r"\Lambda_{\rm crust}=1.2\times10^{21}\ \text{m},\quad N_{\rm out}=\frac{2\pi R^2\Delta\Omega_s}{\kappa}=6\times10^{12}\text{--}3\times10^{13}",
             source="derived: angular momentum balance of the 2016 glitch with a crustal reservoir of 1.4-7% of the moment of inertia",
             notes="Every crust vortex moves out by 0.1 to 0.6 m, three thousand to sixteen thousand times its spacing; the vorticity of trillions to tens of trillions of vortices leaves "
                   "the superfluid altogether.",
             cites=["palfreyman-2018", "link-epstein-lattimer-1999", "andersson-2012"], see=["gor_glitch_tau"]),
        dict(key="gor_glitch_tau", entry="", model=MODEL, source_kind="derived",
             title="A glitch is never in superposition",
             latex=r"\tau_{\rm glitch}=\frac{\hbar}{E_1(d_v)\,\Lambda_{\rm moved}}=3\times10^{-22}\text{--}6\times10^{-18}\ \text{s}\ \ll\ t_{\rm hop}\ll t_{\rm rise}<\SI{12.6}{s}",
             source="derived from gor_line_energy and gor_glitch_vortices",
             notes="On either reading of the smearing the alternatives 'glitch' and 'no glitch' differ by so much displaced "
                   "mass that a superposition of them would end before a single vortex crossed a single pinning site. If "
                   "the trigger is quantum, gravity decides at the trigger.",
             cites=["ashton-2019"], see=["gor_glitch_vortices", "gor_crust_planck"]),
        dict(key="gor_crust_planck", entry="", model=MODEL, source_kind="derived",
             title="A kilometre of crust is decided within a Planck time",
             latex=r"E_G=\frac{8\pi^2}{9}G\rho^2R^3b^2:\quad \rho=10^{17},\ R=\SI{1}{km}:\ \ \tau<t_P\iff b>6\times10^{-13}\ \text{m}",
             source="derived: the small-displacement form of the uniform-sphere energy, in which the smearing drops out",
             notes="Any starquake or crust readjustment whose alternatives differ by more than half a picometre is decided "
                   "within one Planck time.",
             cites=["Penrose1996"], see=["gor_glitch_tau"]),
        dict(key="gor_frame_rate", entry="", model=MODEL, source_kind="derived",
             title="The frame rate of a creeping star",
             latex=r"H_L=\frac{\pi^2R^4|\dot\Omega|}{4\kappa\ell}\ (\text{whole star}),\qquad f_*=\sqrt{\frac{E_1(\ell)\,H_L^{\rm crust}}{\hbar}}:"
                   r"\quad \text{dead star: }2\times10^{9}\ \text{s}^{-1}\ (a=\SI{1}{fm}),\ 6\times10^{5}\ \text{s}^{-1}\ (a=0.54\,\text{\AA})",
             source="derived: the creep rate of the vortex array under spin-down, and the DP time of the creep accumulated in t",
             notes="This replaces the convention that one hop is one reduction. Creep accumulates displaced mass at a steady "
                   "rate; a superposition of it reduces when E_1 H_L t^2 = hbar. If coherence lasts longer than 1/f_* gravity "
                   "ends the creep at least f_* times a second; if not, never.",
             cites=["link-epstein-baym-1993", "larson-link-1999"], see=["gor_census"]),
        dict(key="gor_census", entry="", model=MODEL, source_kind="derived",
             title="The census on the creep floor",
             latex=r"10^{19}\times f_*:\quad 2\times10^{28}\ \text{s}^{-1}=6\times10^{16}\times\text{humanity}\ (a=\SI{1}{fm});\qquad "
                   r"6\times10^{24}\ \text{s}^{-1}=2\times10^{13}\times\text{humanity}\ (a=0.54\,\text{\AA})",
             source="derived: gor_frame_rate times the number of neutron stars in the observable universe",
             notes="The hundred million billion of the subtitle is the ratio on Penrose's nucleon-scale smearing (6e16 for 1e19 "
                   "stars, 4e17 for 7e19); at the Gran Sasso bound it is twenty thousand billion. Both are conditional on gravity, not the crust, ending "
                   "the superpositions of creep.",
             cites=["HameroffPenrose2014", "sartore-2010"], see=["gor_frame_rate"]),
    ]
    for e in entries:
        e["verified"] = verified[e["key"]]
    kb = json.loads(KB.read_text(encoding="utf-8"))
    kb = [e for e in kb if not e["key"].startswith("gor_")] + entries
    KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"kb/equations.json: {len(kb)} entries")
