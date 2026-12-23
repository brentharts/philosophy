#!/usr/bin/env python3
"""A census of objective reduction in the present universe.

Checks and numbers for the chapter "Where It Is Happening Now" (chapters/census.tex); registers its
equations in kb/equations.json under the prefix cor_ and writes calculations/census_table.csv for
figures/fig_paper_census.py.

The chapter recomputes, in the book's own Diosi-Penrose conventions, a set of estimates that began as a
brainstorm: how long a lone particle in deep space takes to reach Penrose's threshold, how long it stays
undisturbed, which natural bodies hold enough coherent mass to reduce quickly, and how the total rate of
reductions in the observable universe compares with every human brain on Earth.

Conventions (the same as calculations/dp_phonon.py and the closure chapter):
  * a particle of mass m smeared over a Gaussian of width a, superposed with its copy displaced by d, has
        E_G(1) = G m^2 [ 1/(sqrt(pi) a) - erf(d/2a)/d ],
    which saturates at G m^2/(sqrt(pi) a) for d >> a; tau = hbar/E_G.  Three values of a: 1 fm (Penrose's
    nucleon scale), 0.05 A (the parameter-free DP model) and 0.54 A (the Gran Sasso lower bound).
  * a uniform sphere of mass M and radius R superposed with its copy displaced by b has
        E_G(b) = (G M^2/R) [ lam^2/2 - 3 lam^3/16 + lam^5/160 ],  lam = b/R <= 2,
        E_G(b) = (6/5) G M^2/R - G M^2/b,                          b >= 2R,
    with E_G ~ (8 pi^2/9) G rho^2 R^3 b^2 for b << R.  Smearing a uniform density leaves it uniform, so this
    does not depend on a: nuclear-density matter is the one case where the Gran Sasso bound drops out.

    python3 models/census_or.py           # run the checks, print the tables, update the kb and the csv
    python3 models/census_or.py --check   # run the checks only
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sympy as sp
from scipy import integrate
from scipy.special import erf, zeta

ROOT = Path(__file__).resolve().parent.parent
KB = ROOT / "kb" / "equations.json"
CSV = ROOT / "calculations" / "census_table.csv"
MODEL = "census_or"

# ---- constants (SI) --------------------------------------------------------------------------------
G = 6.67430e-11
hbar = 1.054571817e-34
h = 2 * np.pi * hbar
c = 299792458.0
kB = 1.380649e-23
u = 1.66053907e-27
m_e = 9.1093837e-31
m_N = 1.67262192e-27            # proton
m_C = 12 * u
sigma_T = 6.6524587e-29         # Thomson cross-section of the electron
T_cmb = 2.7255
yr = 3.15576e7
Gyr = 1e9 * yr
Msun = 1.98847e30
rho_cfl = 4.1e17                # kg m^-3, the closure chapter's CFL matter at B^{1/4} = 145 MeV
kappa_n = h / (2 * 1.67492750e-27)   # circulation quantum of the neutron superfluid, h/2m_n
SIGMAS = {"1 fm": 1e-15, "0.05 A": 0.05e-10, "0.54 A": 0.54e-10}

verified: dict[str, list[str]] = {k: [] for k in (
    "cor_particle_time", "cor_cmb_rate", "cor_thermal_photons", "cor_sphere", "cor_breathing",
    "cor_line_pair", "cor_vortex_hops", "cor_census")}


def ok(key: str, cond: bool, text: str) -> None:
    assert cond, f"{key}: FAILED: {text}"
    verified[key].append(text)


def EG_particle(m, d, a):
    """DP self-energy of a Gaussian mass m of width a superposed with its copy displaced by d."""
    with np.errstate(divide="ignore", invalid="ignore"):
        mutual = np.where(d > 0, erf(d / (2 * a)) / d, 1 / (np.sqrt(np.pi) * a))
    return G * m * m * (1 / (np.sqrt(np.pi) * a) - mutual)


def tau_sat(m, a, N=1):
    """Fastest DP reduction for N particles of mass m each fully separated from its copy."""
    return hbar / (N * G * m * m / (np.sqrt(np.pi) * a))


def EG_sphere(M, R, b):
    lam = np.asarray(b, dtype=float) / R
    inside = (G * M * M / R) * (lam**2 / 2 - 3 * lam**3 / 16 + lam**5 / 160)
    outside = 1.2 * G * M * M / R - G * M * M / np.maximum(b, 1e-300)
    return np.where(lam <= 2, inside, outside)


def fmt(x):
    return f"{x:.2e}"


# ====================================================================================================
# 1. The lone particle: whose 33 million years?
# ====================================================================================================
a_fm = SIGMAS["1 fm"]
tau_e = {k: tau_sat(m_e, a) for k, a in SIGMAS.items()}
tau_p = {k: tau_sat(m_N, a) for k, a in SIGMAS.items()}
ok("cor_particle_time", abs(tau_p["1 fm"] / yr - 3.2e7) < 0.4e7,
   "a nucleon smeared over 1 fm and fully separated from its copy: tau = hbar sqrt(pi) a / (G m_N^2) = "
   f"{fmt(tau_p['1 fm'])} s = {tau_p['1 fm']/yr:.1e} yr, the 'thirty-three million years' of the brainstorm")
ok("cor_particle_time", tau_e["1 fm"] / tau_p["1 fm"] > 3e6,
   f"an electron on the same assumptions takes (m_N/m_e)^2 = {(m_N/m_e)**2:.2e} times longer: "
   f"{tau_e['1 fm']/yr:.1e} yr at a = 1 fm, {tau_e['0.54 A']/yr:.1e} yr at the Gran Sasso bound")
ok("cor_particle_time", tau_p["0.54 A"] / tau_p["1 fm"] == SIGMAS["0.54 A"] / SIGMAS["1 fm"],
   f"at the Gran Sasso bound the nucleon's time is {tau_p['0.54 A']/yr:.1e} yr, {SIGMAS['0.54 A']/1e-15:.1e} "
   "times longer: a hundred ages of the universe")
# a spin superposition displaces no mass
ok("cor_particle_time", float(EG_particle(m_e, np.array(0.0), a_fm)) == 0.0,
   "a superposition of two spin states of the same electron displaces no mass: E_G = 0 and tau is infinite; "
   "the coherence that crystal defects protect is of the wrong kind for objective reduction")

# ====================================================================================================
# 2. How long a free particle stays undisturbed: the CMB, and colder cavities
# ====================================================================================================
def n_photons(T):
    """Number density of blackbody photons at temperature T."""
    return 16 * np.pi * zeta(3) * (kB * T / (h * c))**3


n_cmb = n_photons(T_cmb)
Gamma_e = n_cmb * sigma_T * c
Gamma_p = n_cmb * sigma_T * (m_e / m_N)**2 * c
ok("cor_cmb_rate", abs(n_cmb / 1e6 - 411) < 2,
   f"n_gamma(2.7255 K) = 16 pi zeta(3) (kT/hc)^3 = {n_cmb/1e6:.0f} cm^-3")
ok("cor_cmb_rate", abs(1 / Gamma_e / yr - 3870) < 60,
   f"a free electron Thomson-scatters a CMB photon every 1/(n sigma_T c) = {1/Gamma_e/yr:.0f} yr, "
   f"and expects {Gamma_e*tau_p['1 fm']:.0f} hits in the nucleon's 3.2e7 yr: survival exp(-{Gamma_e*tau_p['1 fm']:.0f})")
ok("cor_cmb_rate", 1 / Gamma_p / yr > 1e10,
   f"a free proton, with the cross-section scaled by (m_e/m_p)^2, scatters one every {1/Gamma_p/yr:.1e} yr: "
   f"it expects {Gamma_p*tau_p['1 fm']:.1e} hits in 3.2e7 yr and is not disturbed by the CMB at all")
# cavity walls at T: survival of an electron for the nucleon's time
cav = {}
for T in (T_cmb, 0.1, 0.01, 0.001):
    hits = n_photons(T) * sigma_T * c * tau_p["1 fm"]
    cav[T] = (n_photons(T) / 1e6, hits, np.exp(-hits))
ok("cor_thermal_photons", abs(cav[0.1][1] - 0.42) < 0.05 and cav[0.01][2] > 0.999,
   "inside walls at 0.1 K an electron expects %.2f hits in 3.2e7 yr (survival %.0f%%); at 0.01 K %.1e (%.3f%%)"
   % (cav[0.1][1], 100 * cav[0.1][2], cav[0.01][1], 100 * cav[0.01][2]))
# when will the CMB be that cold?  flat LCDM, a(t) = (Om/OL)^(1/3) sinh^(2/3)(3/2 H0 sqrt(OL) t)
H0 = 67.4e3 / 3.0857e22
Om, OL = 0.315, 0.685
t_now = 2 / (3 * H0 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / Om))
def t_of_T(T):
    a = T_cmb / T
    return 2 / (3 * H0 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / Om) * a**1.5)
future = {T: (t_of_T(T) - t_now) / Gyr for T in (1.0, 0.1, 0.01)}
ok("cor_thermal_photons", abs(t_now / Gyr - 13.8) < 0.2 and 50 < future[0.1] < 70 and 90 < future[0.01] < 120,
   "in flat LambdaCDM (H0 = 67.4, Omega_m = 0.315) the CMB reaches 1 K %.0f Gyr from now, 0.1 K %.0f Gyr, "
   "0.01 K %.0f Gyr; nothing left to itself in the present universe is colder than 2.7 K" % tuple(future.values()))

# ====================================================================================================
# 3. The uniform sphere: the DP energy of nuclear-density matter does not depend on a
# ====================================================================================================
lam, GG, M, R, b = sp.symbols("lambda G M R b", positive=True)
EG_in = GG * M**2 / R * (lam**2 / 2 - sp.Rational(3, 16) * lam**3 + lam**5 / 160)
EG_out = sp.Rational(6, 5) * GG * M**2 / R - GG * M**2 / (lam * R)
ok("cor_sphere", sp.simplify(EG_in.subs(lam, 2) - EG_out.subs(lam, 2)) == 0,
   "the overlapping and separated branches agree at b = 2R, where both equal G M^2/(2R)")
ok("cor_sphere", sp.simplify(sp.diff(EG_in, lam).subs(lam, 2) - sp.diff(EG_out, lam).subs(lam, 2)) == 0,
   "and so do their slopes: the energy is C^1 at the point of separation")
rho = sp.symbols("rho", positive=True)
small = sp.series(EG_in, lam, 0, 3).removeO().subs(M, sp.Rational(4, 3) * sp.pi * rho * R**3)
ok("cor_sphere", sp.simplify(small - sp.Rational(8, 9) * sp.pi**2 * GG * rho**2 * R**3 * (lam * R)**2) == 0,
   "for b << R, E_G = G M^2 b^2/(2R^3) = (8 pi^2/9) G rho^2 R^3 b^2: quadratic in the displacement and in the "
   "density (the brainstorm's 4 pi/3 is this coefficient to within a factor 2.1)")
ok("cor_sphere", sp.limit(EG_out, lam, sp.oo) == sp.Rational(6, 5) * GG * M**2 / R,
   "far apart, E_G -> (6/5) G M^2/R, twice the sphere's own binding energy")

# numerical check of the closed form against the double integral of the Coulomb kernel
def U_interaction(Mv, Rv, bv):
    """G int int rho1 rho2 / |x-y| for two uniform spheres whose centres are b apart (magnitude)."""
    rhov = Mv / (4 / 3 * np.pi * Rv**3)

    def phi(r):  # -potential of sphere 1 per G
        return np.where(r < Rv, Mv * (3 * Rv**2 - r**2) / (2 * Rv**3), Mv / np.maximum(r, 1e-300))

    f = lambda mu, s: 2 * np.pi * s**2 * rhov * phi(np.sqrt(s**2 + bv**2 + 2 * s * bv * mu))
    val, _ = integrate.dblquad(f, 0, Rv, -1, 1, epsabs=0, epsrel=1e-9)
    return G * val


worst = 0.0
for bv in (0.1, 0.5, 1.0, 1.9, 2.5, 4.0):
    closed = float(EG_sphere(1.0, 1.0, bv))
    direct = 2 * 0.6 * G - U_interaction(1.0, 1.0, bv)   # 2 * (3/5) G M^2/R - G int int rho1 rho2/|x-y|
    worst = max(worst, abs(closed - direct) / direct)
ok("cor_sphere", worst < 1e-6,
   f"numerical double integral of the Coulomb kernel for b/R = 0.1 to 4 agrees with the closed form to {worst:.1e}")

# the breathing mode: a thin shell of thickness 2 dR
dR = sp.symbols("delta_R", positive=True)
EG_shell = GG * (8 * sp.pi * R**2 * rho * dR)**2 / (2 * R)
ok("cor_breathing", sp.simplify(EG_shell - 32 * sp.pi**2 * GG * rho**2 * R**3 * dR**2) == 0,
   "a breathing mode whose two branches have radii R +/- dR differ by a shell of mass 8 pi R^2 rho dR, "
   "whose self-energy is G (dM)^2/(2R) = 32 pi^2 G rho^2 R^3 dR^2")

# ====================================================================================================
# 4. Strangelets: centre-of-mass superposition versus a zero-point phonon
# ====================================================================================================
rows = []
cs = c / np.sqrt(3)
for Rn in (1e-12, 1e-10, 1e-9, 1e-6):
    Mn = 4 / 3 * np.pi * Rn**3 * rho_cfl
    # (a) the whole nugget displaced by b = R/1000 and by b = 2R
    for bfrac in (1e-3, 2.0):
        tau = hbar / float(EG_sphere(Mn, Rn, bfrac * Rn))
        rows.append(dict(system="CFL nugget", R_m=Rn, M_kg=Mn, kind=f"centre of mass displaced by {bfrac:g} R",
                         a="any", tau_s=tau))
    # (b) the lowest breathing mode in its zero-point superposition |0>+|1>
    w = np.pi * cs / Rn
    dR_zp = np.sqrt(hbar / (2 * Mn * w))
    tau_zp = hbar / (32 * np.pi**2 * G * rho_cfl**2 * Rn**3 * dR_zp**2)
    rows.append(dict(system="CFL nugget", R_m=Rn, M_kg=Mn, kind="zero-point breathing mode", a="any", tau_s=tau_zp))
nug = {(r["R_m"], r["kind"]): r["tau_s"] for r in rows}
ok("cor_sphere", 1e-10 < nug[(1e-9, "centre of mass displaced by 0.001 R")] < 1e-8,
   f"a 1 nm nugget of CFL matter ({fmt(4/3*np.pi*1e-27*rho_cfl)} kg) displaced as a whole by a picometre reduces in "
   f"{fmt(nug[(1e-9, 'centre of mass displaced by 0.001 R')])} s, independently of a")
ok("cor_breathing", nug[(1e-9, "zero-point breathing mode")] > 1e7,
   f"but the zero-point superposition of its lowest breathing mode reduces in {fmt(nug[(1e-9, 'zero-point breathing mode')])} s "
   f"({nug[(1e-9, 'zero-point breathing mode')]/yr:.0f} yr): a phonon is light, a displacement is heavy, as in the cell chapter")

# ====================================================================================================
# 5. Dust grains: carbon nuclei fully separated, and the zero-point acoustic mode
# ====================================================================================================
rho_grain = 1700.0
v_grain = 3e3
def n_carbon(R):
    """Carbon nuclei in a solid grain of radius R at the density rho_grain."""
    return 4 / 3 * np.pi * R**3 * rho_grain / m_C
for Rg, N in ((0.35e-9, 60), (15e-9, n_carbon(15e-9)), (70e-9, n_carbon(70e-9)), (150e-9, n_carbon(150e-9))):
    Mg = N * m_C
    for k, a in SIGMAS.items():
        rows.append(dict(system="carbon grain", R_m=Rg, M_kg=Mg, kind="every nucleus separated from its copy (grain displaced by > a)",
                         a=k, tau_s=tau_sat(m_C, a, N)))
        w = v_grain / Rg
        x_zp = np.sqrt(hbar / (2 * Mg * w))
        rows.append(dict(system="carbon grain", R_m=Rg, M_kg=Mg, kind="zero-point acoustic mode",
                         a=k, tau_s=hbar / (N * float(EG_particle(m_C, np.array(x_zp), a)))))
g70 = {(r["a"], r["kind"]): r["tau_s"] for r in rows if r["system"] == "carbon grain" and r["R_m"] == 70e-9}
ok("cor_particle_time", 1e4 < g70[("1 fm", "every nucleus separated from its copy (grain displaced by > a)")] < 1e5
   and 1e9 < g70[("0.54 A", "every nucleus separated from its copy (grain displaced by > a)")] < 1e10,
   "a carbonaceous grain of radius 70 nm at 1700 kg m^-3 holds %.1e nuclei; displaced as a whole by more than a it "
   "reduces in %.1e s, sixteen hours, at a = 1 fm and in %.1e s, a century, at the Gran Sasso bound; its zero-point "
   "acoustic mode takes %.1e s and %.1e s" % (n_carbon(70e-9), g70[("1 fm", "every nucleus separated from its copy (grain displaced by > a)")],
                                g70[("0.54 A", "every nucleus separated from its copy (grain displaced by > a)")],
                                g70[("1 fm", "zero-point acoustic mode")], g70[("0.54 A", "zero-point acoustic mode")]))
R_heavy = (3 * 1e14 * m_C / (4 * np.pi * rho_grain)) ** (1 / 3)
ok("cor_particle_time", 6e-6 < R_heavy < 7e-6 and 1e14 * m_C / (4 / 3 * np.pi * (70e-9)**3) > 1e9,
   "1e14 carbon nuclei, which an earlier version put in a 70 nm grain, make a grain of radius %.1f micrometres; squeezed "
   "into 70 nm they would have a density of %.0e kg m^-3, that of a white dwarf"
   % (R_heavy * 1e6, 1e14 * m_C / (4 / 3 * np.pi * (70e-9)**3)))
# how fast a free grain's wavepacket spreads past a, and how fast the cloud decoheres it
Mg70 = n_carbon(70e-9) * m_C
lam_th = h / np.sqrt(2 * np.pi * Mg70 * kB * 10.0)
t_spread = {k: a * Mg70 * lam_th / hbar for k, a in SIGMAS.items()}
n_H2 = 1e11                                   # m^-3, a dense dark-cloud core
v_H2 = np.sqrt(8 * kB * 10 / (np.pi * 2 * u))
lam_H2 = h / np.sqrt(2 * np.pi * 2 * u * kB * 10)
rate_hit = n_H2 * np.pi * (70e-9)**2 * v_H2
dec = {k: rate_hit * min(1.0, (a / lam_H2)**2) for k, a in SIGMAS.items()}
ok("cor_thermal_photons", t_spread["0.54 A"] < 1e-3 and 1 / dec["0.54 A"] < 1e3 and 1 / dec["1 fm"] > 1e9,
   "a free 70 nm grain at 10 K has a thermal coherence length of %.1e m and its wavepacket spreads past 0.54 A in "
   "%.1e s; in a cloud core of 1e5 H2 cm^-3 collisions resolve a 0.54 A superposition every %.0f s but a 1 fm one "
   "only every %.1e yr (long-wavelength scatterers see a displacement only as (d/lambda)^2)"
   % (lam_th, t_spread["0.54 A"], 1 / dec["0.54 A"], 1 / dec["1 fm"] / yr))

# ====================================================================================================
# 6. Neutron stars: the energy of a hopping vortex, and how often vortices hop
# ====================================================================================================
# two parallel lines of linear mass density lambda, length L, separated by b, cores of radius xi:
# E_G = 2 G lambda^2 L ln(b/xi)  (self minus cross, each per unit length, for L >> b)
lmb, L, bb, xi, s = sp.symbols("lambda_m L b xi s", positive=True)
# potential per unit length of a line: -2 G lambda ln(r); self energy of a uniform-core line of radius xi relative
# to a cross term at distance b differs by 2 G lambda^2 L ln(b/xi) up to a constant that cancels in the difference
E_line = 2 * GG * lmb**2 * L * sp.log(bb / xi)
ok("cor_line_pair", sp.simplify(sp.diff(E_line, bb) - 2 * GG * lmb**2 * L / bb) == 0,
   "two parallel line masses of density lambda and length L >> b have E_G = 2 G lambda^2 L ln(b/xi): the "
   "derivative in b is the force per unit length between the lines, 2 G lambda^2/b, times L")
f_core, xi_v, ell = 0.02, 1e-14, 5e-14
lam_core = f_core * rho_cfl * np.pi * xi_v**2
tau_hop = lambda Lv, n=1: hbar / (2 * G * lam_core**2 * Lv * np.log(ell / xi_v) * n**2)
ok("cor_line_pair", 1 < tau_hop(1e-2) < 100,
   "a vortex core depleted by 2%% over 10 fm carries %.1e kg per metre; a centimetre of it hopping to a pinning site "
   "50 fm away reduces in %.1e s, a kilometre in %.1e s, and a bundle of n such vortices moving together n^2 times faster"
   % (lam_core, tau_hop(1e-2), tau_hop(1e3)))
# hop rate: Feynman-Onsager n_v = 2 Omega/kappa, continuity, v_r = r |Omega_dot| / (2 Omega)
Om, Omd, kap, r, Rs, lp = sp.symbols("Omega Omegadot kappa r R ell", positive=True)
n_v = 2 * Om / kap
v_r = r * Omd / (2 * Om)
hops = sp.integrate(n_v * v_r / lp * 2 * sp.pi * r, (r, 0, Rs))
ok("cor_vortex_hops", sp.simplify(hops - 2 * sp.pi * Rs**3 * Omd / (3 * kap * lp)) == 0,
   "with n_v = 2 Omega/kappa vortices per area and the outward drift v_r = r |Omega_dot|/(2 Omega) that spin-down "
   "requires, the number of pinning-site hops per second over the star is 2 pi R^3 |Omega_dot|/(3 kappa ell), "
   "independent of the spin rate")
hop_rate = lambda Omdot: float(2 * np.pi * 1e12 * Omdot / (3 * kappa_n * ell))
hops_tab = {"Vela (P = 89 ms, 11 kyr)": hop_rate(2 * np.pi / 0.089 / (1.1e4 * yr)),
            "ordinary pulsar (1 s, 10 Myr)": hop_rate(2 * np.pi / (1e7 * yr)),
            "dead star (5 s, 1 Gyr)": hop_rate(2 * np.pi / 5 / (1e9 * yr))}
ok("cor_vortex_hops", 1e22 < hops_tab["Vela (P = 89 ms, 11 kyr)"] < 1e24 and 1e15 < hops_tab["dead star (5 s, 1 Gyr)"] < 1e17,
   "for R = 10 km, kappa = h/2m_n and ell = 50 fm: Vela %.0e hops per second, a 1 s pulsar of age 10 Myr %.0e, "
   "a 5 s star of age 1 Gyr %.0e" % tuple(hops_tab.values()))

# ====================================================================================================
# 7. The census
# ====================================================================================================
human = 8.2e9 * 40.0
N_ns = 1e19
# Volume of the observable universe today (comoving radius 46.5 Gly = 14.26 Gpc) and the critical density (h = 0.674).
Gpc = 3.0857e25
R_obs = 14.26 * Gpc
V_obs = 4 / 3 * np.pi * R_obs**3                     # m^3
V_obs_Gpc3 = V_obs / Gpc**3
rho_crit = 1.8785e-26 * 0.674**2                      # kg m^-3
# Dust: the measured local cosmic dust density, Omega_d = 1.11e-6 (Beeston et al. 2018, GAMA/H-ATLAS, z < 0.1).
# Then two assumptions, each uncertain by a factor of ten either way: a hundredth of the dust in shielded cold cores,
# and a thousandth of that in carbon grains near 70 nm.
Omega_d = 1.11e-6
M_dust = Omega_d * rho_crit * V_obs
f_cold, f_size = 1e-2, 1e-3
N_grains = M_dust * f_cold * f_size / Mg70
N_grains_lo, N_grains_hi = N_grains / 100, N_grains * 100
# Nuggets: binary-neutron-star mergers at the GWTC-3 rate, 10 to 1700 per Gpc^3 per year (taken constant in comoving
# volume), for 10 Gyr; 100 per Gpc^3 per year as the central value. Each ejects up to ~1e-2 Msun (Bauswein et al. 2009
# find zero for some strange-matter models), 1e-3 Msun central, and the ejecta are taken fragmented to 0.1 nm, which is
# an assumption: if most of the ejecta stays in large fragments the count of 0.1 nm nuggets falls without limit.
R_bns, R_bns_lo, R_bns_hi = 100.0, 10.0, 1700.0      # Gpc^-3 yr^-1
T_merge = 1e10                                        # yr
N_mergers = R_bns * V_obs_Gpc3 * T_merge
m_ej, m_ej_hi = 1e-3, 1e-2                            # Msun
m_nugget = 4 / 3 * np.pi * 1e-30 * rho_cfl
N_nuggets = N_mergers * m_ej * Msun / m_nugget
N_nuggets_hi = N_nuggets * (R_bns_hi / R_bns) * (m_ej_hi / m_ej)
N_nuggets_lo = N_nuggets * (R_bns_lo / R_bns) * 1e-2   # ten times less ejecta and/or nine in ten not in 0.1 nm nuggets

rate_g_GS = 1 / g70[("0.54 A", "every nucleus separated from its copy (grain displaced by > a)")]
ok("cor_thermal_photons", g70[("0.54 A", "every nucleus separated from its copy (grain displaced by > a)")] * dec["0.54 A"] > 1e7
   and g70[("1 fm", "every nucleus separated from its copy (grain displaced by > a)")] * dec["1 fm"] < 1e-5,
   "so at the Gran Sasso bound the gas resolves the superposition %.0e times faster than gravity would, while at a = 1 fm "
   "gravity is %.0e times faster than the gas"
   % (g70[("0.54 A", "every nucleus separated from its copy (grain displaced by > a)")] * dec["0.54 A"],
      1 / (g70[("1 fm", "every nucleus separated from its copy (grain displaced by > a)")] * dec["1 fm"])))
rate_g_P = 1 / g70[("1 fm", "every nucleus separated from its copy (grain displaced by > a)")]
rate_nug = 1 / nug[(1e-10, "centre of mass displaced by 0.001 R")]
census = {
    "all human brains, 40 Hz": (8.2e9, 40.0, human),
    "dark-cloud carbon grains, a = 0.54 A": (N_grains, rate_g_GS, None),
    "dark-cloud carbon grains, a = 1 fm": (N_grains, rate_g_P, None),
    "0.1 nm CFL nuggets, if strange matter is stable": (N_nuggets, rate_nug, None),
    "the closure chapter's mind: 10^14 patches at 10^21 Hz": (1.0, 1e35, None),
}
census = {k: (n, f, n * f if tot is None else tot) for k, (n, f, tot) in census.items()}
ranges = {
    "dark-cloud carbon grains, a = 0.54 A": (N_grains_lo * rate_g_GS, N_grains_hi * rate_g_GS),
    "dark-cloud carbon grains, a = 1 fm": (N_grains_lo * rate_g_P, N_grains_hi * rate_g_P),
    "0.1 nm CFL nuggets, if strange matter is stable": (N_nuggets_lo * rate_nug, N_nuggets_hi * rate_nug),
}
ok("cor_census", 3e48 < M_dust < 4e48,
   "the observable universe (comoving radius 14.3 Gpc, %.1e m^3) at the measured local dust density Omega_d = 1.11e-6 "
   "holds %.1e kg of dust; with a hundredth of it in shielded cold cores and a thousandth of that in 70 nm carbon "
   "grains, assumptions each uncertain tenfold either way, that is %.0e grains (%.0e to %.0e)"
   % (V_obs, M_dust, N_grains, N_grains_lo, N_grains_hi))
g_gs, g_p = census["dark-cloud carbon grains, a = 0.54 A"][2], census["dark-cloud carbon grains, a = 1 fm"][2]
ok("cor_census", g_gs / human > 1e37,
   "a grain's rate and its mass both go as its number of nuclei, so the total depends on the mass of dust and not on the "
   "size of the grains: they would reduce %.0e times per second at the Gran Sasso bound (range %.0e to %.0e) and %.0e at a = 1 fm: on "
   "either reading, and across the range, the dust outnumbers humanity by %.0f to %.0f orders of magnitude"
   % (g_gs, *ranges["dark-cloud carbon grains, a = 0.54 A"], g_p,
      np.log10(ranges["dark-cloud carbon grains, a = 0.54 A"][0] / human),
      np.log10(ranges["dark-cloud carbon grains, a = 1 fm"][1] / human)))
nn = census["0.1 nm CFL nuggets, if strange matter is stable"][2]
ok("cor_census", 1e15 < N_mergers < 1e17,
   "binary-neutron-star mergers at the GWTC-3 rate, 10 to 1700 per Gpc^3 per year, over 10 Gyr in %.1e Gpc^3 number "
   "%.0e to %.0e (%.0e at 100); with 1e-3 Msun of strange matter each in 0.1 nm nuggets, %.0e nuggets reducing %.0e "
   "times a second in all, range %.0e to %.0e, and zero if strange matter is unstable or stays in large fragments"
   % (V_obs_Gpc3, N_mergers * R_bns_lo / R_bns, N_mergers * R_bns_hi / R_bns, N_mergers, N_nuggets, nn,
      *ranges["0.1 nm CFL nuggets, if strange matter is stable"]))
floor = None
gc = CALC / "glitch_or_census.csv" if "CALC" in globals() else ROOT / "calculations" / "glitch_or_census.csv"
if gc.exists():
    gcs = pd.read_csv(gc).set_index("population")["total"]
    floor = (gcs["dead stars, creep floor, a = 0.54 A"], gcs["dead stars, creep floor, a = 1 fm"])
    mind = census["the closure chapter's mind: 10^14 patches at 10^21 Hz"][2]
    ok("cor_census", mind / floor[1] > 1e6,
       "the thought experiment's single mind, 1e14 coherent patches at 1e21 Hz or 1e35 per second, outruns all 1e19 "
       "neutron stars at the creep floor (%.0e at a = 1 fm, %.0e at the Gran Sasso bound) by %.0f to %.0f orders of "
       "magnitude: counting every vortex hop as a reduction once made the two equal, and single hops are not ended by "
       "gravity (gor_coherent_length)" % (floor[1], floor[0], np.log10(mind / floor[1]), np.log10(mind / floor[0])))

# ---------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    print("\n== whose thirty-three million years ==")
    for k in SIGMAS:
        print(f"  a = {k:7s}  electron {tau_e[k]/yr:.1e} yr   nucleon {tau_p[k]/yr:.1e} yr")
    print("\n== photons ==")
    print(f"  n_cmb = {n_cmb/1e6:.0f} cm^-3; electron hit every {1/Gamma_e/yr:.0f} yr; proton every {1/Gamma_p/yr:.1e} yr")
    for T, (n, hits, surv) in cav.items():
        print(f"  walls at {T:6.3f} K: {n:.1e} cm^-3, {hits:.2e} hits in 3.2e7 yr, survival {surv:.6f}")
    print("  CMB reaches " + ", ".join(f"{T} K in {t:.0f} Gyr" for T, t in future.items()))
    print("\n== bodies ==")
    df = pd.DataFrame(rows)
    with pd.option_context("display.width", 200, "display.max_rows", 100):
        print(df.to_string(index=False, formatters={"R_m": fmt, "M_kg": fmt, "tau_s": fmt}))
    print("\n== vortices ==")
    for Lv in (1e-2, 1.0, 1e3):
        print(f"  L = {Lv:.0e} m: tau = {tau_hop(Lv):.1e} s (n = 1), {tau_hop(Lv, 1e6):.1e} s (n = 1e6)")
    for k, v in hops_tab.items():
        print(f"  {k}: {v:.1e} hops/s")
    print("\n== census (count, rate each, total per second, ratio to humanity) ==")
    for k, (n, f, tot) in census.items():
        print(f"  {k:55s} {n:9.1e} x {f:9.1e} = {tot:9.1e}  ({tot/human:9.1e})")
    print(f"\nall checks passed: {sum(len(v) for v in verified.values())} statements in {len(verified)} entries")
    if "--check" in sys.argv:
        sys.exit(0)
    CSV.parent.mkdir(exist_ok=True)
    df.to_csv(CSV, index=False)
    cens = pd.DataFrame([dict(population=k, count=n, rate_each=f, total=tot, total_lo=ranges.get(k, (tot, tot))[0],
                              total_hi=ranges.get(k, (tot, tot))[1]) for k, (n, f, tot) in census.items()])
    cens.to_csv(CSV.with_name("census_populations.csv"), index=False)

    entries = [
        dict(key="cor_particle_time", entry="", model=MODEL, source_kind="derived",
             title="Whose thirty-three million years: the reduction time of a lone particle",
             latex=r"\tau=\frac{\hbar\sqrt\pi\,a}{Gm^2}:\quad m_N,\ a=\SI{1}{fm}:\ 3.2\times10^{7}\ \text{yr};\qquad "
                   r"m_e:\ 1.1\times10^{14}\ \text{yr};\qquad a=0.54\,\text{\AA}:\ \times5.4\times10^{4}",
             source="derived: the saturated Diosi-Penrose self-energy of one smeared particle, as in calculations/dp_phonon.py",
             notes="The figure of tens of millions of years that circulates for 'a single electron' is Penrose's figure for "
                   "a nucleon smeared over its own radius. An electron, lighter by 1836, takes 3.4 million times longer. "
                   "At the smearing length the Gran Sasso test allows, even the nucleon takes a hundred ages of the "
                   "universe. A spin superposition displaces no mass and never reduces.",
             cites=["Penrose1996", "Diosi1987", "Donadi2021"], see=["cor_sphere"]),
        dict(key="cor_cmb_rate", entry="", model=MODEL, source_kind="textbook",
             title="How often a free particle in deep space meets a photon of the microwave background",
             latex=r"\Gamma=n_\gamma\sigma_T c,\qquad n_\gamma=16\pi\zeta(3)\Big(\frac{k_BT}{hc}\Big)^3=411\ \text{cm}^{-3}:\quad "
                   r"\Gamma_e^{-1}=3.9\times10^{3}\ \text{yr},\quad \Gamma_p^{-1}=1.3\times10^{10}\ \text{yr}",
             source="textbook: the Thomson cross-section and the blackbody photon density; Rybicki and Lightman",
             notes="An electron is struck every four thousand years and cannot last the nucleon's thirty-three million; "
                   "the nucleon itself, whose cross-section is smaller by (m_e/m_p)^2, is struck once in ten billion years "
                   "and is not disturbed by the background at all. The particle that owns the long reduction time is "
                   "the one that survives.",
             cites=["rybicki-lightman"], see=["cor_thermal_photons"]),
        dict(key="cor_thermal_photons", entry="", model=MODEL, source_kind="derived",
             title="Colder walls, and when the universe will supply them",
             latex=r"n_\gamma\propto T^3:\ \ \text{hits in }3.2\times10^{7}\text{ yr}=8.2\times10^{3}\,(T/2.7\,\text{K})^3;\qquad "
                   r"T_{\rm CMB}=0.1\,\text{K at }t_0+60\ \text{Gyr},\ 0.01\,\text{K at }t_0+100\ \text{Gyr}",
             source="derived: blackbody scaling; flat Lambda-CDM with H_0 = 67.4 and Omega_m = 0.315",
             notes="Inside walls at 0.1 K a free electron expects 0.4 hits in the nucleon's time; at 0.01 K, 0.0004. But "
                   "nothing left to itself in the present universe is colder than the background, so the cold cavity is "
                   "a far-future object: the expansion reaches those temperatures sixty and a hundred billion years from "
                   "now. A dust grain in a cloud core at 10 K is decohered by gas collisions, not photons, and a long-"
                   "wavelength scatterer resolves a displacement d only as (d/lambda)^2.",
             cites=["planck-2018"], see=["cor_cmb_rate"]),
        dict(key="cor_sphere", entry="", model=MODEL, source_kind="derived",
             title="The Diosi-Penrose energy of a uniform sphere displaced against itself",
             latex=r"E_G(b)=\frac{GM^2}{R}\Big[\frac{\lambda^2}{2}-\frac{3\lambda^3}{16}+\frac{\lambda^5}{160}\Big]\ (\lambda=b/R\le2),"
                   r"\qquad E_G\to\frac65\frac{GM^2}{R}-\frac{GM^2}{b};\qquad E_G\simeq\frac{8\pi^2}{9}G\rho^2R^3b^2\ (b\ll R)",
             source="derived: Penrose (1996) for the overlapping spheres; checked against the double integral of the Coulomb kernel",
             notes="For matter whose density is uniform at the smearing scale the smearing drops out, so this is the one "
                   "case in which the Gran Sasso bound does not enter: a nanometre of CFL quark matter displaced as a whole "
                   "by a picometre reduces in a nanosecond on any value of a. The energy goes as the square of the density, "
                   "which is why nuclear matter is twenty-eight orders of magnitude ahead of rock.",
             cites=["Penrose1996"], see=["cor_breathing", "cor_particle_time"]),
        dict(key="cor_breathing", entry="", model=MODEL, source_kind="derived",
             title="A phonon is light: the zero-point breathing mode of a nugget",
             latex=r"E_G=32\pi^2G\rho^2R^3\,\delta R^2,\qquad \delta R_{\rm zp}=\sqrt{\frac{\hbar}{2M\omega}},\ \omega=\frac{\pi c_s}{R}:"
                   r"\quad R=\SI{1}{nm}\ \Rightarrow\ \tau=5\times10^{8}\ \text{s}",
             source="derived: the shell between two branches of a breathing mode, and the zero-point amplitude",
             notes="The same nugget that reduces in a nanosecond when displaced as a whole takes sixteen years to reduce "
                   "the zero-point superposition of its lowest collective mode. The cell chapter found the same for a "
                   "microtubule: a collective mode moves very little mass, and gravity is not what ends it.",
             cites=["Penrose1996", "HartshornPhonon2026"], see=["cor_sphere"]),
        dict(key="cor_line_pair", entry="", model=MODEL, source_kind="derived",
             title="A vortex that hops: two line masses",
             latex=r"E_G=2G\lambda_m^2L\ln\frac{b}{\xi},\qquad \lambda_m=f\rho\pi\xi^2:\ \ f=0.02,\ \xi=\SI{10}{fm},\ b=\SI{50}{fm}:"
                   r"\quad \tau=\frac{\SI{8e-2}{s\,m}}{L\,n^2}",
             source="derived: the self-energy of the difference of two parallel line masses, from the logarithmic potential",
             notes="A superfluid vortex in the inner crust whose core is depleted by a few per cent over ten fermi carries "
                   "a mass per length of order 1e-12 kg/m. One centimetre of it superposed across two pinning sites "
                   "reduces in seconds; a kilometre in a tenth of a millisecond; a bundle of n moving together n^2 times "
                   "faster. Which of these the star does is not known, and the chapter tags it so.",
             cites=["Penrose1996", "link-epstein-1991"], see=["cor_vortex_hops"]),
        dict(key="cor_vortex_hops", entry="", model=MODEL, source_kind="derived",
             title="How often the vortices of a spinning-down star hop",
             latex=r"n_v=\frac{2\Omega}{\kappa},\quad v_r=\frac{r|\dot\Omega|}{2\Omega}\ \Rightarrow\ "
                   r"\dot N_{\rm hop}=\frac{2\pi R^3|\dot\Omega|}{3\kappa\ell}:\quad \text{Vela }6\times10^{22}\,\text{s}^{-1},"
                   r"\ \text{a 1 s pulsar of 10 Myr }6\times10^{18},\ \text{a dead star }10^{16}",
             source="derived: the Feynman-Onsager relation and the continuity of the vortex array under spin-down",
             notes="The rate is independent of the spin: a slower star has fewer vortices and each must move further. "
                   "Even a dead star moves ten million billion pinning-site hops a second. Whether a hop is a quantum "
                   "tunnelling event, as the quantum-creep literature argues at low temperature, and whether gravity or "
                   "the lattice ends the superposition, are the two open questions of the census.",
             cites=["link-epstein-1991", "anderson-itoh-1975"], see=["cor_line_pair", "cor_census"]),
        dict(key="cor_census", entry="", model=MODEL, source_kind="derived",
             title="The census: reductions per second in the observable universe against every human brain",
             latex=r"8.2\times10^{9}\times40\,\text{Hz}=3\times10^{11}\,\text{s}^{-1};\quad "
                   r"M_{\rm dust}=\Omega_d\rho_cV,\ N_{\rm grain}=M_{\rm dust}f_{\rm cold}f_{\rm size}/m_{70};\quad "
                   r"N_{\rm merger}=\mathcal R\,V_c\,T,\ N_{\rm nugget}=N_{\rm merger}m_{\rm ej}/m_{0.1\,\rm nm}",
             source="derived: the chapter's rates times measured abundances (Omega_d from GAMA/H-ATLAS, the GWTC-3 "
                    "merger rate) and two stated fractions",
             notes="Dust and nuggets each carry a range of about two decades either way, from the stated fractions and "
                   "the merger rate; the neutron-star rows are the creep floor of gor_census. What the census cannot "
                   "count is orchestration, which is the whole of the difference between a reduction and a thought.",
             cites=["HameroffPenrose2014", "beeston-2018", "gwtc3-population", "bauswein-2009"],
             see=["cor_vortex_hops", "gor_census"]),
    ]
    for e in entries:
        e["verified"] = verified[e["key"]]
    kb = json.loads(KB.read_text(encoding="utf-8"))
    kb = [e for e in kb if not e["key"].startswith("cor_")] + entries
    KB.write_text(json.dumps(kb, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"kb/equations.json: {len(kb)} entries; wrote {CSV.name} and census_populations.csv")
