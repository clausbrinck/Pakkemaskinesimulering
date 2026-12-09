#!/usr/bin/env python3
"""Visualisering af pakkemaskine-simuleringen."""
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch

from pakkemaskine_sim import (Params, rate_saw_max, t_settle_gravity,
                              jam_prob, design_hjul)

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})
p = Params()
ts = t_settle_gravity(p)


# ---------------- Figur 1: jam-analyse, nuværende system ----------------
fig, ax = plt.subplots(2, 2, figsize=(11, 8))
fig.suptitle("Figur 1 — Nuværende system: tyngdekrafts-drop i magasin", fontsize=12)

rates = np.linspace(100, 1000, 400)  # styk/min
jr = np.array([jam_prob(r / 60, ts, p.sigma_rel) for r in rates]) * 100
a = ax[0, 0]
a.semilogy(rates, np.clip(jr, 1e-4, None), color="crimson", lw=2)
a.axvline(500, ls="--", color="k")
a.annotate("Jeres brudpunkt\n~500 emner/min", xy=(500, 1), xytext=(600, 5),
           arrowprops=dict(arrowstyle="->"))
a.set_xlabel("emner/min"); a.set_ylabel("jam-risiko pr. emne (%)")
a.set_title("a) Jam-risiko vs. takst (interval-jitter 2 %)")

a = ax[0, 1]
T = 60000 / rates
a.plot(rates, T, lw=2, label="interval mellem emner")
a.axhline(ts * 1000, color="crimson", ls="--",
          label=f"nedslidningstid i magasin ≈ {ts*1000:.0f} ms")
a.fill_between(rates, 0, T, where=T < ts * 1000, color="crimson", alpha=0.2)
a.annotate("jam-zone", xy=(750, 90), color="crimson")
a.set_xlabel("emner/min"); a.set_ylabel("tid (ms)")
a.set_title("b) Interval vs. krævet nedslidningstid"); a.legend()

a = ax[1, 0]
Ls = np.linspace(0.15, 0.40, 100)
a.plot(Ls * 1000, rate_saw_max(Ls, p) * 60, lw=2, color="navy")
for L in (0.15, 0.25, 0.40):
    a.plot(L * 1000, rate_saw_max(L, p) * 60, "o", color="navy")
    a.annotate(f"{rate_saw_max(L, p)*60:.0f}/min", xy=(L * 1000, rate_saw_max(L, p) * 60),
               xytext=(L * 1000 - 60, rate_saw_max(L, p) * 60 + 60))
a.set_xlabel("profil-længde (mm)"); a.set_ylabel("maks emner/min (sav 200 m/min)")
a.set_title("c) Savens takstgrænse: emner/min = 200 m/min ÷ L")

a = ax[1, 1]
rates_cmp = [500, 600, 700, 900]
jamA = [max(jam_prob(r / 60, ts, p.sigma_rel), 1e-4) * 1e5 for r in rates_cmp]
jamB = [max(design_hjul(0.15, r / 60, p).miss_prob, 1e-4) * 1e5 for r in rates_cmp]
x = np.arange(len(rates_cmp)); w = 0.38
a.bar(x - w / 2, jamA, w, label="Model A: drop i magasin", color="crimson")
a.bar(x + w / 2, jamB, w, label="Model B: lamelhjul (sync)", color="seagreen")
a.set_yscale("log"); a.set_xticks(x); a.set_xticklabels([f"{r}" for r in rates_cmp])
a.set_xlabel("emner/min"); a.set_ylabel("jam pr. 100.000 emner")
a.set_title("d) Monte Carlo: jam pr. 100k emner"); a.legend()
fig.tight_layout()
fig.savefig("fig1_jam_analyse.png", dpi=130)

# ---------------- Figur 2: lamelhjulsdesign ----------------
fig, ax = plt.subplots(2, 2, figsize=(11, 8))
fig.suptitle("Figur 2 — Lamelhjul synkroniseret med den roterende afkorter", fontsize=12)

a = ax[0, 0]
a.set_aspect("equal"); a.axis("off"); a.grid(False)
d = design_hjul(0.25, rate_saw_max(0.25, p), p, n=12)
R = 1.0
a.add_patch(Circle((0, 0), R, fill=False, lw=2.5, color="steelblue"))
a.add_patch(Circle((0, 0), 0.12, color="steelblue"))
for i in range(12):
    th = math.radians(90 + i * 30)
    a.plot([0.12 * math.cos(th), R * math.cos(th)],
           [0.12 * math.sin(th), R * math.sin(th)], color="steelblue", lw=2)
    px, py = 0.85 * math.cos(th), 0.85 * math.sin(th)
    a.add_patch(Rectangle((px - 0.19, py - 0.018), 0.38, 0.036,
                          angle=math.degrees(th), rotation_point="center",
                          facecolor="orange", edgecolor="k", lw=0.5))
a.annotate("", xy=(0.35, R + 0.10), xytext=(-0.35, R + 0.10),
           arrowprops=dict(arrowstyle="->", lw=2, color="k"))
a.text(0, R + 0.22, "Bånd 250 m/min → 1 emne pr. lomme", ha="center")
a.annotate("", xy=(math.cos(math.radians(210)) * 1.25, math.sin(math.radians(210)) * 1.25),
           xytext=(math.cos(math.radians(180)) * 1.25, math.sin(math.radians(180)) * 1.25),
           arrowprops=dict(arrowstyle="->", lw=2, color="seagreen",
                           connectionstyle="arc3,rad=-0.4"))
a.text(-1.35, -0.2, "rotation:\nsync med knak\n(1 lomme pr. skær)", color="seagreen")
a.annotate("", xy=(R * math.cos(math.radians(30)), R * math.sin(math.radians(30))),
           xytext=(0, 0), arrowprops=dict(arrowstyle="<->", color="k"))
a.text(0.42, 0.22, f"R = {d.radius*1000:.0f} mm", rotation=30)
a.text(0.05, -1.25, f"Scenario: L=250 mm ved 800/min, 12 lameller\n"
                    f"Ø = {2*d.radius:.2f} m | {d.rpm:.0f} o/min | "
                    f"kantfart = {d.v_rim*60:.0f} m/min | {d.a_centripetal_g:.1f} g",
       ha="center", fontsize=9,
       bbox=dict(boxstyle="round", fc="lightyellow"))
a.set_xlim(-1.7, 1.7); a.set_ylim(-1.7, 1.5)
a.set_title("a) Skematisk: lamelhjul med emner i lommerne")

a = ax[0, 1]
Ls = np.linspace(0.15, 0.40, 100)
for n, c in ((8, "tab:blue"), (12, "tab:green")):
    a.plot(Ls * 1000, n * (Ls + 0.06) / math.pi * 1000, lw=2, color=c,
           label=f"{n} lameller")
a.set_xlabel("profil-længde (mm)"); a.set_ylabel("hjul-diameter (mm)")
a.set_title("b) Hjulstørrelse vs. profil-længde (60 mm luft i lomme)")
a.legend()

a = ax[1, 0]
for L, c in ((0.15, "tab:red"), (0.25, "tab:orange"), (0.40, "tab:purple")):
    rmax = rate_saw_max(L, p) * 60
    r = np.linspace(200, rmax, 100)
    pitch = L + 0.06
    g = 2 * math.pi * pitch * (r / 60) ** 2 / 12 / 9.81
    a.plot(r, g, lw=2, color=c, label=f"L={L*1000:.0f} mm (maks {rmax:.0f}/min)")
a.set_xlabel("emner/min"); a.set_ylabel("centripetalacceleration (g)")
a.set_title("c) Kræfter på emnet i lommen (12 lameller)"); a.legend()

a = ax[1, 1]
for L, c in ((0.15, "tab:red"), (0.25, "tab:orange"), (0.40, "tab:purple")):
    rmax = rate_saw_max(L, p) * 60
    r = np.linspace(200, rmax, 100)
    pitch = L + 0.06
    vindue = (pitch - L) / (pitch * r / 60) * 1000
    sigma = 20.0 / r
    a.plot(r, vindue, lw=2, color=c, label=f"L={L*1000:.0f} mm")
    a.fill_between(r, vindue, 0, color=c, alpha=0.12)
a.plot(r, 3 * sigma, "k--", lw=1.5, label="3 × jitter (2 %)")
a.set_yscale("log")
a.set_xlabel("emner/min"); a.set_ylabel("fangstvindue (ms)")
a.set_title("d) Fangstvindue vs. takstjitter — stort boltmønster"); a.legend()
fig.tight_layout()
fig.savefig("fig2_lamelhjul.png", dpi=130)
print("fig1, fig2 gemt")
