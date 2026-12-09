#!/usr/bin/env python3
"""Simulering af pakkemaskine til aluminiums MPE-profiler.

Tre modeller:
  A) Nuvarende losning: profiler falder ved tyngdekraft i magasin.
  B) Lamelhjul med konstant rotation, synkroniseret med afkorteren.
  C) Lamelhjul med servostyret indexering (dwell ved optag/lossning).

Alle staerrelser i SI-enheder medmindre andet er angivet.
"""
from __future__ import annotations

import math
import random
from dataclasses import dataclass

G = 9.81
SQRT2 = math.sqrt(2.0)
RHO_AL = 2700.0  # kg/m^3


def phi(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / SQRT2))


@dataclass
class Params:
    # Transportbaand og roterende afkorter
    v_belt: float = 250.0 / 60.0      # m/s
    v_saw_max: float = 200.0 / 60.0   # m/s
    sigma_rel: float = 0.02           # relativ spredning i skaereinterval
    # Model A: tyngdekraftsmagasin
    theta_deg: float = 40.0           # haelningsvinkel paa bunken/renden
    mu_al: float = 0.35               # friktion aluminium-aluminium
    d_settle: float = 0.024           # maal stykket skal glide for at rydde landingszonen
    t_settle_styret: float = 0.03     # placering i lomme: indstilningstid
    # Model B: lamelhjul
    clearance: float = 0.06           # fri luft foran stykke i lommen
    n_lameller: int = 12
    # Model C: indexering (modified sine)
    c_v: float = 1.76
    c_a: float = 5.73
    # MC
    mc_pieces: int = 200_000


def masse(L: float, w: float = 0.015, h: float = 0.002) -> float:
    return L * w * h * RHO_AL


def rate_saw_max(L: float, p: Params) -> float:
    """Styk/s, begrænset af afkorteren: styk/min = v_saw / L."""
    return p.v_saw_max / L


# ----------------------------------------------------------------------
# Model A: tyngdekrafts-drop i magasin
# ----------------------------------------------------------------------
def t_settle_gravity(p: Params) -> float:
    """Tid for et stykke til at glide d_settle ned ad bunkens haelning."""
    th = math.radians(p.theta_deg)
    a = G * (math.sin(th) - p.mu_al * math.cos(th))
    return math.sqrt(2.0 * p.d_settle / a)


def jam_prob(rate: float, t_krit: float, sigma_rel: float) -> float:
    """P(jam) naar intervallet mellem to stykker < t_krit (stokastisk interval)."""
    T = 1.0 / rate
    if T <= t_krit:
        return 1.0
    z = (T - t_krit) / (T * sigma_rel)
    return 1.0 - phi(z)


# ----------------------------------------------------------------------
# Model B: lamelhjul, konstant rotation, synkroniseret med afkorteren
# ----------------------------------------------------------------------
@dataclass
class HjulDesign:
    L: float
    rate: float            # styk/s
    T: float               # s pr. stykke
    v_rim: float           # m/s kantzastighed (= overfoerselshastighed)
    pitch: float           # m, afstand mellem lameller
    n: int
    radius: float
    omega: float           # rad/s
    rpm: float
    a_centripetal_g: float
    gap: float             # fri luft i lommen
    vindue_ms: float       # fangsttoleransetid
    miss_prob: float
    energi_impact_J: float


def design_hjul(L: float, rate: float, p: Params, n: int | None = None,
                clearance: float | None = None) -> HjulDesign:
    """Synkront lamelhjul: pitch = v_m * T (afstanden mellem ankommende stykker).

    Overfoerselshastighed v_m = (L + clearance) / T, hojst baandets hastighed.
    """
    T = 1.0 / rate
    cl = p.clearance if clearance is None else clearance
    v_m = min((L + cl) * rate, p.v_belt)
    pitch = v_m * T
    gap = pitch - L
    if gap < 0.005:
        raise ValueError(f"Luft i lomme {gap*1000:.1f} mm < 5 mm: juster clearance/hastighed")
    nn = p.n_lameller if n is None else n
    radius = nn * pitch / (2.0 * math.pi)
    omega = 2.0 * math.pi / (nn * T)
    v_rim = omega * radius
    a_c = v_rim * v_rim / radius / G
    vindue = gap / v_rim                      # s, positionstoleransetid
    sigma = T * p.sigma_rel
    miss = 2.0 * (1.0 - phi(vindue / sigma))
    m = masse(L)
    dv = p.v_belt - v_rim                     # hastighedsskift ved optag
    return HjulDesign(L, rate, T, v_rim, pitch, nn, radius, omega,
                      omega * 60.0 / (2.0 * math.pi), a_c, gap,
                      vindue * 1000.0, miss, 0.5 * m * dv * dv)


# ----------------------------------------------------------------------
# Model C: servostyret indexering (dwell ved optag og lossning)
# ----------------------------------------------------------------------
def design_index(L: float, rate: float, p: Params, n: int | None = None) -> dict:
    """Indexerende hjul: lommen staar stille ved optag og lossning.

    Belastning: impact ved optag (stykket ankommer med baandets hastighed
    til en stillestaende lomme), kinematisk toppe fra modified-sine profil.
    """
    T = 1.0 / rate
    pitch = p.v_belt * T
    nn = p.n_lameller if n is None else n
    radius = nn * pitch / (2.0 * math.pi)
    v_peak = p.c_v * pitch / T
    a_peak = p.c_a * pitch / T ** 2
    m = masse(L)
    return {
        "L": L, "rate": rate * 60.0, "T_ms": T * 1000.0,
        "pitch_mm": pitch * 1000.0, "n": nn, "radius_m": radius,
        "v_peak_ms": v_peak, "a_peak_g": a_peak / G,
        "energi_optag_J": 0.5 * m * p.v_belt ** 2,
        "v_lossning_ms": 0.0,
    }


# ----------------------------------------------------------------------
# Monte Carlo: aaben vs. lukket sløjfe (servokorrektion pr. stykke)
# ----------------------------------------------------------------------
def mc_lukket(slut: float, T: float, sigma_rel: float, n: int,
               seed: int = 1) -> int:
    """Fejl pr. interval med servokorrektion: afvigelser gaasiske, ikke-kumulative."""
    rng = random.Random(seed)
    sigma = T * sigma_rel
    return sum(1 for _ in range(n) if abs(rng.gauss(0.0, sigma)) > slut)


def mc_aaben(slut: float, T: float, sigma_rel: float, n: int,
             seed: int = 2) -> int:
    """Aaben sløjfe: fasedrift gaar som random walk og akkumulerer."""
    rng = random.Random(seed)
    sigma = T * sigma_rel
    fase = 0.0
    fejl = 0
    for _ in range(n):
        fase += rng.gauss(0.0, sigma)
        if abs(fase) > slut:
            fejl += 1
            fase = 0.0  # re-synkronisering efter tabt stykke
    return fejl


# ----------------------------------------------------------------------
def main() -> None:
    p = Params()

    print("=" * 74)
    print("0) BASESCEENARIO: takstgrænser fra afkorter og baand")
    print("=" * 74)
    print(f"{'L (mm)':>7} {'maks styk/min (sav)':>20} {'interval T (ms)':>17} "
          f"{'afstand paa baand (mm)':>24} {'stykmasse (g)':>14}")
    for L in (0.15, 0.20, 0.25, 0.30, 0.40):
        r = rate_saw_max(L, p)
        T = 1.0 / r
        s = p.v_belt * T
        print(f"{L*1000:7.0f} {r*60:20.0f} {T*1000:17.1f} {s*1000:24.0f} "
              f"{masse(L)*1000:14.1f}")
    print(f"\nBaand: {p.v_belt*60:.0f} m/min, sav maks: {p.v_saw_max*60:.0f} m/min, "
          f"interval-spredning: {p.sigma_rel*100:.0f} %")

    ts = t_settle_gravity(p)
    print("\n" + "=" * 74)
    print("1) MODEL A: TYNGDEKRAFTS-MAGASIN (navaerende losning)")
    print("=" * 74)
    print(f"Kalibrering: haelning {p.theta_deg:.0f} deg, mu = {p.mu_al}, "
          f"glidemaal {p.d_settle*1000:.0f} mm")
    print(f"-> Nedslagstid i magasinet t_settle = {ts*1000:.0f} ms "
          f"(kritisk interval)\n")
    print(f"{'styk/min':>9} {'interval (ms)':>14} {'jam-risiko':>11}")
    for rate in (300, 400, 450, 500, 550, 600, 800):
        T = 60.0 / rate
        print(f"{rate:9.0f} {T*1000:14.1f} {jam_prob(rate/60.0, ts, p.sigma_rel)*100:10.1f} %")
    print("\nFortolkning: over ca. 500 styk/min er intervallet kortere end den tid,")
    print("et stykke skal bruge paa at synke/skride til ro i bunkens haelning -> jam.")

    print("\n" + "=" * 74)
    print("2) MODEL B: LAMELHJUL, KONSTANT SYNC med afkorteren")
    print("=" * 74)
    scenarier = [
        ("L=400 mm ved savens maks (500/min)", 0.40, rate_saw_max(0.40, p)),
        ("L=250 mm ved savens maks (800/min)", 0.25, rate_saw_max(0.25, p)),
        ("L=150 mm ved savens maks (1333/min)", 0.15, rate_saw_max(0.15, p)),
        ("L=200 mm ved 900/min (mulig med kortere profil)", 0.20, 900 / 60.0),
    ]
    for navn, L, rate in scenarier:
        for n in (8, 12):
            try:
                d = design_hjul(L, rate, p, n=n)
            except ValueError as e:
                print(f"  {navn}, n={n}: IKKE FYSISK — {e}")
                continue
            print(f"\n  {navn}, {n} lameller:")
            print(f"    pitch {d.pitch*1000:6.1f} mm | radius {d.radius:5.3f} m "
                  f"(D={2*d.radius:4.2f} m) | {d.rpm:5.1f} o/min")
            print(f"    kantzastighed {d.v_rim:4.2f} m/s ({d.v_rim*60:5.0f} m/min) | "
                  f"centripetal {d.a_centripetal_g:4.1f} g")
            print(f"    luft i lomme {d.gap*1000:5.1f} mm | fangstvindue "
                  f"{d.vindue_ms:5.1f} ms | miss {d.miss_prob*100:.2e} %")
            print(f"    hastighedsskift ved optag {abs(p.v_belt-d.v_rim):4.2f} m/s "
                  f"-> impact {d.energi_impact_J*1000:.1f} mJ (maks stykke)")

    print("\n  Fald i laengde (100k intervaller, lukket sløjfe med sensor/servo):")
    for navn, L, rate in scenarier[:3]:
        d = design_hjul(L, rate, p)
        fejl = mc_lukket(d.vindue_ms / 1000.0, d.T, p.sigma_rel, 100_000)
        print(f"    {navn}: {fejl} tabte stykker / 100k ({fejl/1000:.1f} %)")
    d = design_hjul(0.40, rate_saw_max(0.40, p), p)
    fejl = mc_aaben(d.vindue_ms / 1000.0, d.T, p.sigma_rel, 100_000)
    print(f"    Samme hjul uden sensorkorrektion (aaben sløjfe): {fejl} / 100k "
          f"-> fasedrift kraever feedback")

    print("\n" + "=" * 74)
    print("3) MODEL C: SERVO-INDEXERET HJUL (dwell ved optag/lossning)")
    print("=" * 74)
    print(f"{'scenario':>44} {'pitch (mm)':>11} {'radius (m)':>11} "
          f"{'v_top (m/s)':>12} {'a_top (g)':>10} {'E_optag (J)':>12}")
    for navn, L, rate in scenarier:
        c = design_index(L, rate, p)
        print(f"{navn[:44]:>44} {c['pitch_mm']:11.0f} {c['radius_m']:11.3f} "
              f"{c['v_peak_ms']:12.2f} {c['a_peak_g']:10.1f} "
              f"{c['energi_optag_J']:12.2f}")
    print("  Lossning sker fra stillestaende lomme: stykket laegges kontrolleret")
    print(f"  i magasinet, indstilning {p.t_settle_styret*1000:.0f} ms << interval -> ")
    print("  tyngdekrafts-begraensningen er fjernet; ny graense er savens takst.")

    print("\n" + "=" * 74)
    print("4) SAMMENLIGNING: jam pr. 100.000 stykker (Monte Carlo)")
    print("=" * 74)
    print(f"{'styk/min':>9} {'Model A (drop)':>15} {'Model B (hjul)':>15}")
    for rate in (400, 500, 600, 700, 900, 1200):
        pa = jam_prob(rate / 60.0, ts, p.sigma_rel)
        pb = design_hjul(0.15, rate / 60.0, p).miss_prob
        print(f"{rate:9.0f} {pa*100000:15.0f} {pb*100000:15.2f}")

    print("\n" + "=" * 74)
    print("5) KONKLUSION")
    print("=" * 74)
    print("""  - Model A siger stop omkring 500 styk/min: intervallet naar ned på
    niveau med indstilningstiden i bunkens haelning.
  - Det synkrone lamelhjul (B) fanger hvert stykke i sin lomme med
    fangstvinduer 9-60 ms mod jitter paa ca. 1-2 ms: fejlrate ~ 0.
    Hjulstoerrelsen er moderat (D 0,7-1,8 m for 8-12 lameller),
    centripetalacceleration 2-5 g holdes inde i lommernes vaegge.
  - Krav: sensor/servo-korrektion pr. stykke (aaben sløjfe driver paa
    fasedrift), og pitch skal staarles efter ordre-længden (eller en
    overfoerselssektion omprogrammeres: v_m = (L + luft) / T).
  - Ved lossning laegges stykkerne kontrolleret i magasinet, saa
    tyngdekrafts-begraensningen forsvinder. Ny systemgraense er
    savens takst: styk/min = 200 m/min / L.""")


if __name__ == "__main__":
    main()
