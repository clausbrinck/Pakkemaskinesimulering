# Pakkemaskinesimulering — aluminiums MPE-profiler

Diskret/kinematisk simulering af stakning af afkortede aluminiums-profiler
(150–400 mm × 10–20 mm × 1–3 mm) fra en roterende afkorter (maks 200 m/min)
over et transportbånd (250 m/min) og videre til magasin.

## Modeller

| Model | Beskrivelse |
|---|---|
| **A** | Nuværende løsning: emnerne falder ved tyngdekraft i magasin. Jam når intervallet mellem emner < nedslidningstiden i bunkens hældning. |
| **B** | Lamelhjul (stjernehjul) med konstant rotation, synkroniseret med afkorteren: én lomme pr. emne, pitch = båndhastighed × skæreinterval. |
| **C** | Servo-indexeret hjul med dvæle ved optag/lossning (modified-sine profil). |
| **MC** | Monte Carlo over 100.000+ emner med interval-jitter, med og uden sensorkorrektion (lukket vs. åben sløjfe). |

## Brug

```bash
pip install matplotlib numpy
python3 pakkemaskine_sim.py    # konsolrapport med alle tabeller
python3 pakkemaskine_viz.py    # genererer fig1_jam_analyse.png + fig2_lamelhjul.png
```

Alle antagelser samles i `Params` i `pakkemaskine_sim.py`:
bånd-/savhastighed, interval-jitter (2 %), hældning/friktion/glidemål i
magasinet, fri luft i lomme (60 mm), antal lameller.

## Hovedresultater

- **Nuværende system siger stop omkring 500 emner/min**: nedslidningstiden i
  magasinet ≈ 114 ms svarer til intervallet ved 500 emner/min. Over det stiger
  jam-risikoen eksponentielt — matcher observationerne på anlægget.
- **Savens takst er systemgrænsen**: emner/min = 200 m/min ÷ profil-længde
  (500/min ved 400 mm, 1.333/min ved 150 mm).
- **Lamelhjulet (B) fjerner flaskehalsen**: fangstvindue 9–16 ms mod jitter på
  1–2 ms → 0 tabte emner pr. 100.000 i Monte Carlo. Hjul-Ø 0,5–1,8 m for
  8–12 lameller, centripetalacceleration 1,7–7,4 g holdes af lommernes vægge.
- **To designkrav**: (1) lukket sløjfe — uden sensorkorrektion pr. emne driver
  fasedrift som random walk og taber ~2 % af emnerne; (2) pitch skal følge
  ordre-længden: `v_m = (L + luft) / T`, enten justerbare lameller eller en
  hastighedstilpasset overførselssektion.
