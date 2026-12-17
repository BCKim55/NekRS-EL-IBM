# Pilobolus range, drag and attached sap: literature (2026-12-17)

Question: the measured range (2.5 m) is far beyond what a sphere with
Re-dependent drag reaches from the measured launch speed. Does the sap that
travels with the sporangium explain it, and how much sap stays attached?

## What the sources give

| Source | Species | Launch speed | Range | Sap / mass | Access |
|---|---|---|---|---|---|
| Buller 1909, *Researches on Fungi* I, p. 259 and summary | *P. longipes* | – | 45° stalks: "often" 5 ft (1.5 m), max 6 ft 2 in (1.88 m) horizontal | none | archive.org `researchesonfung00bull` (read) |
| Buller 1934, *Researches on Fungi* VI | *P. kleinii* et al. | rotating paper discs (low, measured away from the stalk) | 2.5 m max (cited by Yafetto 2008 Table 1 footnote) | projectile mass incl. sap (cited by Tuthill 2005) | not online; UF library |
| Page 1964, *Science* 146:925 | *P. kleinii* | – | – | sap jet breaks into droplets "after a considerable length" (secondary quote) | paywalled; UF library |
| Page & Kennedy 1964, *Mycologia* 56:363 | *P. kleinii* | 4.7–27.5 m/s, mean 10.8 (n 100), weak link to sporangium size | – | – | abstract only; UF library |
| Yafetto et al. 2008, *PLoS ONE* 3:e3237 | *P. kleinii* | 2–13 m/s, median 9 (n 14) | 2.5 m (Buller); Stokes 2.9 m; White 0.7 m (needs 180 m/s) | Fig 1c sap trailing at 0.8 ms; sap volume measured but not reported | read |
| Fischer et al. 2010, *Fungal Biol* 114:943, Table 1 | *P. kleinii* | 2–13, mean 9 | 2.5 m measured; Stokes 2.6 m, White 0.7 m (needs 210 m/s) | r_aero 141 um, Re 167; suggests the trailing fluid column streamlines (Vogel 2005); Stokes match "may be coincidental" | read (OneDrive Spore) |
| Tuthill 2005 (Swarthmore student report) | *P. crystallinus* | model 42 m/s at 45° | measured mean 1.14 m | projectile = sporangium + 50 % sap by volume, m 1.1e-8 kg from Buller (its volume 8.17e-10 m3 is inconsistent with that mass); repeats Vogel's streamlined-tail idea | read; weak source |
| Gebreyesus 2026, *Aerobiology* 4:26 (review) | *P. kleinii* | peak 16, mean 9 | 2.5 m | mucilage at the sporangium base glues it to vegetation; no sap quantity | read |
| Current Biology 2024 review "Microballistics in fungi and plants" | – | – | – | the trailing jet has little effect on range (secondary quote) | not read in full |

## Findings

1. No source quantifies the sap that stays on the sporangium after the jet
   breaks up. Tuthill's 50 %-by-volume is an assumption. Buller 1934 (VI) and
   Page 1964 are the most likely primary sources and need library access.
2. The drag-reduction-by-trailing-sap idea is a suggestion (Vogel 2005,
   repeated by Fischer 2010 and Tuthill 2005), never tested.
3. Fischer/Yafetto compare the MEAN launch speed (9 m/s) with the MAXIMUM
   range (2.5 m). Page & Kennedy measured up to 27.5 m/s (mean 10.8). A
   max-to-max comparison shrinks the gap (our ODE, d 282 um, 16.13 ug,
   Schiller–Naumann + Clift):

   | U0 (m/s) | angle | dry, real drag | + 30 nL sap hidden in the wake |
   |---|---|---|---|
   | 9–10 | 30° | 0.75 m | 1.8 m |
   | 13 | 30° | 0.88 m | 2.2 m |
   | 16 | 30° | 1.0 m | 2.6 m |
   | 27.5 | 30° | 1.33 m | 3.6 m |

   So the dry sporangium cannot reach 2.5 m at any measured speed, but
   attached sap (mass with little added drag) plus the upper tail of launch
   speeds can.
4. Buller's own *P. longipes* data (max 1.88 m at 45°) is a second range
   value; species and stalk height differ.

## Still needed

- Sap volume carried with the sporangium (Buller 1934 VI; Page 1964; or
  measure from Video S3 at the last frames).
- Sporangium mass independent of a drag model (Buller 1934 VI).
- Launch speed and range from the same experiment (none of the sources pairs
  them).

## Video S3 measurement (2026-12-17, `scripts/pilobolus_sap_attached.py`)

![](../img/pilobolus_sap_attached_videoS3.png)

Axisymmetric, blur-corrected volume behind the sporangium (upper bound: a
sheet seen edge-on is counted as filled). The red trail and marker that
`make_video.py` draws on the tracking movie are removed before measuring (they
had shifted the volumes by up to ~25 %). Neck (0.25–0.6 mm behind): 85 nL at
0.3 ms → 32 nL at 0.5 ms → 19 nL at 1.0 ms → 6.5 nL at 1.2 ms, steadily
draining. Within 3 mm behind: 100–130 nL while the sheet is open, peak ~230 nL
when it collapses onto the axis at 1.0 ms, then 31 nL at 1.2 ms. So at the end
of the video only 5–30 nL (≤ 1x the sporangium's 12–36 nL) is still behind it
and the attached part keeps shrinking; the video ends at 1.24 ms (< 1 % of the
flight), so the long-flight load is not measurable here. At 65 um/px the
sporangium is 6 px; volumes below ~5 nL are not resolved.

![](../img/pilobolus_sap_schematic_videoS3.png)

Shape sequence (`scripts/pilobolus_sap_schematic.py`): at 0.3 ms the sheet
stands normal to the flight (a disc seen edge-on at 0.5 mm behind); by 0.5 ms
its rim is swept back and breaks into ligaments and beads; at 1.0 ms these
converge onto the axis and travel with the sporangium; at 1.2 ms a beaded tail
lies along the axis. A sub-pixel thread stays on the axis throughout.
