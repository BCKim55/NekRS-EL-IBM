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

## Primary sources (OneDrive `Spore/Paper`, read 2026-12-17)

`(Book) Researches on Fungi Vol4.pdf` is in fact Buller 1934, Vol. VI.

- Buller VI, pp. 63–68: vertical max 6 ft 0.5 in (1.84 m), many at 4 ft and
  fewer at 5 ft, for *P. kleinii* and *P. longipes*. Horizontal max 8 ft 0.5 in
  (2.45 m, *P. kleinii*) and 8 ft 7.5 in (2.63 m, *P. longipes*) at a 45–50°
  tilt. All 20 record-height shots were the largest sporangia (one was
  0.54 mm), "carried ... by a very large drop of expelled cell-sap", judged
  from the size of the dried sap halo on the glass.
- Buller VI, pp. 57–61, 77, 151–157: the projectile is the sporangium plus a
  large sap drop held on the wettable gelatinous underside (columella side).
  It may rotate in flight. On landing the drop spreads and leaves a halo
  (Figs. 33–35, 72–74).
- Pringsheim & Czurda 1927, quoted in Buller VI p. 35–36: mean speed
  14 m/s, max horizontal range ~2 m. Projectile mass 0.011 mg by ballistic
  pendulum, dry weight 0.0057 mg. The difference is all water, including the
  water inside the sporangium, so it does not give the sap share.
- Page 1964 (*Science*): the photographic muzzle velocity is 16 m/s. "Some of
  these droplets accompany the sporangium", and "the sporangium and the drop
  which accompanies it may go end over end". In Figs. 3b and 5b (200 µs), the
  attached drop looks about 0.15–0.2 of the sporangium volume. This is a rough
  estimate from a printed photograph.
- Page & Kennedy 1964 (*Mycologia*): n = 100, 4.7–27.5 m/s (mean 10.8). The
  sporangium diameter is 79–248 µm (mean 135 µm), and the size–speed
  correlation is about 0.2. They name the attached sap drops as part of the
  projectile mass.

Same ODE (`scripts/pilobolus_range_buller.py`, horizontal at 45° / vertical
height):

| projectile | 10 m/s | 14 m/s | 20 m/s |
|---|---|---|---|
| d 282 µm, 16.13 µg | 0.64 / 0.61 m | 0.78 / 0.79 | 0.94 / 1.01 |
| d 540 µm sphere, 91 µg | 1.24 / 1.04 | 1.53 / 1.38 | 1.86 / 1.79 |
| d 540 µm + 90 nL drop as one sphere (d 0.68 mm) | 1.59 / 1.27 | 1.98 / 1.71 | 2.43 / 2.25 |
| d 540 µm + 90 nL drop hidden in the wake | 2.15 / 1.62 | 2.77 / 2.26 | 3.47 / 3.05 |

The record ranges in Buller (2.45 m horizontal, 1.84 m vertical) come from
the largest sporangia carrying a large sap drop. With real drag, a 0.54 mm
sporangium plus a drop of about its own volume, launched at 14–20 m/s
(Pringsheim & Czurda 14, Page 16), gives 2.0–2.4 m horizontal and 1.7–2.3 m
vertical. This is a consistency check, not an explanation: the 90 nL drop and
the full-sphere sporangium are assumptions.

Correction (2026-12-20): treating the sporangium as a hemisphere (45 µg)
changes the result a lot. Horizontal at 45° / vertical, sporangium + drop
(drag of the larger of 540 µm and the equal-volume sphere):

| shape + drop | 14 m/s | 16 m/s | 20 m/s |
|---|---|---|---|
| sphere, no drop | 1.53 / 1.38 m | 1.65 / 1.53 | 1.86 / 1.79 |
| sphere + 90 nL | 1.98 / 1.71 | 2.15 / 1.90 | 2.43 / 2.25 |
| hemisphere, no drop | 0.81 / 0.80 | 0.87 / 0.88 | 0.97 / 1.01 |
| hemisphere + 30 nL | 1.29 / 1.20 | 1.39 / 1.32 | 1.57 / 1.54 |
| hemisphere + 90 nL | 1.75 / 1.54 | 1.89 / 1.71 | 2.14 / 2.02 |

So the sporangium mass/shape and the drop volume decide whether the sap is
needed; neither is measured. Re is 500–720 at launch for d 540 µm.
