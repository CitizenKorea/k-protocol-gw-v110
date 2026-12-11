# K-Protocol 1.1.0 - no-template baseline for the reduced chi^2 (read-only supplement)

- events analysed: **138**
- reproduction check: max |red_chi2(full_imr) - engine value| = 4.941866001950679e-05; vs saved JSON = 4.941866001950679e-05 (should be ~1e-4 or smaller)

`red_null` = data with NO template; `red_nocont` = IMR template truncated at the junction (no ringdown continuation); `red_tier` = the engine's residual. `sd` = expected 1-sigma scatter of a pure-noise reduced chi^2. A reduced chi^2 near 1 is informative only if `red_null` is clearly larger.

## Tier B (GR 27-fit) (N = 138)

| window | median red_null | median red_tier | median drop | median sd (noise) | frac drop > 2 sd |
|---|---|---|---|---|---|
| inspiral | 1.096 | 0.981 | 0.101 | 0.103 | 0.21 |
| ringdown | 1.359 | 1.193 | 0.125 | 0.213 | 0.15 |
| full_imr | 1.155 | 1.028 | 0.118 | 0.093 | 0.30 |

Ringdown window, continuation removed: median red_nocont = 1.320; median (red_nocont - red_tier) = 0.0767; median continuation matched-filter S/N = 4.51; fraction of events with continuation S/N > 3 = 0.66

| SNR bin | n | full: red_null | full: red_tier | ringdown: red_null | ringdown: red_nocont | ringdown: red_tier | median continuation S/N |
|---|---|---|---|---|---|---|---|
| <10.5 | 78 | 1.122 | 1.016 | 1.228 | 1.169 | 1.102 | 3.33 |
| 10.5-15 | 38 | 1.198 | 1.015 | 1.554 | 1.430 | 1.247 | 5.62 |
| >=15 | 22 | 1.493 | 1.112 | 2.095 | 1.936 | 1.565 | 8.63 |

## Tier C (Zeta 0-fit) (N = 138)

| window | median red_null | median red_tier | median drop | median sd (noise) | frac drop > 2 sd |
|---|---|---|---|---|---|
| inspiral | 1.096 | 0.981 | 0.100 | 0.103 | 0.21 |
| ringdown | 1.359 | 1.178 | 0.139 | 0.213 | 0.17 |
| full_imr | 1.155 | 1.029 | 0.116 | 0.094 | 0.30 |

Ringdown window, continuation removed: median red_nocont = 1.319; median (red_nocont - red_tier) = 0.0637; median continuation matched-filter S/N = 4.34; fraction of events with continuation S/N > 3 = 0.65

| SNR bin | n | full: red_null | full: red_tier | ringdown: red_null | ringdown: red_nocont | ringdown: red_tier | median continuation S/N |
|---|---|---|---|---|---|---|---|
| <10.5 | 78 | 1.122 | 1.013 | 1.228 | 1.168 | 1.112 | 3.28 |
| 10.5-15 | 38 | 1.198 | 1.016 | 1.554 | 1.430 | 1.251 | 5.19 |
| >=15 | 22 | 1.493 | 1.107 | 2.095 | 1.936 | 1.592 | 8.21 |

Reading guide: if `red_null` (ringdown) is not clearly above `red_tier` and the continuation S/N is below ~3 for most events, then a reduced chi^2 of ~1 in that window cannot by itself show that the model accounts for the ringdown signal; the claim should then rest on the inter-detector residual correlation and the paired Delta-chi^2 only.
