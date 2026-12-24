# E2. rtext_profile/M-cs-tau2 (record rtext_profile_fresh) and rtext_profile/MV-cs-tau2 (record rtext_profile_lastnames_fresh); name rtext_profile; rule R3

Both cases are the same call on the same data: `print(profile(rma.mv(yi, vi, random = ~ school | district, data = dat.konstantopoulos2011), tau2 = 1, steps = 4, plot = FALSE))`. R's stored text is identical in the two oracles (checked). Each record has 10 cases, 9 match, this is the one failing case. The two records are the only covering records of the name.

Text, side by side (the only differing token is in line 4 of the print, grid value 3):

| | line 4 | full text |
|---|---|---|
| R (seed 0, = stored oracle) | `3 0.26894592 -10.288485` | tau2 grid 0.02444963 0.14669778 0.26894592 0.39119407; ll -20.166059 -8.450615 -10.288485 -11.754187 |
| port | `3 0.26894593 -10.288485` | same, except 0.26894593 |

Numbers behind the flipped token (port, current source, against R seed 0; record kind B rtol 1e-6 for rma.mv-based numbers, lane TOLERANCE.md):

| quantity | port | R seed 0 | abs gap | rel gap | within 1e-6 | R max move over seeds 1-20 | move/gap |
|---|---|---|---|---|---|---|---|
| tau2 grid[1] | 0.024449629571361327 | 0.024449629455386337 | 1.16e-10 | 4.74e-09 | yes | 2.53e-10 | 2.18 |
| tau2 grid[2] | 0.14669777742816797 | 0.146697776732318 | 6.96e-10 | 4.74e-09 | yes | 1.52e-09 | 2.18 |
| tau2 grid[3] | 0.26894592528497463 | 0.2689459240092497 | 1.28e-09 | 4.74e-09 | yes | 2.78e-09 | 2.18 |
| tau2 grid[4] | 0.39119407314178123 | 0.3911940712861814 | 1.86e-09 | 4.74e-09 | yes | 4.05e-09 | 2.18 |
| ll[1] | -20.166058692975007 | -20.166058786796654 | 9.38e-08 | 4.65e-09 | yes | 2.05e-07 | 2.18 |
| ll[2] | -8.450615146618333 | -8.45061513627504 | 1.03e-08 | 1.22e-09 | yes | 2.26e-08 | 2.18 |
| ll[3] | -10.288484704246104 | -10.288484686863294 | 1.74e-08 | 1.69e-09 | yes | 3.8e-08 | 2.18 |
| ll[4] | -11.754187058229748 | -11.754187038672999 | 1.96e-08 | 1.66e-09 | yes | 4.27e-08 | 2.18 |
| tau2.hat (the fit behind the grid) | 0.09779851828544531 | 0.09779851782154535 | 4.64e-10 | 4.74e-09 | yes | 1.01e-09 | 2.18 |

The grid value 3 is 0.26894592528 in the port and 0.26894592401 in R: they sit on both sides of the rounding tie at ...925, 1.3e-9 apart, 4.7e-9 relative. The whole port fit differs from R by that 4.7e-9 relative (tau2.hat), and R moves 2.2 times as much under the 1e-12 jitter.

R per seed (printed token of grid value 3, and its full value):

| seed | printed | grid[3] |
|---|---|---|
| 0 | 0.26894592 | 0.2689459240092497 |
| 1 | 0.26894593 | 0.2689459264076136 |
| 2 | 0.26894592 | 0.2689459241045127 |
| 3 | 0.26894593 | 0.2689459257988472 |
| 4 | 0.26894593 | 0.2689459255528911 |
| 5 | 0.26894593 | 0.2689459255923853 |
| 6 | 0.26894592 | 0.2689459229024129 |
| 7 | 0.26894592 | 0.26894592478947815 |
| 8 | 0.26894593 | 0.2689459254299258 |
| 9 | 0.26894593 | 0.2689459267942164 |
| 10 | 0.26894592 | 0.2689459244202812 |
| 11 | 0.26894593 | 0.2689459255498958 |
| 12 | 0.26894593 | 0.268945925697557 |
| 13 | 0.26894592 | 0.2689459242077406 |
| 14 | 0.26894592 | 0.2689459246723589 |
| 15 | 0.26894593 | 0.26894592601694745 |
| 16 | 0.26894593 | 0.2689459252675288 |
| 17 | 0.26894592 | 0.26894592402913126 |
| 18 | 0.26894593 | 0.2689459255521855 |
| 19 | 0.26894592 | 0.26894592400549655 |
| 20 | 0.26894592 | 0.2689459238601485 |

R prints the port's token 0.26894593 in 11 of the 20 jittered runs (and 0.26894592 in the other 9). Port value 0.26894592528497463 lies inside R's range over the seeds (0.2689459229024129 .. 0.2689459267942164).

Everything else in the printed profile (7 of the 8 grid and ll tokens) is identical. Rule R3 is met: one last-digit flip, every number behind it inside the record tolerance and proven R noise (move/gap 2.18).

The record texts `rtext_profile_fresh` and `rtext_profile_lastnames_fresh` carry the reason "no tolerance token" in the label audit; this is a record-text matter handled elsewhere (jl-tolerance-records-13dec), not a case.

Files: `rtext_profile/01-profile-jitter.R`, `rtext_profile/runs/`, `rtext_profile/probe-profile.jl`, `rtext_profile/port-profile.json`.
