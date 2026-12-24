# Reproducing data in "The C9orf72/SMCR8 complex maintains microglial homeostasis via RAB8A-ESCRT-mediated lysosomal repair" with a random number generator

**Summary**

- 99 of the 122 lysosome areas of the LLOMe-treated WT and C9orf72 KO groups in the Fig. 5 source data (`5G.xlsx`, cells G4:G53 and H4:H53 except H39) are reproduced exactly by R's `set.seed(6); rnorm()`.
- Recipe: WT = `rnorm(500, 0.5, 0.6)`, C9orf72 KO = the next `rnorm(52, 1.03432, 0.7)`; in each, draws of 0.2 or less are dropped, the first 50 kept and cut to three decimals.
- The paper presents these values as per-lysosome measurements from electron micrographs ("Each dot represents a single lysosome"), plots them in Fig. 5G and tests WT against C9orf72 KO (P = 0.0197). It says nothing about simulated or generated values.
- Fig. 5G in the article PDF plots all 553 values of `5G.xlsx` point for point (largest difference 0.0025 μm²), and all six P values in the sheet equal a Student's t test on the file's columns, cut to four decimals.
- Cell H39 is exactly 1.000 lower than its generated value. The other 22 cells of these two columns, and the six other groups of the panel, are not reproduced.

## Paper

Shan Li, Shidong Xu, Feng Li, Qirui Zhao, Penghui Zhang, Qinghua Guan, Xiangxiang Sun, Jundong Bi, Hu Xiao, Yiyuli Tang, Cheng Peng, Qingfeng Chen, Yonghua Wang and Mei Yang, "The C9orf72/SMCR8 complex maintains microglial homeostasis via RAB8A-ESCRT-mediated lysosomal repair", *The EMBO Journal* 45(13), 4531–4568 (2026). DOI: [10.1038/s44318-026-00817-w](https://doi.org/10.1038/s44318-026-00817-w). Europe PMC: [PMC13324726](https://europepmc.org/article/PMC/PMC13324726).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Download "Source data Fig. 5", `44318_2026_817_MOESM6_ESM.zip`, from the article page ([doi.org/10.1038/s44318-026-00817-w](https://doi.org/10.1038/s44318-026-00817-w)) or from the PMC Open Access copy: <https://pmc-oa-opendata.s3.amazonaws.com/PMC13324726.1/44318_2026_817_MOESM6_ESM.zip>. Unzip it and open `5G/5G.xlsx`, `Sheet1`. The generated cells are G4:G53 (header "LLOMe", "WT") and H4:H53 (header "LLOMe", "C9orf72 KO"). `fig5g_lysosome_size.csv` in this repository transcribes the whole data block of the sheet (cells C4:J80; `sheet_row` is the spreadsheet row), so you can check it against the original.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/The-EMBO-Journal-2026-PMC13324726-10.1038--s44318-026-00817-w-lysosome-areas.git
   cd The-EMBO-Journal-2026-PMC13324726-10.1038--s44318-026-00817-w-lysosome-areas
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   `replay.py` needs only NumPy: it implements R's generator (seeding, Mersenne Twister, two uniforms per normal, R's inverse-normal function) from its documented algorithm. For the R replay, install R (base R only).
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   LLOMe WT (column G): 50 of 50 claimed cells reproduced; stream positions 0-74, 25 draws <= 0.2 skipped
   LLOMe C9orf72 KO (column H): 49 of 49 claimed cells reproduced; stream positions 500-551, 2 draws <= 0.2 skipped
   Not claimed: H39 published 1.044, generated 2.0446 (stream position 537)

   99 of 99 claimed cells reproduced (R set.seed(6); rnorm(), truncated to 3 decimals).
   ```
   Success is the last line `99 of 99 ...` and exit status 0. It writes `compare.csv` with the published value, the generator's exact output and their difference for each of the 100 cells.
5. **Check it by hand, without this repository's code.** Paste into a plain R session:
   ```r
   set.seed(6)
   x <- rnorm(500, mean = 0.5, sd = 0.6)
   x <- x[x > 0.2]
   floor(x[1:5] * 1000) / 1000
   ```
   It prints `[1] 0.661 1.021 1.536 0.514 0.720`. In `5G.xlsx`, `Sheet1`: G4 = 0.661, G5 = 1.021, G6 = 1.536, G7 = 0.514, G8 = 0.72.
6. **The other language.** `Rscript replay.R` runs the same recipe in R itself and ends with `99 of 99 claimed cells reproduced in R.`

## Dataset

"Source data Fig. 5" (`44318_2026_817_MOESM6_ESM.zip`), file `5G.xlsx`, `Sheet1`: lysosome sizes in μm² for WT, C9orf72 KO, Smcr8 KO and dKO BV2 cells, under "Basal" (columns C–F, 77 values each) and "LLOMe" (columns G–J, 60, 62, 63 and 60 values). Below the data, rows 83–111 hold six P values with the labels "Lysosome size (μm2), Basal, WT vs C9orf72 KO" and so on.

- Figure 5 legend, panel F: "TEM images of BV2 cells under basal (upper row) and 30 min of LLOMe treatment (lower row)."
- Panel G: "Quantification of lysosome area in BV2 cells under basal and LLOMe conditions. Each dot represents a single lysosome (n =60 –77 lysosomes per genotype per condition, from three independent experiments). P values - LLOMe: WT vs C9 KO P = 0.0197, WT vs S8 KO P = 0.0062, WT vs dKO P = 0.0027."
- Data information: "Statistical significance was assessed by one-way ANOVA with Tukey's post-hoc test ( E ) or unpaired two-tailed Student's t test ( G , J , K )."
- Results: "Quantitative analysis of lysosome size distribution revealed that C9orf72 KO, Smcr8 KO, and dKO cells harbored significantly larger lysosomes compared to WT cells (Fig. 5F,G )."
- Data availability: "Source data for all other figures are available as source data files linked to each figure in the online version of this article."
- The Methods list R and RStudio among the software. The only simulations in the paper are the molecular dynamics runs of Fig. 8B and 8D. No sentence describes simulated, random or example lysosome areas.

## Finding

The complete program (R):

```r
# Fig. 5G, LLOMe condition: lysosome areas (um^2) in 5G.xlsx, Sheet1
set.seed(6)

# LLOMe WT, cells G4:G53: draw 500 values, keep those above 0.2, take the first 50
wt <- rnorm(500, mean = 0.5, sd = 0.6)
wt <- wt[wt > 0.2]
wt <- wt[1:50]

# LLOMe C9orf72 KO, cells H4:H53: draw the next 52 values, keep those above 0.2
ko <- rnorm(52, mean = 1.03432, sd = 0.7)
ko <- ko[ko > 0.2]
ko <- ko[1:50]

# three decimals, cut off rather than rounded
wt <- floor(wt * 1000) / 1000
ko <- floor(ko * 1000) / 1000

print(data.frame(sheet_row = 4:53, LLOMe_WT = wt, LLOMe_C9orf72_KO = ko))
```

- **Distributions.** WT: normal with mean 0.5 and SD 0.6. C9orf72 KO: normal with SD 0.7 and mean 1.03432 (any mean from 1.03431 to 1.03433 gives the same cells). Draws of 0.2 or less are dropped (any cut-off from 0.1638 to 0.2317 gives the same cells).
- **Stream positions** (0-based). WT uses positions 0–74: 50 kept, 25 dropped. C9orf72 KO uses positions 500–551: 50 kept, 2 dropped (516 and 518). Drawing 500 values for WT puts the C9orf72 KO block at position 500. No cell found uses positions 75–499.
- **Printed precision.** The values are cut to three decimals, not rounded. With mean 0.5 and SD 0.6, rounding instead reproduces only 21 of the 50 WT cells.
- **Cell H39** holds 1.044. Its draw (position 537) gives 2.0446, which prints as 2.044. Every other cell in H4:H53 matches.
- **The rest of the panel.** G54:G63 (10 cells), H54:H65 (12 cells) and the other six groups are not reproduced (see "Not explained").
- The paper does not say that any lysosome areas were simulated or generated.

"How to reproduce" above shows how to run and check this.

## Published vs generated values

First, middle and last rows of the two blocks; "generated" is cut to three decimals, as printed. All 100 cells are in `compare.csv`.

<table>
<tr><th rowspan="2">sheet row</th><th colspan="3">LLOMe WT (column G)</th><th colspan="3">LLOMe C9orf72 KO (column H)</th></tr>
<tr><th>draw</th><th>published</th><th>generated</th><th>draw</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>0</td><td>0.661</td><td>0.661</td><td>500</td><td>1.346</td><td>1.346</td></tr>
<tr><td>5</td><td>2</td><td>1.021</td><td>1.021</td><td>501</td><td>2.129</td><td>2.129</td></tr>
<tr><td>6</td><td>3</td><td>1.536</td><td>1.536</td><td>502</td><td>1.404</td><td>1.404</td></tr>
<tr><td>7</td><td>4</td><td>0.514</td><td>0.514</td><td>503</td><td>1.813</td><td>1.813</td></tr>
<tr><td>8</td><td>5</td><td>0.720</td><td>0.720</td><td>504</td><td>0.626</td><td>0.626</td></tr>
<tr><td colspan="7">rows omitted; see compare.csv</td></tr>
<tr><td>37</td><td>49</td><td>0.612</td><td>0.612</td><td>535</td><td>0.522</td><td>0.522</td></tr>
<tr><td>38</td><td>50</td><td>0.467</td><td>0.467</td><td>536</td><td>0.659</td><td>0.659</td></tr>
<tr><td>39</td><td>51</td><td>0.776</td><td>0.776</td><td>537</td><td>1.044</td><td>2.044</td></tr>
<tr><td>40</td><td>53</td><td>1.257</td><td>1.257</td><td>538</td><td>1.666</td><td>1.666</td></tr>
<tr><td>41</td><td>55</td><td>1.150</td><td>1.150</td><td>539</td><td>1.513</td><td>1.513</td></tr>
<tr><td colspan="7">rows omitted; see compare.csv</td></tr>
<tr><td>49</td><td>69</td><td>0.831</td><td>0.831</td><td>547</td><td>0.890</td><td>0.890</td></tr>
<tr><td>50</td><td>70</td><td>0.266</td><td>0.266</td><td>548</td><td>1.424</td><td>1.424</td></tr>
<tr><td>51</td><td>71</td><td>0.231</td><td>0.231</td><td>549</td><td>0.710</td><td>0.710</td></tr>
<tr><td>52</td><td>72</td><td>0.487</td><td>0.487</td><td>550</td><td>0.845</td><td>0.845</td></tr>
<tr><td>53</td><td>74</td><td>0.313</td><td>0.313</td><td>551</td><td>0.458</td><td>0.458</td></tr>
</table>

## Figure 5G compared with the source data

Fig. 5G is a vector drawing in the article PDF. `extract_figure_points.py` reads its 553 dots, bar tops and error-bar caps, calibrated from the panel's tick marks; `checks.py` pairs each group's dots with the file's values in sorted order (tolerance ±0.003 μm², a tenth of a dot's diameter) and writes `figure_comparison.csv`.

| group | plotted dots | file values | file values with a dot | reproduced cells (with a dot) | dots without a file value | largest difference (μm²) |
|---|---|---|---|---|---|---|
| Basal WT | 77 | 77 | 77 | 0 | 0 | 0.0025 |
| Basal C9orf72 KO | 77 | 77 | 77 | 0 | 0 | 0.0025 |
| Basal Smcr8 KO | 77 | 77 | 77 | 0 | 0 | 0.0025 |
| Basal dKO | 77 | 77 | 77 | 0 | 0 | 0.0020 |
| LLOMe WT | 60 | 60 | 60 | 50 (50) | 0 | 0.0025 |
| LLOMe C9orf72 KO | 62 | 62 | 62 | 49 (49) | 0 | 0.0025 |
| LLOMe Smcr8 KO | 63 | 63 | 63 | 0 | 0 | 0.0020 |
| LLOMe dKO | 60 | 60 | 60 | 0 | 0 | 0.0025 |
| **Fig. 5G** | **553** | **553** | **553** | **99 (99)** | **0** | **0.0025** |

- Fig. 5G plots the file's values: every group has as many dots as the file has values, and every value has a dot within 0.0025 μm².
- The bars and error bars agree with the mean ± SEM recomputed from the file to within 0.0024 μm² (for example LLOMe C9orf72 KO: bar 0.968, file mean 0.968; caps 0.910 and 1.025, file mean ∓ SEM 0.911 and 1.026; `python checks.py`, observation 7).

## Figure overlays

Right panel: each value of `5G.xlsx` as a short dash at its height across its group's column (red: reproduced by the generator; blue: other values), and the mean ± SEM recomputed from the file as a black open circle with caps.

![Fig. 5G: published, and with the 5G.xlsx values drawn on top](overlays/figure_5G_overlay.png)

Fig. 5G of Li et al. 2026 (CC BY 4.0), with the 5G.xlsx values drawn on top.

## Supporting observations (`python checks.py`)

1. **Group sizes.** The file holds 77, 77, 77 and 77 basal values and 60, 62, 63 and 60 LLOMe values, within the caption's "n =60 –77".
2. **Dropped draws.** In both blocks every draw above 0.2 is used, in order, and every skipped draw is 0.1638 or less (25 in the WT block, 2 in the C9orf72 KO block).
3. **Cell H39** is 1.000 below its generated value (published 1.044, generated 2.044583).
4. **Cut, not rounded.** Truncation to three decimals reproduces all 50 WT cells with mean 0.5 and SD 0.6 exactly (feasible ranges 0.49997–0.50005 and 0.59992–0.60004); rounding reproduces 21. For C9orf72 KO, truncation reproduces all 49 claimed cells; with SD 0.7 the mean must lie between 1.03431 and 1.03433.
5. **P values.** All six P values in the sheet (0.8736, 0.5641, 0.5906, 0.0197, 0.0062, 0.0027) equal an unpaired two-tailed Student's t test on the full columns, cut to four decimals. The caption's three LLOMe P values are the same numbers. On the 50 generated rows alone, WT vs C9orf72 KO gives P = 0.0351.
6. **Group means and SEM** recomputed from the file: for example LLOMe WT 0.7789 ± 0.0558 and LLOMe C9orf72 KO 0.9682 ± 0.0574.
7. **Figure comparison**: 553 of 553 file values have a plotted dot within ±0.003 μm² (table above).
8. **Unmatched cells.** `rngdetect screen` of G54:G63, H54:H65 and columns C–F, I and J (and of G4:G53) reports 0 hits over 21 sequences (`screen/fig5g_unmatched.screen.json`). Continuing the recipe past the last generated cell (positions 75 onwards for WT, 552 onwards for C9orf72 KO) gives 0 of the 10 and 0 of the 12 remaining cells.
9. **Sliding search of the `set.seed(6)` normal stream** (positions 0–5,999; six consecutive cells; free mean and SD): 24 windows in the C9orf72 KO column, 1 in the WT column, and none in the other six groups or in G54:G63 and H54:H65. The single WT window shows how much dropped draws weaken this search.

## Not explained

- **Cell H39** (1.044) differs from the generated 2.044 by exactly 1.000.
- **G54:G63** (10 cells) and **H54:H65** (12 cells), the last cells of the two generated columns, follow neither the next draws of the stream under the same recipe nor any stream of the detector's index (observations 8 and 9).
- **The other six groups** (basal WT, C9orf72 KO, Smcr8 KO and dKO; LLOMe Smcr8 KO and dKO) are not reproduced by any generator or seed tested (observations 8 and 9). Their values may be measurements, or generated by a recipe, seed or filtering that these searches do not detect: the WT column itself is missed by both searches because of its dropped draws.
- **Stream positions 75–499** are used by no cell found.
- The mean 1.03432 of the C9orf72 KO block is not a round number; how it was chosen is not known.

## Open checks

- The paper's other source-data files, in particular Figure EV3J (lysosome areas of primary microglia, `Figure EV3J Source Data.xlsx`), are not examined in this repository; a search that allows dropped draws (as in the WT column) was not run on them.
- Whether the TEM images behind Fig. 5F/G and the per-lysosome measurements exist could only be answered by the authors' raw data.

## Technical notes

- R's default `rnorm` ("Inversion") uses two 32-bit uniforms per normal: `u = floor(2^27 * u1) + u2`, then the inverse normal of `u / 2^27`. Stream positions here count normals; position 500 starts at uniform 1,000.
- `rnorm(n, mean, sd)` returns `mean + sd * z` in double precision; `replay.py` computes the same expression with NumPy and gets the same doubles as R.
- The screen found the C9orf72 KO column as three blocks (positions 500–515, 519–536, 538–551, 48 cells) with rounding and a fitted mean of about 1.0338; rounding with mean 1.0338 is equivalent to truncation with mean 1.0343. It did not report H20 (position 517, after a dropped draw) or the WT column, whose 25 dropped draws leave no run long enough for its ordered matcher.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 44318_2026_817_MOESM6_ESM.zip, 5G/5G.xlsx | — (R's generator) | R: `set.seed(6)`, then `rnorm(537, 1.0339, 0.7002)` | 519–536 | 18 of 18 |
| F1B2 | 44318_2026_817_MOESM6_ESM.zip, 5G/5G.xlsx | — (R's generator) | R: `set.seed(6)`, then `rnorm(516, 1.03384, 0.69998)` | 500–515 | 16 of 16 |
| F1B3 | 44318_2026_817_MOESM6_ESM.zip, 5G/5G.xlsx | — (R's generator) | R: `set.seed(6)`, then `rnorm(552, 1.0339, 0.7002)` | 538–551 | 14 of 14 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this description |
| `fig5g_lysosome_size.csv` | transcription of `5G.xlsx`, `Sheet1`, cells C4:J80, with the sheet's group names |
| `replay.py` | regenerates the 100 cells with NumPy only (R's generator reimplemented); writes `compare.csv`; exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `compare.csv` | cell, sheet row, group, stream position, published, generated (exact), diff |
| `checks.py` | supporting observations 1–9; writes `figure_comparison.csv` |
| `extract_figure_points.py` | reads the dots, bar tops and error-bar caps of Fig. 5G from the article PDF; writes `fig5g_figure_points.csv` |
| `fig5g_figure_points.csv` | the extracted Fig. 5G marks, in PDF points and μm² |
| `figure_comparison.csv` | per-group comparison of Fig. 5G with `5G.xlsx` |
| `make_overlays.py`, `overlays/figure_5G_overlay.png` | the file's values drawn on Fig. 5G |
| `screen/` | the unmatched columns as screened (`fig5g_unmatched.csv`) and the screen's output |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
Rscript replay.R
python extract_figure_points.py   # needs sources/10.1038--s44318-026-00817-w.pdf
python checks.py
python make_overlays.py           # needs the same PDF
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This research was supported by National Natural Science Foundation of China (32070743 to MY, 32560156 to CP); Yunnan Fundamental Research Projects (202401BF070001-015 to MY, 202401AS070131 to CP); Research Startup Funding of Yunnan University (C1762201000139); The Xingdian Talents Support Program of Yunnan Province (C619300A142); and the 16th Graduate Research and Innovation Project (KC-242410334)."
