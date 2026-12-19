# monteverde_resp

Reproducible analyses for a response to Surovell et al. (2026), "A mid-Holocene age for
Monte Verde challenges the timeline of human colonization of South America",
*Science* 391, 1283–1288, [doi:10.1126/science.adw9217](https://doi.org/10.1126/science.adw9217).

The repository holds code, small transcribed input tables and the outputs they produce.
It does not redistribute the paper, its supplements or any other publisher file.
Those are fetched from their original sources and verified by checksum.

## What is tested

| Analysis | Input | Output |
|---|---|---|
| Coevalness test of the MV-II radiocarbon dates (SM Section S7): the published procedure replicated, a forward measurement model, leave-one-out tests and Ward & Wilson tests | `data/transcribed/mv2_radiocarbon_dates.csv`, SHCal20 | Section 1 of the log, `fig1_coevalness_null.png` |
| Luminescence (SM Table S6): error propagation, dose-rate reconstruction, water-content sensitivity, and a simulation of MAM-3 standard errors | `data/transcribed/osl_table_s6.csv` | Section 2 of the log, `fig3_osl_mam3_se.png` |
| Tephra geochemistry (Data S1): major oxides recalculated from LA-ICP-MS concentrations, a conservative volcanic-glass screen, Zr/Th and Zr/Nb | Data S1 | Section 3 of the log, `fig2_tephra_screen.png` |

## Reproduce

Requires [uv](https://docs.astral.sh/uv/) (it installs Python and the pinned packages).

```bash
git clone https://github.com/allyssonallan/monteverde_resp.git
cd monteverde_resp
uv run scripts/fetch_data.py
uv run analysis/response_analyses.py
```

The second command takes about two minutes. It rewrites `results/results_log.txt` and the
three figures. Random seeds are fixed and package versions are pinned in
`analysis/response_analyses.py.lock`, so the log should match the committed one exactly.

### Inputs and where they come from

| File (in `data/raw/`) | Source | Fetched by script? |
|---|---|---|
| `shcal20.14c` | Hogg et al. (2020), [doi:10.1017/RDC.2020.59](https://doi.org/10.1017/RDC.2020.59); <https://intcal.org/curves/shcal20.14c>, with the byte-identical copy in the [rcarbon](https://github.com/ahb108/rcarbon) package as fallback | Yes |
| `science.adw9217_data_s1.xlsx` | Data S1 of Surovell et al. (2026), under "Supplementary Materials" at <https://doi.org/10.1126/science.adw9217> | Usually not: see below |

The publisher's site refuses scripted downloads. When that happens, `fetch_data.py` says so.
Download Data S1 in a browser, save the `.zip` (or the `.xlsx` inside it) to `data/raw/`
under its original name, and run `fetch_data.py` again. It checks every file against
`data/SHA256SUMS` and stops if one differs.

`data/transcribed/` holds values typed in from published tables, because those tables exist
only as PDF. Each row of the radiocarbon table names its source. The luminescence table is
SM Table S6 of Surovell et al. (2026), plus the sample depths given in SM Table S4.

## Known limits

- SM Section S7 used 18 dates but does not list them. The 16 dates here are those in SM
  Table S7 that reproduce the published range of 1,775 radiocarbon years. Under the same null
  model, P-values for 16 dates are lower bounds on the 18-date values.
- The single-grain luminescence data are not public. The MAM-3 simulation uses synthetic
  dose distributions matched to published summary statistics, and its results are
  indicative only. Figure 3 labels those points as simulated.
- The dose-rate reconstruction uses approximate beta-attenuation factors.

## Layout

```
scripts/fetch_data.py            download and verify inputs
analysis/response_analyses.py    all analyses and figures
analysis/response_analyses.py.lock   pinned package versions
data/SHA256SUMS                  checksums of the external inputs
data/transcribed/                tables transcribed from the publications
results/                         output log and figures
```

## References

- Hogg, A. G. et al. (2020). SHCal20 Southern Hemisphere calibration, 0–55,000 years cal BP. *Radiocarbon* 62, 759–778.
- Surovell, T. A. et al. (2026). *Science* 391, 1283–1288.
- Ward, G. K. & Wilson, S. R. (1978). Procedures for comparing and combining radiocarbon age determinations. *Archaeometry* 20, 19–31.
- Galbraith, R. F. et al. (1999). Optical dating of single and multiple grains of quartz from Jinmium rock shelter. *Archaeometry* 41, 339–364.
