# EFB
Ex-Funding Prices: How Perpetual Futures Absorb a Known Payment

Code for data extraction, estimation, simulation, and figures. Settlement hours of perpetual futures, when funding is paid, are compared with full hours of the same contracts when nothing is paid.

## Requirements
- Python 3 and `pip install -r requirements.txt`. Versions used: Python 3.15.2, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1.
- `zsh` for the two shell scripts.
- All data are public and no API key is needed.
- The scripts read the certificate file `/etc/ssl/cert.pem` (macOS). On another system, change that path in the scripts that download data.
- The first extraction streams about 67 GB and stores only the extracted features. The full `data/` folder grows to about 16 GB.

## Setup
```
mkdir -p data/hourly data/december_funding data/book logs results tex/gen
python3 code/00_inventory.py && mv inv.json data/inventory.json
```
The exchange archives grow over time, so an inventory made today lists more months than the one used for the paper, whose main sample ends in November 2026.

## Order of the scripts
Run everything from the repository root, in this order. `conf` is the confirmation sample and `disc` the discovery sample. `N M` is shard N of M.

| Step | Scripts |
|---|---|
| Binance features | `code/run_extract.sh`, then `audit.py`, which should report 0 missing |
| Exploration on the discovery sample | `02_regimes.py`, `03_discovery.py`, `04_explore.py`, `05_explore_index.py` |
| Panel, main tests, secondary analyses, model | `code/run_confirm.sh disc`, `code/run_confirm.sh conf` |
| Bybit | `06_bybit.py -1 0 1`, then shards `0 4 8` to `3 4 8`, then `12_bybit_test.py` |
| Simulation | `09_montecarlo.py disc SEED 400`, seeds 1 to 5 |
| Influence, weights, statistics, threshold | `14_influence.py {conf,disc}`, `15_bandwidth_floor.py conf`, `16_stats.py`, `17_threshold.py {conf,disc,bybit}`, `17_threshold.py conf {lower,upper}` |
| Caps, 2025 formula change, years | `20_caps.py`, `21_caps_reform.py {caps,reform,years}`, `25_reform_same.py`, `26_reform_joint.py` |
| Payment against premium | `27_payment_vs_premium.py {conf,disc}` |
| Bybit, all listed contracts | `22_bybit_large.py funding`, then `fetch 0 3` to `fetch 2 3`, then `24_round2_tests.py bybit` |
| Binance spot trades | `23_spot_large.py fetch`, then `24_round2_tests.py spot` |
| Model against the formula change, facts in the text | `30_model_oos.py`, `32_text_checks.py` |
| Panel cache and tests | `40_cache.py`, `42_round3.py {cycle,random,collapse,switch,invariance,time,contracts,signs,liquid}`, `43_speccurve.py {kink,large}`, `44_costs.py`, `46_band.py` |
| Trades by the second | `41_ticks.py events`, then `fetch 0 3` to `fetch 2 3`, then `45_tick_tests.py` |
| Windows, benchmarks, robustness | `52_r4cache.py`, `50_windows.py`, `53_bench.py {slopes,levels,stable}`, `54_r4tests.py {caps,placebo,premise,start,oos,switch}`, `63_switch_matched.py` |
| Spot response, trading costs, hedged gain | `56_book.py ROUNDS GAP_SECONDS`, `57_split.py {index,trades}`, `58_costs4.py {costs,fee}`, `61_hedged.py` |
| December 2026 | `51_december.py SHARD NSHARDS THREADS`, `55_decfunding.py`, `59_fresh.py build`, `59_fresh.py test`, `62_fresh_diag.py` |
| Figures and tables (TikZ and LaTeX source in `tex/gen/`) | `13_figures.py conf`, `28_round2_figdata.py {reform,caps,spot,sign}`, `29_round2_tex.py`, `31_exhibits.py`, `47_round3_tex.py`, `48_spec_figure.py` |

`lib.py` holds the shared loading and estimation functions, and `r4lib.py` those of the later tests. Numerical output goes to `results/`.

## Notes
- `56_book.py` reads the live order book, so its quotes cannot be reproduced exactly at a later date.
- Final layout changes to some figures and tables were made afterwards and are not part of this code.
- `DESIGN.md` and `DESIGN_4.md`, named in some comments, are the design documents of the study. They are not in this repository.

## Data sources
- Binance public archives: https://data.binance.vision
- Bybit public API, version 5
