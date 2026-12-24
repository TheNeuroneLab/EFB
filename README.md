<div align="center">

# Ex-Funding Prices

### How Perpetual Futures Absorb a Known Payment

Replication code for data extraction, estimation, simulation, and figures

![Python](https://img.shields.io/badge/Python-3.15-3776AB?style=for-the-badge&logo=python&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-2.5-013243?style=for-the-badge&logo=numpy&logoColor=white)
![pandas](https://img.shields.io/badge/pandas-3.1-150458?style=for-the-badge&logo=pandas&logoColor=white)
![SciPy](https://img.shields.io/badge/SciPy-1.18-8CAAE6?style=for-the-badge&logo=scipy&logoColor=white)

![Data](https://img.shields.io/badge/data-public-2E7D32?style=flat-square)
![API key](https://img.shields.io/badge/API_key-not_required-2E7D32?style=flat-square)
![Hardware](https://img.shields.io/badge/hardware-CPU_only-455A64?style=flat-square)

[Overview](#overview) · [Pipeline](#pipeline) · [Quick start](#quick-start) · [Full replication](#full-replication) · [Repository layout](#repository-layout) · [Data](#data-sources)

</div>

---

## Overview

Holders of perpetual futures pay each other **funding** at times and by a formula that are known in advance. This makes funding a clean setting for an old question in finance: when a known payment is made, does the price move by the amount of the payment?

The code rebuilds each payment $F$ from the exchange's published rule,

```math
F = k\,\left[\,P + \mathrm{clamp}(I - P,\,-c,\,c)\,\right], \qquad c = 5 \text{ bp}
```

where $P$ is the average premium of the contract over spot, $I$ the interest component, and $k$ a scale for the payment interval. Exchange caps then limit the payment.

| Design element | What it does |
|:--|:--|
| **Kink** | Inside the band around $I$ the payment does not vary with the premium. Outside it, the payment moves with the premium. |
| **Control hours** | Full hours of the same contracts in which nothing is paid. They remove whatever the premium predicts on its own. |
| **Caps and rule changes** | They separate the payment from the premium behind it. |
| **Sample split** | A discovery sample (`disc`) for exploration and a confirmation sample (`conf`) for the main tests. |

## Pipeline

```mermaid
flowchart LR
    A["Public archives<br/>Binance, Bybit"] --> B["Feature extraction<br/>around every full hour"]
    B --> C["Analysis panel"]
    C --> D["Main tests"]
    C --> E["Simulation"]
    C --> F["Robustness and<br/>extensions"]
    D --> G["results/"]
    E --> G
    F --> G
    G --> H["Figures and tables<br/>tex/gen/"]

    classDef data fill:#E3F2FD,stroke:#1565C0,color:#0D47A1
    classDef work fill:#FFF8E1,stroke:#F9A825,color:#5D4037
    classDef out fill:#E8F5E9,stroke:#2E7D32,color:#1B5E20
    class A,B,C data
    class D,E,F work
    class G,H out
```

## Quick start

**1. Clone and install**

```bash
git clone https://github.com/TheNeuroneLab/EFB.git
cd EFB
pip install -r requirements.txt
```

**2. Create the folders and the archive inventory**

```bash
mkdir -p data/hourly data/december_funding data/book logs results tex/gen
python3 code/00_inventory.py && mv inv.json data/inventory.json
```

**3. Extract the features and run the main analysis**

```bash
code/run_extract.sh          # both samples
python3 code/audit.py        # should report 0 missing
code/run_confirm.sh disc     # discovery sample
code/run_confirm.sh conf     # confirmation sample
```

> [!IMPORTANT]
> The first extraction streams about **67 GB** and stores only the extracted features. After all steps, `data/` holds about **16 GB**.

> [!NOTE]
> The two shell scripts need `zsh`. Scripts that download data read the certificate file `/etc/ssl/cert.pem` (macOS). On another system, change that path first.

## Full replication

Complete the quick start, then run these steps **in order** from the repository root. Loops over shards can also be run in parallel.

<details>
<summary><b>Step 1 · Exploration on the discovery sample</b></summary>

<br/>

```bash
python3 code/02_regimes.py disc
python3 code/03_discovery.py disc
for j in shape mod flow reform stakes; do python3 code/04_explore.py disc $j; done
for j in shape kink edges; do python3 code/05_explore_index.py disc $j; done
```

</details>

<details>
<summary><b>Step 2 · Second venue, simulation, and influence</b></summary>

<br/>

```bash
# Bybit
python3 code/06_bybit.py -1 0 1
for i in 0 1 2 3; do python3 code/06_bybit.py $i 4 8; done
python3 code/12_bybit_test.py

# Size, bias, and power of the estimator
for seed in 1 2 3 4 5; do python3 code/09_montecarlo.py disc $seed 400; done

# Influence, weights, sample statistics, threshold
for p in conf disc; do python3 code/14_influence.py $p; done
python3 code/15_bandwidth_floor.py conf
python3 code/16_stats.py
for p in conf disc bybit; do python3 code/17_threshold.py $p; done
for s in lower upper; do python3 code/17_threshold.py conf $s; done
```

</details>

<details>
<summary><b>Step 3 · Caps, the 2025 formula change, and payment against premium</b></summary>

<br/>

```bash
python3 code/20_caps.py
for j in caps reform years; do python3 code/21_caps_reform.py $j; done
python3 code/25_reform_same.py
python3 code/26_reform_joint.py
for p in conf disc; do python3 code/27_payment_vs_premium.py $p; done
```

</details>

<details>
<summary><b>Step 4 · All Bybit contracts, spot trades, and model checks</b></summary>

<br/>

```bash
# All listed Bybit contracts
python3 code/22_bybit_large.py funding
for i in 0 1 2; do python3 code/22_bybit_large.py fetch $i 3; done
python3 code/24_round2_tests.py bybit

# Binance spot trades
python3 code/23_spot_large.py fetch
python3 code/24_round2_tests.py spot

# Model against the formula change, facts quoted in the text
python3 code/30_model_oos.py
python3 code/32_text_checks.py
```

</details>

<details>
<summary><b>Step 5 · Panel tests, specification curves, and trades by the second</b></summary>

<br/>

```bash
python3 code/40_cache.py
for j in cycle random collapse switch invariance time contracts signs liquid; do
  python3 code/42_round3.py $j
done
for j in kink large; do python3 code/43_speccurve.py $j; done
python3 code/44_costs.py
python3 code/46_band.py

# One-second paths around large settlements
python3 code/41_ticks.py events
for i in 0 1 2; do python3 code/41_ticks.py fetch $i 3; done
python3 code/45_tick_tests.py
```

</details>

<details>
<summary><b>Step 6 · Windows, benchmarks, trading costs, and the hedged gain</b></summary>

<br/>

```bash
python3 code/52_r4cache.py
python3 code/50_windows.py
for j in slopes levels stable; do python3 code/53_bench.py $j; done
for j in caps placebo premise start oos switch; do python3 code/54_r4tests.py $j; done
python3 code/63_switch_matched.py

# Order book snapshots: number of rounds, seconds between rounds
python3 code/56_book.py ROUNDS GAP_SECONDS
for j in index trades; do python3 code/57_split.py $j; done
for j in costs fee; do python3 code/58_costs4.py $j; done
python3 code/61_hedged.py
```

</details>

<details>
<summary><b>Step 7 · December 2026 sample</b></summary>

<br/>

```bash
python3 code/51_december.py SHARD NSHARDS THREADS    # every shard from 0 to NSHARDS-1
python3 code/55_decfunding.py
python3 code/59_fresh.py build
python3 code/59_fresh.py test
python3 code/62_fresh_diag.py
```

</details>

<details>
<summary><b>Step 8 · Figures and tables</b></summary>

<br/>

TikZ and LaTeX source is written to `tex/gen/`.

```bash
python3 code/13_figures.py conf
for j in reform caps spot sign; do python3 code/28_round2_figdata.py $j; done
python3 code/29_round2_tex.py
python3 code/31_exhibits.py
python3 code/47_round3_tex.py
python3 code/48_spec_figure.py
```

</details>

> [!WARNING]
> Some output will differ from the paper:
> - The exchange archives grow over time. An inventory made today can list more months than the main sample, which ends in November 2026.
> - `56_book.py` reads the live order book, so its quotes cannot be reproduced exactly later.
> - Final layout changes to some figures and tables were made afterwards and are not part of this code.

## Repository layout

```text
EFB/
├── code/
│   ├── run_extract.sh       feature extraction, both samples
│   ├── run_confirm.sh       panel, main tests, secondary analyses, model
│   ├── lib.py, r4lib.py     shared loading and estimation functions
│   ├── audit.py             completeness of the extracted features
│   ├── 00 to 05             inventory, extraction, exploration
│   ├── 06 to 17             panel, main tests, simulation, first figures
│   ├── 20 to 32             caps, formula change, Bybit, spot trades
│   ├── 40 to 48             panel tests, specification curves, one-second data
│   └── 50 to 63             windows, benchmarks, costs, December 2026
├── requirements.txt
└── README.md
```

The scripts write to `data/`, `logs/`, `results/`, and `tex/`, which are not tracked by Git. The design documents named in some comments (`DESIGN.md`, `DESIGN_4.md`) are not in this repository.

## Data sources

| Source | Content | Access |
|:--|:--|:--|
| [Binance public archives](https://data.binance.vision) | Funding, premium index, spot index, prices, and trades | Public download |
| [Binance API](https://developers.binance.com) | December 2026 funding and order book snapshots | Public endpoints |
| [Bybit API, version 5](https://bybit-exchange.github.io/docs/v5/intro) | Funding, prices, and premium index of linear perpetuals | Public endpoints |

---

<div align="center">

Questions or problems? [Open an issue](https://github.com/TheNeuroneLab/EFB/issues)

</div>
