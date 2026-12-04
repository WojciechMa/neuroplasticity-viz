# f-I curves of excitatory and inhibitory neurons, and a leak-conductance perturbation in models

This is our report for Assignment 14* (computational). Sections 1 to 3 follow the three tasks in order, and section 4 sums them up. Section 5 gives our hypothesis, section 6 our contributions and reflections, and section 7 where we used AI. The details of our methods and choices are in [plan.md](plan.md). All numbers and figures come from the scripts in [scripts/](../scripts/), run in order 01 to 04.

## 1. Task 1: Patch-seq cells with both electrophysiology and transcriptomic data

- **Source:** Allen Institute Patch-seq recordings from mouse visual cortex. Only cells that have both a current-clamp recording (NWB file on DANDI) and a transcriptomic type (t-type) are used.
  - Inhibitory cells: Gouwens et al. 2020, DANDI 000020.
  - Excitatory cells: Sorensen et al. (2026), with the per-cell DANDI download links from `exc_patchseq_file_manifest.csv` in AllenInstitute/exc_vis_manuscript.
- **Sample:** 50 randomly drawn cells per group, 100 NWB files in total (about 3 GB).
- **Stimulus:** 1-s current steps only. They come from two recording protocols:
  - The newer protocol (42 E, 28 I) stops at about rheobase + 60 pA.
  - The older protocol (8 E, 21 I, plus 1 I cell recorded with both) goes much higher.
- **Quality control:** sweeps with an unstable or noisy baseline, and sweeps from aborted recordings (padded with exact zeros), are dropped. All 100 cells pass the cell-level checks.

The snippets in this report are condensed from [src/fi_analysis/](../src/fi_analysis/) and run from `assignment/` after scripts 01 and 02.

<details><summary>How the cells are selected</summary>

```python
from fi_analysis import data_access
from fi_analysis.cell_class import classify_ttype

# Joins the t-type tables with the ephys file lists: only cells with BOTH modalities survive.
cells = data_access.load_cells()
cells["cell_class"] = cells["t_type"].map(classify_ttype)   # "E", "I" or None (non-neuronal)
sample = (
    cells.dropna(subset=["cell_class"])
    .sample(frac=1, random_state=0)   # fixed seed: the same 100 cells on every run
    .groupby("cell_class").head(50)   # first 50 E and first 50 I of the shuffled table
)
```

</details>

<details><summary>How the current-clamp sweeps are read from an NWB file</summary>

```python
import h5py
from fi_analysis import config

with h5py.File("data/raw/975488333.nwb", "r") as f:   # file name = ephys session ID
    for sweep in f["acquisition"].values():
        if sweep.attrs.get("neurodata_type") != "CurrentClampSeries":
            continue
        stimulus = sweep.attrs["stimulus_description"]
        if not stimulus.startswith(config.LONG_SQUARE_STIMULI):
            continue                    # keep only the 1-s current-step protocols
        v_mv = sweep["data"][:] * sweep["data"].attrs["conversion"] * 1e3   # stored in V, converted to mV
        print(sweep.attrs["sweep_number"], stimulus)

# 4-8   X1PS_SubThresh_DA_0      (hyperpolarising/subthreshold steps)
# 16-17 X3LP_Rheo_DA_0           (steps around rheobase)
# 18-20 X4PS_SupraThresh_DA_0    (suprathreshold steps)
```

The full loader ([ephys.py](../src/fi_analysis/ephys.py)) also reads the injected current from `stimulus/presentation`, checks that the step lasts 1 s, and drops aborted sweeps.

</details>

## 2. Task 2: E/I classification from transcriptomic labels and empirical f-I curves

### 2.1 Classification

Each cell's E/I label comes from its t-type subclass (for example `Sst …` → I, `L5 ET …` → E).

<details><summary>How a t-type is turned into an E/I label</summary>

```python
from fi_analysis.cell_class import classify_ttype

# Only the first word of the t-type (the subclass) matters:
# a GABAergic subclass (Lamp5, Sncg, Vip, Sst, Pvalb, Serpinf1, Meis2) -> I, a layer name (L2/3, L5, ...) -> E.
classify_ttype("L5 ET VISp C1ql2 Cdh13")   # 'E'
classify_ttype("Sncg Vip Itih5")           # 'I'
classify_ttype("Astro Aqp4")               # None: non-neuronal, excluded
```

</details>

| Group | Subclasses in the sample |
|---|---|
| E | L6 21, L5 20, L2/3 4, L4 4, L6b 1 |
| I | Sst 22, Lamp5 11, Pvalb 7, Vip 6, Sncg 3, Serpinf1 1 |

The groups are not balanced across subclasses. E is dominated by deep-layer cells (L5/L6) and I by Sst cells, which reflects the Patch-seq datasets rather than the cortex. The E/I differences below therefore also partly reflect subclass composition.

### 2.2 Empirical f-I curves

![Empirical f-I curves](../results/figures/empirical_fi.png)

*Thin lines: single cells. Thick lines: group mean ± SEM in 20-pA current bins (each cell averaged within a bin first); bins with fewer than 5 cells are hidden. Grey band (right panel): rheobase to rheobase + 60 pA, the range every cell covers, used for all statistics.*

- **Absolute current (left):** E and I cells start firing at similar currents. Above about 150 pA the I curve rises more steeply but only older-protocol cells reach these currents, so this part rests on fewer, different cells.
- **Current above rheobase (right):** within the shared range, I cells fire faster for the same extra current.

<details><summary>How one cell's f-I curve, rheobase and slope are obtained (E representative)</summary>

```python
import numpy as np
import pandas as pd

# One row per cell and step amplitude; rate = spikes during the 1-s step / 1 s (repeats averaged).
points = pd.read_csv("data/processed/fi_points.csv")
fi = points[points["cell_id"] == 975488333]
# current_pa:  90  100  120  140  160
# rate_hz:      0    3    8   11   14

rheobase = fi.loc[fi["rate_hz"] > 0, "current_pa"].min()          # lowest step with a spike: 100 pA
shared = fi[fi["current_pa"].between(rheobase, rheobase + 60)]   # shared range: 100-160 pA, 4 points
slope = np.polyfit(shared["current_pa"], shared["rate_hz"], 1)[0]  # linear fit: 0.18 Hz/pA
```

Spikes are upward crossings of $dV/dt$ = 20 mV/ms that reach at least −20 mV ([ephys.py](../src/fi_analysis/ephys.py)).

</details>

### 2.3 E vs I comparison

Features are compared over the shared range with a two-sided Mann-Whitney U test, for all cells and again for the newer-protocol cells only, to rule out protocol mixing.

| Feature | Median E | Median I | p (all, 50/50) | p (newer protocol only, 42/28) |
|---|---|---|---|---|
| f-I slope, rheobase to +60 pA (Hz/pA) | 0.175 | 0.248 | 0.022 | 0.011 |
| Rate at rheobase + 60 pA (Hz) | 12 | 16 | 0.052 | 0.008 |
| Rheobase (pA) | 100 | 110 | 0.47 | 0.41 |
| Input resistance (MΩ) | 136 | 172 | 0.004 | 0.015 |
| Membrane time constant (ms) | 15.6 | 10.1 | 0.001 | 0.036 |
| Resting potential (mV) | −70.9 | −67.9 | 0.050 | 0.12 |
| Spike threshold (mV) | −34.4 | −34.3 | 0.94 | 0.20 |
| Post-spike trough (mV) | −47.1 | −50.2 | 0.003 | 0.011 |

<details><summary>How a p-value in the table is computed (f-I slope)</summary>

```python
import pandas as pd
from scipy.stats import mannwhitneyu

cells = pd.read_csv("data/processed/cell_summaries.csv")   # one row per cell, all features
e = cells.loc[cells["cell_class"] == "E", "fi_slope_shared_hz_per_pa"]
i = cells.loc[cells["cell_class"] == "I", "fi_slope_shared_hz_per_pa"]
# Rank-based test: no normality assumption, robust to the outliers in the feature plots.
mannwhitneyu(e, i, alternative="two-sided").pvalue   # 0.022
```

</details>

![Feature distributions](../results/figures/features_e_vs_i.png)

- E and I cells have about the same rheobase, but the I f-I curve is about 40 % steeper.
- I cells have a higher input resistance (less total leak, about 20 %), a shorter time constant and a deeper post-spike trough.
- The newer-protocol-only comparison gives the same picture for the main features (slope, input resistance, trough), so protocol mixing alone does not explain the differences. The evidence is weaker for some features in this smaller subset (time constant p = 0.036, resting potential p = 0.12).
- **Multiple comparisons.** The p-values in the table are not corrected for testing 8 features. With a Bonferroni correction (threshold 0.05/8 = 0.00625), the input resistance, time constant and post-spike trough differences remain significant in the full sample, while the f-I slope difference (p = 0.022) does not. In the newer-protocol subset no feature survives a Bonferroni or Holm correction (smallest p = 0.008). With a Benjamini-Hochberg correction (5 % false discovery rate) the slope difference remains significant in both analyses, in the full sample only narrowly (p = 0.022 against a cutoff of 0.025). The slope result should therefore be read as suggestive, not firmly established.
- **Dataset confound.** E cells come from Sorensen et al. and I cells from Gouwens et al., so cell class is partly mixed up with dataset (donor mice, recording period, protocol). The split by protocol checks only one part of this.
- **Independence.** Cells from the same mouse are not independent, but the Mann-Whitney test treats every cell as an independent sample, so the p-values may be too small.

## 3. Task 3: Leak-conductance perturbation in LIF and HH-type models

This part is a model-based "what if $g_L$ were different?" for one representative cell per group. It is not evidence that any recorded cell changed its leak through activity-dependent plasticity.

### 3.1 Representative cells and setup

For each group, the representative is the cell closest to the group median in rheobase and shared-range slope:

| | Cell | t-type | $R_{in}$ (MΩ) | $\tau_m$ (ms) | $E_L$ (mV) | Rheobase (pA) |
|---|---|---|---|---|---|---|
| E | 975488333 | L5 ET VISp C1ql2 Cdh13 | 92 | 16.2 | −63.3 | 100 |
| I | 862596156 | Sncg Vip Itih5 | 157 | 10.0 | −71.3 | 110 |

"Cell" is the ephys session ID, which is also the NWB file name. The Allen specimen IDs, used on celltypes.brain-map.org, are 975488447 (E) and 862596299 (I).

<details><summary>How the representative cells are chosen and where their parameters come from</summary>

```python
import pandas as pd

cells = pd.read_csv("data/processed/cell_summaries.csv")
for cls, group in cells.groupby("cell_class"):
    x = group[["rheobase_pa", "fi_slope_shared_hz_per_pa"]]
    z = (x - x.median()) / x.std(ddof=0)                 # distance from the group median, in SDs
    rep = group.loc[z.pow(2).sum(axis=1).idxmin()]       # cell closest to the median in both features
    print(cls, rep["cell_id"], rep["t_type"])

# E 975488333 L5 ET VISp C1ql2 Cdh13   (distance 0.003; next: another L5 ET cell, 0.011)
# I 862596156 Sncg Vip Itih5           (distance 0.008; next: an Sst cell, 0.020)
```

The other table columns are measured per cell in [ephys.py](../src/fi_analysis/ephys.py):

- $R_{in}$: slope of the steady-state voltage change against current over the hyperpolarising steps.
- $\tau_m$: exponential fit from the onset of a hyperpolarising step to 90 % of its peak (median over steps).
- $E_L$: median membrane potential in the 100 ms before the steps.

</details>

- Both models take $g_L = 1/R_{in}$, $C = \tau_m/R_{in}$ and $E_L$ directly from the cell.
- Each perturbation scales one conductance by 0.5, 0.75, 1, 1.5 or 2 and keeps everything else fixed, including $C$.
- The E representative is not typical in input resistance (92 MΩ against a group median of 136 MΩ; the I representative has 157 MΩ against 172 MΩ), because representatives were chosen by rheobase and slope, not by passive properties. Since the perturbation changes exactly this quantity, the leak results below illustrate what happens in these two cells and may not hold for the groups.
- One cell per group, with only 4 f-I points each in the shared range, so other cells may respond differently. The I representative is a Sncg cell, while the I group is mostly Sst; the runner-up was an Sst cell, so this choice is a close call.

### 3.2 Leaky integrate-and-fire (LIF) model

![LIF leak perturbation](../results/figures/lif_leak_perturbation.png)

- **Fit:** $V_{th}$ is set so the model's rheobase matches the cell's. $V_r$ and $t_{ref}$ are fitted to the recorded points (E: −83 mV, 62 ms; I: −91 mV, 54 ms).
- **Fit quality:** poor (RMSE 2.6 Hz for E, 4.4 Hz for I). The LIF has no adaptation, so its rate jumps at rheobase and then saturates, while the real cells' rate rises gradually. The long $t_{ref}$ is an effective stand-in for adaptation, not a real refractory period.
- **Effect of leak:**
  - Rheobase is exactly proportional to $g_L$ ($I_{rh} = g_L(V_{th}-E_L)$).
  - More leak also lowers the shared-range slope: E ×1.27 at half the leak and ×0.74 at double the leak; I ×1.39 and ×0.68.

<details><summary>How the leak perturbation is run (E representative)</summary>

```python
from dataclasses import replace

import numpy as np
import pandas as pd
from fi_analysis.model import fit_lif, lif_rate_hz, passive_parameters

rep = {"cell_id": 975488333, "R_in": 92.4, "tau": 16.2, "E_L": -63.3}   # from the table in 3.1
points = pd.read_csv("data/processed/fi_points.csv")
fi = points[points["cell_id"] == rep["cell_id"]]

g_L, C = passive_parameters(rep["R_in"], rep["tau"])   # g_L = 1/R_in = 10.8 nS, C = tau_m * g_L = 175 pF
# Fits only V_th, V_reset and t_ref to the recorded f-I points; C, g_L and E_L stay as measured.
base = fit_lif(fi["current_pa"], fi["rate_hz"], C=C, g_L=g_L, E_L=rep["E_L"])

currents = np.arange(0, 401)   # pA
for scale in (0.5, 0.75, 1.0, 1.5, 2.0):
    model = replace(base, g_L=base.g_L * scale)   # the perturbation: ONLY g_L changes
    rates = lif_rate_hz(currents, model)           # analytic LIF rate for each constant current
    print(scale, model.rheobase)                   # g_L * (V_th - E_L)

# 0.5 -> 47.5 pA, 0.75 -> 71.3 pA, 1 -> 95 pA, 1.5 -> 142.5 pA, 2 -> 190 pA: rheobase proportional to g_L
```

The model rheobase at ×1 (95 pA) lies midway between the last silent step (90 pA) and the first spiking step (100 pA). The HH-type model is perturbed the same way, by scaling one conductance in a copy of the fitted parameters ([model.py](../src/fi_analysis/model.py)).

</details>

### 3.3 Hodgkin-Huxley-type model (Na, K and M channels)

- **Model:** single compartment with Na and delayed-rectifier K channels (Traub-type kinetics) and a slow M-type K current, from the minimal cortical models of Pospischil et al. 2008. Templates: "regular spiking" for E, "fast spiking" for I. Channel densities are scaled to the cell's membrane area. The fast-spiking template is an approximation for the I cells: only 7 of the 50 are Pvalb (the classic fast-spiking type), most are Sst, and the I representative is a Sncg cell.
- **Fit:** grid search over the kinetic offset $V_T$ and $\bar g_M$; the other kinetics and densities come from the literature, so absolute rates are approximate.

| | Template | $V_T$ (mV) | $\bar g_M$ (nS) | RMSE (Hz) |
|---|---|---|---|---|
| E | RS | −60 | 8.8 | 1.1 |
| I | FS | −64 | 12.7 | 1.4 |

- **Fit quality:** much better than the LIF, because the M current produces the gradual rate increase. The model's rheobase is 20 to 30 pA below the recorded one.

![HH perturbation](../results/figures/hh_perturbation.png)

| Scaled conductance | Rheobase (×0.5 → ×2) | Shared-range slope (×0.5 → ×2) |
|---|---|---|
| Leak $g_L$ | E 45 → 160 pA, I 45 → 160 pA | E 0.169 → 0.176 Hz/pA (≤ 7 % change), I 0.238 → 0.190 Hz/pA |
| Na $\bar g_{Na}$ | E 95 → 65 pA, I 90 → 70 pA | E 0.221 → 0.159 Hz/pA, I 0.273 → 0.185 Hz/pA |
| Delayed-rectifier K $\bar g_K$ | unchanged (80 pA) | E 0.137 → 0.233 Hz/pA, I 0.167 → 0.282 Hz/pA |

- **Resolution:** rheobase is read off a 5-pA current grid, so equal values mean "within 5 pA". On a 0.5-pA grid the leak row is E 44 → 155.5 pA and I 44.5 → 157 pA: the two cells' rheobases are similar but not identical.
- **Leak:** shifts the curve sideways. Rheobase scales almost proportionally, while the gain barely changes (E) or changes modestly (I, from +13 % to −10 %).
- **Na and K (for comparison):** Na acts mainly near threshold; delayed-rectifier K leaves rheobase unchanged and changes the gain.

### 3.4 Comparison: does leak act the same way in both models, and can it explain the E/I difference?

![Leak effect in both models](../results/figures/leak_effect_lif_vs_hh.png)

- **Rheobase:** both models agree that leak sets the rheobase, roughly in proportion to $g_L$.
- **Slope:** they disagree. In the LIF more leak lowers the gain (doubling $g_L$ lowers the slope by 26 % for E and 32 % for I; halving it raises the slope by 27 % and 39 %), because the leak current at $V_r$ grows with $g_L$. In the HH-type model the inter-spike trajectory is dominated by the K and M currents, so leak has little effect on the gain. So in our models leak mostly shifts the curve sideways (it acts subtractively) instead of changing its gain (divisively), which matches Holt & Koch (1997).
- **Leak alone does not turn the E curve into the I curve:**
  - At the level of group medians the I cells have about 20 % less leak than the E cells (the two representative cells differ by about 40 %, see 3.1). In the models, 0.75 × $g_L$ lowers rheobase by about 20 to 25 % and raises the slope by 12 to 21 % (LIF) or under 10 % (HH-type).
  - The data instead show the same rheobase and a slope about 40 % higher.
  - In the HH-type model a slope difference of that size needs different K-channel properties (delayed-rectifier K and M current), which fits the deeper post-spike trough of the I cells.
- **The rheobase points the same way:** from passive properties alone, rheobase ≈ $(V_{thr}-V_{rest})/R_{in}$. The I cells rest about 4 mV closer to threshold and leak less, so this estimate is about 30 % lower for them (group medians 194 vs 273 pA; only the ratio matters, because the membrane is not passive near threshold and the absolute values overestimate rheobase in both groups). Their measured rheobase is not lower (110 vs 100 pA), which suggests that currents other than leak, for example K currents active below threshold, delay firing in the I cells.

## 4. Summary

- **Task 1 (data):** 100 Allen Patch-seq cells from mouse visual cortex (50 E, 50 I) with both a current-clamp recording and a t-type; 1-s current steps; all cells pass QC.
- **Task 2 (E/I f-I curves):** E and I cells start firing at the same current (rheobase 100 vs 110 pA), but I cells have a steeper f-I curve (0.248 vs 0.175 Hz/pA), a higher input resistance, a shorter time constant and a deeper post-spike trough. The direction is the same in the newer-protocol cells alone. After Bonferroni correction only input resistance, time constant and trough remain significant in the full sample, and nothing in the newer-protocol subset; with a 5 % false discovery rate correction the slope difference remains significant in both. E and I cells come from different datasets, so class is partly confounded with dataset.
- **Task 3 (leak perturbation):** in both models leak mainly sets the rheobase, roughly in proportion to $g_L$, and so shifts the f-I curve sideways. Its effect on the gain depends on the model: in the LIF, doubling or halving $g_L$ changes the slope by about 26 to 39 %; in the HH-type model the change is at most about 7 % for E and +13 % to −10 % for I.
- **Main conclusion:** in our models, the lower leak of I cells does not by itself reproduce their steeper f-I curve. In the HH-type model the gain is set mainly by K conductances, so the E/I difference more likely involves K-channel properties. The rheobase gives the same hint: from their passive properties the I cells should start firing at about 30 % less current than the E cells, but they do not. The I model uses a fast-spiking template, although most I cells are Sst. This is a model-based hypothesis: the simulations perturb one fitted cell per group and do not show activity-dependent plasticity in the recorded cells.

## 5. Hypothesis

We have investigated current leak related to K2P two-pore domain potassium channel. Considering the result that the firing rate of I cell more increased rapidly when current was increased compared with E cell, we assume that the more relative channel which can explain it are Kv channels or Kir channels among them since those are associated with timing of firing. There are N-type inactivation and C-type inactivation, which is slower than N-type inactivation (Bett et al., 2011).
Therefore, one of the most possible hypotheses is this: I cell has more N-type inactivation rather than C-type so rapid inactivation after activation can happen while E cell has mainly C-type inactivation.

## 6. Contributions and reflections

### Nanako Ono

**Contribution:** Hypothesis, which can explain the result.

**Reflection:** Searching the characteristics of E-cells, I-cells and K channel  during considering a hypothesis, I have learnt the category (excitatory or inhibitory) is classified based on how it affects another neuron. Contrary to my expectation, inhibitory neuron doesn’t necessarily mean the neuron itself unlikely tend to fire. Which means, being likely affected by another neuron and affecting likely to another neuron are distinct characteristics.

The f-I curves reveal that I-cells have a higher resistance to firing than E-cells, and that once they begin to fire vigorously, they tend toward an inactive state. The differences between E-cells and I-cells are rooted in the specific types of K+ channels present; these channels vary in terms of their activation thresholds, as well as the timing of their activity whether they function before, during, or after the firing event. That makes neural function more diverse and flexible to adjust depending on brain state or sudden stimulation.

Just as genetic information was treated as a label in this instance, I also learned that because a cell’s genetic information plays a role in neurotransmission, functional deficits—such as those affecting hearing or resulting in disease which can also be linked to genetics.

Some characteristics and molecular structures of K channels have only recently been discovered, and since not everything about them is fully understood, it is possible that there are unseen factors at play even if our hypothesis turns out to be incorrect.

### Maciej Mąkosa

**Contribution:** wrote the first set of hypotheses, found the Patch-seq data sources and cell labels, reviewed Wojtek's report v2 (checking numbers and statistics), prepared the fixes in report v3, and uploaded it to GitHub.

**Reflection:** I expected this course to be about general thinking on neuroplasticity, not strict modelling. It turned out to be a mix of artificial intelligence and biology, close to AI in medicine and biology. Building simple neuron models showed me how a neuron's firing can be described with a few parameters, and how changing one of them, like the leak, shifts the response. In our models, more leak mainly moved the rheobase (the smallest current that makes the cell fire), while the steepness of the f-I curve depended more on potassium channels. I did not expect that, and I learned it by running the models and not from a textbook. But a simulation is still a simulation. However carefully we fit it, I do not think any model will match what a real brain does. The other surprise was the recordings. I thought we would work with plain numbers, but the recordings of the neurons firing are the evidence itself, and the way we show them changes what a reader can see. I also learned how easy it is to claim too much. Our excitatory and inhibitory cells came from different datasets, cells from the same mouse are not independent, and after correcting for multiple tests only some differences held up. So our models only suggest an explanation, and one fitted cell per group is not enough to say what really differs between the two cell types. Finally, working on code together through GitHub was new for me.

### Wojciech Majek

**Contribution:** set up the repository; wrote the analysis pipeline ([src/fi_analysis/](../src/fi_analysis/), scripts 01 to 04, tests): data download from DANDI, NWB sweep reading, spike detection, f-I curves, rheobase and slope, E/I classification, the representative-cell choice, and the LIF and HH-type model fits with the leak perturbation; produced the figures; wrote report v1 and v2 (restructured into Task 1 to 3 sections, a summary, and code snippets for the key steps); merged everyone's contributions into the repository.

**Reflection:** I chose this assignment because I like working with data and had never had the opportunity to work with this kind of data. Some of the nomenclature was somewhat new to me, although I should already have known it ("rheobase", t-type names like L5 ET or Sst), and it took me some time to map these terms to their correct meaning. I took responsibility for the analysis pipeline: downloading and preprocessing the data, computing the f-I curves and fitting the models. While preprocessing, I found that aborted recordings were padded with zeros. These zeros were not a real recording, but they looked like a trace without spikes, so I had to mark and drop these sweeps; otherwise the f-I curves would have been wrong. From the models I learned that leak sets how much current a cell needs before it starts firing, while K channels mostly set how quickly its firing rate rises after that.

## 7. Where we used AI

### Maciej Mąkosa

(1) helped to formulate sentence with research to generating an initial list of seven hypotheses; (2) identifying relevant datasets and providing explanations of recordings, F-I curves, and the models; (3) reviewing report v2, verifying numerical results and statistical calculations using code, and suggesting improvements for report v3, including multiple-comparison wording, limitations, reference updates, and minor language corrections; (4) assisting with the preparation of a draft reflection.

My assessment is that the assistant saved considerable time and helped identify genuine inconsistencies, including the Bonferroni statement and the "up to 30%" claim. However, it also initially recommended an unsuitable dataset, which was identified only through independent data verification. Therefore, its numerical results and claims must always be independently reproduced and checked, and its assistance cannot replace our own understanding of the models and analyses.

### Nanako Ono

(1) clarifying the characteristics of cells and K channels.
I asked GenAI to explain to me about the characteristics and the system those work while I avoid to let it suggest exact answer.



### Wojciech Majek

GitHub Copilot (agent mode in VS Code) for (1) writing and debugging the pipeline code and tests; (2) running the scripts and checking numbers against the outputs (for example, re-running the HH-type model on a finer 0.5-pA grid to confirm that the similar E and I leak rheobases are real and not a copy-paste); (3) Git and GitHub housekeeping. It saved time when writing the scripts, but it was not always right. For example, it explained the similar rheobase of E and I cells by a more negative resting potential in I cells. This was true only for the two representative cells; the group medians showed the opposite, with I cells resting about 3 mV higher. Its claims therefore had to be checked against the data. For the same reason, I asked it to re-run the HH-type model on a finer grid when the E and I values in the table looked identical.

## Reproduce

From `assignment/`:

```
pip install -e .[dev]
python scripts/01_fetch_data.py         # about 3 GB download
python scripts/02_build_fi_curves.py
python scripts/03_leak_perturbation.py
python scripts/04_hh_model.py
pytest
```

## References

- Gouwens N. W. et al. (2020). Integrated morphoelectric and transcriptomic classification of cortical GABAergic cells. *Cell* 183, 935-953.
- Sorensen S. A., Gouwens N. W., Wang Y. et al. (2026). Connecting single-cell transcriptomes to projectomes in the mouse visual cortex. *Nature*, doi:10.1038/s41586-026-10424-8 (volume and pages to be added). Earlier preprint: bioRxiv doi:10.1101/2023.11.25.568393.
- Pospischil M. et al. (2008). Minimal Hodgkin-Huxley type models for different classes of cortical and thalamic neurons. *Biological Cybernetics* 99, 427-441.
- Holt G. R. & Koch C. (1997). Shunting inhibition does not have a divisive effect on firing rates. *Neural Computation* 9, 1001-1013.
- Bett, G. C. L., Dinga-Madou, I., Zhou, Q., Bondarenko, V. E., & Rasmusson, R. L. (2011). A model of the interaction between N-type and C-type inactivation in Kv1.4 channels. *Biophysical Journal, 100*(1), 11–21. https://doi.org/10.1016/j.bpj.2010.11.011
