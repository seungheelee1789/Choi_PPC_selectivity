Repository of example data & codes
=============

Example data, MATLAB codes and RNN model code for "Learning establishes contingency-opponent inhibition in parietal cortex for multisensory arbitration".

Please refer to the notes at the beginning of each MATLAB code for explanations. The RNN model is written in Python and
has its own requirements (see "RNN_model" folder).

The MATLAB codes use the Statistics and Machine Learning Toolbox and `swtest` (Shapiro-Wilk test).
They were last tested with MATLAB R2026b. Each code finds its data relative to its own folder, so keep the folder structure as it is.

The example files are reduced to the variables the codes use, with a few sessions per condition.
In some files dF/F is rounded to limit the file size (see "Rounded files" at the end).

| Folder | Example data |
|---|---|
| `Figure 1 and S1` | naive and expert sessions, PPC and V1 |
| `Figure 2 and S2` | use the data in `Figure 1 and S1/Example Data` |
| `Figure 3 and S3-5` | early-training, expert-task and photostimulation sessions |
| `Figure 4 and S5` | early-training, expert-task and conditioning sessions |
| `RNN_model` | trained networks and analysis results of the RNN model |

<br/>

"Figure 1 and S1" folder
-------------

| File | Content |
|---|---|
| `Fig_1ijkl_ResponseTypeCounts.m` | tests and classifies the cells of every session; writes the counts to `Result Fig1` |
| `Fig_S1bc_CellFractionMaps.m` | S1b (PPC) and S1c (V1): % of cells per 128-px square that respond to V_G, V_NG, A_G, A_NG; writes to `Result FigS1` |


Example data (three sessions per folder): `Example Data/01 Naive/PPC`, `01 Naive/V1`,
`02 Expert/PPC` and `02 Expert/V1`.

Naive files:

`EventSldF`, `EventF`: Calcium activity (dF/F, %) for the eight stimuli played passively, `{plane}{stim}`.
row: time; column: neuron; z: trial.

Expert files:

`F_Task`: Calcium activity (dF/F, %) during the Go/No-go task, `{plane}{x,y}`. row: time; column: neuron; z: trial.
```
-x: visual (1) / auditory (2) / matched audiovisual (3) / mismatched audiovisual (4)
-y: hit (1) / miss (2) / correct rejection (3) / false alarm (4)
```
`F_Passive`: The same eight stimuli played passively, `{plane}{stim}`.

`F_RWPN`: Outcome-aligned activity, indexed as `F_Task`.

Both:

`ImgHz`: Sampling rate of calcium imaging (Hz). In expert files, `ImgHz(1)` is the task and `ImgHz(2)` the passive state.

`nPSTH`, `PSTHCutTime`: Number of frames in each segment of the PSTH window, and its cut times.

`Position`, `CellSpatialInfo`: Position (pixel) and ROI of each neuron, per imaging plane.

`Mask`: Area map used to assign cells to PPC or V2AM. Not used for V1.

<br/>

"Figure 2 and S2" folder
-------------

**The codes in this folder read the same sessions as Figure 1, from
`Figure 1 and S1/Example Data`.** The variables are described above.

Run the three codes in this order with the same `TargetArea` (PPC = 1, V2AM = 2, V1 = 3; V2AM cells are in the PPC sessions).

| Code | Output in `Result` |
|---|---|
| `Fig_2fghi_S2_ExcImgExpert_MultisensoryPair.m` | `02 Expert/Result <Area>`: cell classification and multisensory pair comparison, task and passive states |
| `Fig_2fghi_ExcImgNaive_MultisensoryPair.m` | `01 Naive/Result <Area>`: the same for the naive state |
| `Fig_2fghi_MultisensoryModulation.m` | `Result <Area>`: the panels below, from the output of the first two codes |


<br/>

"Figure 3 and S3-5" folder
-------------

| Code | Panels |
|---|---|
| `Fig_3ef4ij_S3cd_S5efg_RWPN_NoiseCorr.m` | 3e, 3f, 4i, 4j, S3c, S3d, S5e-g: noise and outcome-period correlation between PV and excitatory cells |
| `Fig_3no_S4_Stage1_CutAndSplitPhotostim.m` | cuts photostimulation recordings into trials and writes the `*_PhotostimTrials_Split.mat` files |
| `Fig_3no_S4_PVPhotostimEffect.m` | 3n, 3o, S4: effect of single-PV photostimulation on nearby cells |

`Cohort`, near the top of the first and third codes, selects the example data folder; run once per folder.
The values of the 3f and 4j matrices are printed in the command window.

Example data for the correlation code, `01 Early-training Data` and `02 Expert-task Data`:

`F_Task`, `F_RWPN`: Calcium activity (dF/F, %), stimulus-aligned and outcome-aligned, `{plane}{x,y}`,
indexed as `F_Task` above. In `F_RWPN`, reward trials are y = 1 and punishment trials y = 4.

`RedIdx`: Indices of red-labelled (PV) neurons, per imaging plane.

`FilteredCell`: Neurons passing ROI quality control.

`ImgHz`, `nPSTH`, `PSTHCutTime`, `Position`, `CellSpatialInfo`: as above.

Example data for the photostimulation code, `03 Naive-passive`, `04 Expert-passive` and
`05 Expert-task Photostim Data`:

`TrialData`: Response amplitudes per photostimulation group and stimulus.

`H`, `HMedAmp`: Significance (+1 increase, -1 decrease, 0 none) and median amplitude of each cell's response without photostimulation.

`CellInfo`: PV label, photostimulation target number and position of each cell, and micrometers per pixel.

`EpochInfo`: Imaging rate and the frames used as baseline and response.

<br/>

"Figure 4 and S5" folder
-------------

| Code | Panels |
|---|---|
| `Fig_4bd_AmplitudeBars.m` | 4b, 4d: stimulus and outcome amplitude of go and no-go cells |
| `Fig_4fg_ConjunctiveSelectivity_Q.m` | 4f, 4g: conjunctive selectivity |
| `Fig_S5abcd_AmplitudeBars.m` | S5a-d: stimulus, reward and false-alarm amplitude; the example data cover S5c |

Panels 4i, 4j and S5e-g come from the correlation code in the `Figure 3 and S3-5` folder.

Example data: `01 Early-training Data` and `02 Expert-task Data` (first two codes), and
`03 Conditioning Data` (third code). Variables as in the Figure 3 folder, and:

`RWPN_TI`: Trial information of the outcome-aligned trials, `{x,y}`. Column 1 is the delay from stimulus to outcome (s).

`LickStimAligned`: Lick times from the stimulus onset (conditioning data only).

<br/>

"RNN_model" folder
-------------

RNN model of multisensory arbitration in the PPC.

| Notebook | Description | Figure |
|---|---|---|
| `RNN_PPC.ipynb` | Training | - |
| `Perturbation_RNN_PPC.ipynb` | Shuffling of I-to-E connections | - |
| `Analysis_Selectivity.ipynb` | Selectivity of units and connections | Fig. 5c, Extended Data Fig. 6a |
| `Analysis_Modulation.ipynb` | Multisensory modulation | Fig. 5d |
| `Analysis_Performance.ipynb` | Performance curves | Fig. 5e, Extended Data Fig. 6b |
| `Analysis_Comparison.ipynb` | Intact vs shuffled networks | Fig. 5f, g, Extended Data Fig. 6c |
| `Analysis_Dynamics.ipynb` | Phase portraits and attractors | Fig. 5h-j, Extended Data Fig. 6d, e |

### Requirements

Python 3.12 and the packages in `requirements.txt`. Tested on Windows 11 with an NVIDIA RTX 5070 Ti. No special hardware is needed (a GPU is optional).

### Installation

```
git clone https://github.com/seungheelee1789/Choi_PPC_selectivity.git
cd Choi_PPC_selectivity/RNN_model
pip install -r requirements.txt
```

This takes several minutes, mostly for PyTorch.

### Demo

Run all cells of any `Analysis_*.ipynb` (less than 1 min each). They load the saved results and draw the figure panels. The expected output is saved in the notebooks.

### Running from the beginning

1. `RNN_PPC.ipynb`: train new networks (3-6 min per network)
2. `Analysis_Selectivity.ipynb`: classify the units with `run_classification = True`
3. `Perturbation_RNN_PPC.ipynb`: shuffle the connections
4. Other notebooks: set `run_analysis = True` and change the paths in the parameter cell to the new results

Random seeds were not fixed, so new networks will differ from the ones provided here.

### Data

- `Results`: weights of the 100 trained networks (`.pth`), unit groups and analysis results
- `Results_Shuffling`: performance of the shuffled networks
- `Results_Dynamics`: shuffled I-to-E weights (`.npy`) and attractors (Fig. 5h-j). Fig. 5e-g are from a separate run of the shuffling

Firing rates and outputs of each trial are not included because of their size (about 240 GB).

<br/>

Rounded files
-------------

| File | dF/F rounded to steps of |
|---|---|
| `NaivePPC_M09`, `NaivePPC_M12`, `NaiveV1_M09`, `NaiveV1_M12`, `ExpertPPC_M03`, `ExpertV1_M03` | 0.0625 % |
| `ExpertPPC_M03_251030` | 0.25 % |
| `ExpertPPC_M06` | 0.5 % |
| `ExpertV1_M03_251026` | 0.75 % |
| `ExpertV1_M06` | 1.5 % |
| `Conditioning_PPC_YJM6` | at most 1/10 of each cell's standard deviation |

All other files hold the exact values.
