# RNN model of multisensory arbitration in the PPC

Code for the RNN model in "Learning establishes contingency-opponent inhibition in parietal cortex for multisensory arbitration".

| Notebook | Description | Figure |
|---|---|---|
| `RNN_PPC.ipynb` | Training | - |
| `Perturbation_RNN_PPC.ipynb` | Shuffling of I-to-E connections | - |
| `Analysis_Selectivity.ipynb` | Selectivity of units and connections | Fig. 5c, Extended Data Fig. 6a |
| `Analysis_Modulation.ipynb` | Multisensory modulation | Fig. 5d |
| `Analysis_Performance.ipynb` | Performance curves | Fig. 5e, Extended Data Fig. 6b |
| `Analysis_Comparison.ipynb` | Intact vs shuffled networks | Fig. 5f, g, Extended Data Fig. 6c |
| `Analysis_Dynamics.ipynb` | Phase portraits and attractors | Fig. 5h-j, Extended Data Fig. 6d, e |

## Requirements

Python 3.12 and the packages in `requirements.txt`. Tested on Windows 11 with an NVIDIA RTX 5070 Ti. No special hardware is needed (a GPU is optional).

## Installation

```
git clone https://github.com/seungheelee1789/Choi_PPC_selectivity.git
cd Choi_PPC_selectivity/RNN_model
pip install -r requirements.txt
```

This takes several minutes, mostly for PyTorch.

## Demo

Run all cells of any `Analysis_*.ipynb` (less than 1 min each). They load the saved results and draw the figure panels. The expected output is saved in the notebooks.

## Running from the beginning

1. `RNN_PPC.ipynb`: train new networks (3-6 min per network)
2. `Analysis_Selectivity.ipynb`: classify the units with `run_classification = True`
3. `Perturbation_RNN_PPC.ipynb`: shuffle the connections
4. Other notebooks: set `run_analysis = True` and change the paths in the parameter cell to the new results

Random seeds were not fixed, so new networks will differ from the ones provided here.

## Data

- `Results`: weights of the 100 trained networks (`.pth`), unit groups and analysis results
- `Results_Shuffling`: performance of the shuffled networks
- `Results_Dynamics`: shuffled I-to-E weights (`.npy`) and attractors (Fig. 5h-j). Fig. 5e-g are from a separate run of the shuffling

Firing rates and outputs of each trial are not included because of their size (about 240 GB).
