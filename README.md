# QRW -- Quantum Random Walks

Companion code for the paper
["Classification of coined quantum walks on the line and comparison to correlated classical random walks"](https://arxiv.org/abs/2507.23524)
by Lukas Hantzko and Lennart Binkowski.

## What are coined quantum walks?

A coined quantum random walk on the integer line is a discrete-time
evolution of a walker that carries a two-dimensional coin register (a qubit).
At each time step a unitary *coin operator* $U \in \mathrm{SU}(2)$ is applied
to the coin, and then a conditional shift moves the walker one site to the
left or right depending on the coin state.  The interference between
different coin branches leads to probability distributions and spreading
behaviour that are qualitatively different from their classical counterparts.

This package also implements *classically correlated random walks*, where
a Markov chain on the coin register replaces the unitary evolution,
allowing a direct comparison of quantum and classical spreading.  See the
paper for full mathematical details.

## Installation

```bash
git clone <repo-url>
cd QRW
pip install -e .
```

Requires Python >= 3.10 and the following dependencies (installed
automatically): numpy, scipy, qiskit, matplotlib.

## Reproducing paper figures

The Makefile automates figure generation.  The main entry points are:

```bash
make plot_all   # Reproduce all publication-quality gnuplot figures
make all        # Run everything (Python computations + gnuplot)
make help       # Full list of available targets
```

### Figure-to-command mapping

| Target | Command | Output |
|--------|---------|--------|
| `plot_all` | `make plot_all` | All gnuplot figures (clean + gnuplot + postprocess) |
| `plot_walks` | `make plot_walks` | `output/plots/Walk_Variance.png`, variance data tables |
| `limiting_distribution` | `make limiting_distribution` | `output/plots/Limiting_All.png`, distribution data |
| `limit_theorem` | `make limit_theorem` | stdout comparison |
| `closed_form` | `make closed_form` | stdout comparison |
| `animation_walks` | `make animation_walks` | `output/animations/Animation_Asymmetric_*.gif` |
| `cossin` | `make cossin` | `output/figures/gnuplot_cossq.tex` |
| `limits` | `make limits` | `output/figures/Classical_Distribution.tex`, etc. |
| `variances` | `make variances` | `output/figures/Classical_Variance.tex`, etc. |

## Usage examples

### Quantum walk

```python
import numpy as np
from qrw.core.parametrization import unitary_param, psi_param
from qrw.core.simulation import simulation_walk

# Define a coin unitary in the Hopf parametrization
theta, phi_1, phi_2 = 0.2 * np.pi, 0.4 * np.pi, 0.0
unitary = unitary_param(theta, phi_1, phi_2)
psi = psi_param(0.25 * np.pi, 0.0)

# Simulate 100 steps
result = simulation_walk(unitary, psi, time=100)
print(result["variance"][-1])  # standard deviation at final step
```

### Classically correlated walk

```python
from qrw.core.simulation import simulation_classically_correlated_walk

result = simulation_classically_correlated_walk(correlation=0.7, bias=0.5, time=100)
print(result["variance"][-1])
```

## Project structure

```
QRW/
├── qrw/                    # Python package
│   ├── core/               # Walk parametrization and simulation engine
│   ├── analytics/          # Closed-form expressions and limit theorems
│   ├── plotting/           # Matplotlib plots and data tables
│   ├── animation/          # GIF animation generation
│   ├── coin/               # Coin operator analysis and symmetry
│   └── _paths.py           # Output directory constants
├── scripts/                # Gnuplot scripts and postprocessing
│   ├── cossin.gp           # cos^2 / sin^2 figure
│   ├── limits.gp           # Limiting distribution figures
│   ├── variances.gp        # Variance comparison figures
│   └── postprocess.py      # LaTeX-to-PDF conversion
├── output/                 # Generated output
│   ├── data/               # Tabular data (.dat files)
│   ├── figures/            # Gnuplot cairolatex figures (.tex + .pdf)
│   ├── plots/              # Matplotlib plots (.png)
│   └── animations/         # Walk animation GIFs
├── Makefile                # Build automation
├── pyproject.toml          # Package metadata
├── LICENSE                 # MIT License
└── CITATION.cff            # Citation metadata
```

## Citation

If you use this software, please cite the paper:

```bibtex
@misc{hantzko2025classificationcoinedquantumwalks,
      title={Classification of coined quantum walks on the line and comparison to correlated classical random walks},
      author={Lukas Hantzko and Lennart Binkowski},
      year={2025},
      eprint={2507.23524},
      archivePrefix={arXiv},
      primaryClass={quant-ph},
      url={https://arxiv.org/abs/2507.23524},
}
```

On GitHub you can also use the "Cite this repository" button, which reads
the metadata from [CITATION.cff](CITATION.cff).

## License

This project is licensed under the MIT License -- see [LICENSE](LICENSE).
