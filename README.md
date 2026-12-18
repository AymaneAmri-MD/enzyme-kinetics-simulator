# Enzyme Kinetics Simulator

Interactive tools to explore **Michaelis-Menten kinetics** and **reversible enzyme inhibition**
(competitive, non-competitive, uncompetitive, mixed), with non-linear curve fitting and a Streamlit app.

## Why this project
Enzyme kinetics is central to biochemistry and pharmacology: Km and Vmax describe how an enzyme works,
and inhibition patterns explain how many drugs act. This repository turns the equations into
reproducible code, figures and an interactive simulator.

## Models
| Model | Equation | Effect |
|---|---|---|
| Michaelis-Menten | v = Vmax·[S] / (Km + [S]) | baseline |
| Competitive | Km,app = Km·(1 + [I]/Ki) | Km ↑, Vmax unchanged |
| Non-competitive | Vmax,app = Vmax / (1 + [I]/Ki) | Vmax ↓, Km unchanged |
| Uncompetitive | both divided by (1 + [I]/Ki) | Vmax ↓, Km ↓ |
| Mixed | α = 1 + [I]/Ki, α' = 1 + [I]/Ki' | Vmax ↓, Km changes |

## Repository structure
```
notebooks/   01_michaelis_menten, 02_inhibition_models, 03_curve_fitting
src/         kinetics.py (models, fitting, kcat, kcat/Km)
app/         streamlit_app.py
data/        example_assay.csv
tests/       pytest unit tests
figures/     exported plots
```

## Quick start
```bash
conda env create -f environment.yml && conda activate enzyme-kinetics
pytest
streamlit run app/streamlit_app.py
```
Notebooks run on Google Colab: `pip install -r requirements.txt` in the first cell.

## Results
### Michaelis-Menten curve
Hyperbolic saturation curve with Km marked (Vmax = 120 µM/min, Km = 8 mM).

![Michaelis-Menten curve](figures/michaelis_menten.png)

### Lineweaver-Burk plot
Double-reciprocal plot: slope = Km/Vmax, y-intercept = 1/Vmax, x-intercept = -1/Km.

![Lineweaver-Burk plot](figures/lineweaver_burk.png)

## Roadmap
- [x] Michaelis-Menten model and fitting
- [x] Inhibition models notebook (02)
- [x] Curve-fitting comparison notebook (03)
- [ ] Real-world example (acetylcholinesterase inhibition)
- [ ] Deploy Streamlit app online

## License
MIT
