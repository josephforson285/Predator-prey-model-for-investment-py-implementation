# Predator-Prey Model for Investment Dynamics

A Python implementation of a three-dimensional Lotka-Volterra model applied to stock market acquisitions, ported from MATLAB.

## Overview
This repository is the codebase from my **undergraduate final year project**. The project explores the application of biological dynamical systems to financial markets, modeling company shares as an ecosystem.

Based on the research by **Addison, Bhatt, and Owen (2016)**, I implemented a modified three-dimensional Lotka-Volterra model where large investors act as "predators" and smaller competing companies as "prey." The study investigates how varying financial parameters (such as risk premium and price volatility) influence market stability.

## Key Features
* **ODEs Implementation:** Solves the non-linear system of differential equations using `scipy.integrate.solve_ivp`.
* **Stability Analysis:** Simulates both stable equilibrium and unstable limit cycle scenarios based on specific parameter sets.
* **Bifurcation Analysis:** Numerically reproduces the **Hopf Bifurcation** diagram to identify the exact threshold where market stability breaks down.
* **Visualization:** Generates publication-quality plots using `Matplotlib` and `Seaborn`.

## The Model
The system is defined by three differential equations representing:
1.  **$X_1, X_2$:** Relative share prices of two competing "prey" companies.
2.  **$Y$:** Relative share price of the "predator" (investing company).

### Governing Equations
The model is governed by the following system of three non-linear ordinary differential equations:

$$
\begin{aligned}
\frac{dX_1}{dt} &= s_1 X_1 \left(1 - \frac{X_1}{K_1}\right) - m_{12} X_1 X_2 - v_1 X_1 Y r_1 \\
\frac{dX_2}{dt} &= s_2 X_2 \left(1 - \frac{X_2}{K_2}\right) - m_{21} X_1 X_2 - v_2 X_2 Y r_2 \\
\frac{dY}{dt}   &= -\mu Y + c_1 v_1 X_1 Y r_1 + c_2 v_2 X_2 Y r_2
\end{aligned}
$$

Where the predator switching functions ($r_1$ and $r_2$) for $n=1$ are defined as:

$$
r_1(X_1, X_2, Y) = \frac{X_1}{X_1 + a_2 X_2 + b_2 Y}, \quad r_2(X_1, X_2, Y) = \frac{X_2}{X_2 + a_1 X_1 + b_1 Y}
$$

The predator utilizes a "switching function" to invest in the prey species that is most abundant (profitable), creating complex non-linear dynamics.

## Scripts

| Script | What it does |
|---|---|
| [python/stable_equilibrium.py](python/stable_equilibrium.py) | Simulates the stable case ($b_2 = 1.5$, $c_1 = 0.15$, $c_2 = 0.2$) |
| [python/unstable_oscillation.py](python/unstable_oscillation.py) | Simulates the oscillating case ($b_2 = 3$, $c_1 = 0.1$, $c_2 = 0.23$) and saves the plot and data |
| [python/hopf_bifurcation.py](python/hopf_bifurcation.py) | Scans $c_2$ from 0.220 to 0.235 and plots where oscillations begin |
| [matlab/lotka_volterra.m](matlab/lotka_volterra.m) | The classic two-species model, as a starting point |
| [matlab/predator_prey_stable.m](matlab/predator_prey_stable.m) | Stable case with a hand-written Runge-Kutta solver |
| [matlab/predator_prey_unstable.m](matlab/predator_prey_unstable.m) | Oscillating case with `ode45` |

### Hopf bifurcation

As the conversion rate $c_2$ rises, the system moves from a steady state to repeating cycles. The script scans for this change and marks the theoretical threshold, $c_2 \approx 0.228$.

## Running it

```bash
git clone https://github.com/josephforson285/Predator-prey-model-for-investment-py-implementation.git
cd Predator-prey-model-for-investment-py-implementation
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python python/stable_equilibrium.py
```

The bifurcation script solves the model 300 times over a long period, so it takes longer than the others. The two `predator_prey` MATLAB scripts define functions in the middle of the file, which needs MATLAB R2024a or later.

## Limitations

- The parameters are fixed values from the literature. The model is not fitted to real share prices.
- The MATLAB and Python stable cases use different values of $c_1$ (0.1 and 0.15) and different starting points, so their plots will not match.
- No saved plots are included. Run the scripts to produce them.
