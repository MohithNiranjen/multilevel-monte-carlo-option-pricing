# Multilevel Monte Carlo for option pricing

Mohith Niranjen R K  
MATH-GA.2043 Scientific Computing, New York University, Fall 2026

When we price an option by simulation, do we need the finest time grid for every path? I compared plain Monte Carlo (MC) and multilevel Monte Carlo (MLMC) using Euler–Maruyama and Milstein to see how much work we could save.

In plain MC, I used the finest grid for every path. With MLMC, I first estimated the price on a coarse grid. I then used the same Brownian motion for each pair of fine and coarse paths. When the two payoffs are close, we can estimate their average difference using fewer paths on the finer grid.

I used a European call first because I could check two things separately. In Experiment 1, I knew the exact stock price at maturity for the same Brownian path. In Experiment 3, I used the Black–Scholes price to check how close my estimates were to the option price.

## How to reproduce my results

Run `RUNME.py` once to generate all five figures and four tables in my report. The code simulates the stock prices, so you do not need any data files or a notebook.

1. Clone this repository or select **Code → Download ZIP** on GitHub and unzip it.
2. Open a terminal in the folder that contains `RUNME.py`, `mlmc_core.py` and `requirements.txt`.
3. Use Python 3.10 or later and follow the commands for your system. I used Python 3.10.15. Python 3.11 and 3.12 use the same package versions.

### macOS or Linux

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python RUNME.py
```

### Windows PowerShell

The commands below use Python 3.12. If you have Python 3.10 or 3.11, change `-3.12` in the first line to match your version.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe RUNME.py
```

The full run took about three minutes on my MacBook Pro. It may take longer on another computer. Experiment 3 took the most time. The script prints the results as it runs and saves the PDF figures and CSV tables in the same folder. Running it again replaces these files.

## How to check the results

The first two lines should read

```text
Euler slope: 0.5
Milstein slope: 1.0
```

Once the run finishes, open `table1_cost.csv`. Look for the row with `scheme = Milstein`, `M = 2` and `eps = 0.0005`. This is the comparison I used in the conclusion of my report.

| Method | Estimated number of time steps | Root-mean-square error divided by the target |
| --- | ---: | ---: |
| Plain MC | 2,789,237 | 0.89 |
| MLMC | 228,144 | 0.90 |

The errors were close. Dividing 2,789,237 by 228,144 gives the **12.2** in the `saving` column. I counted time steps. The saving in seconds can be different because each step can take a different amount of time.

## Where to find each experiment

| Experiment | What I checked | Files made by `RUNME.py` |
| --- | --- | --- |
| 1 | How close is the stock price at maturity to the exact price on the same path? | `fig1_strong_error.pdf` |
| 2 | How quickly do the mean and variance of the difference between fine and coarse payoffs fall? | `fig2_level_decay.pdf` |
| 3 | How much work does each method take, and how close does it get to the target error? | `fig3_cost.pdf`, `table1_cost.csv` |
| 4 | With 64 steps on the finest grid, how much does it matter where we put the samples? | `table2_levels.csv` |
| 5 | What changes for a digital call and for baskets of 5 and 10 stocks? | `fig4_options.pdf`, `table3_options.csv` |
| 6 | What happens to the saving as volatility goes from 5% to 80%? | `fig5_volatility.pdf`, `table4_volatility.csv` |

### How I counted the work

In Experiment 3, I ran MLMC ten times for each case. The `L` column gives the largest level reached in those ten runs. I estimated plain MC work by multiplying the average number of plain MC paths by the average number of steps on the finest grids selected by MLMC.

I ran plain MC ten times for each of the three larger error targets. At `0.0001` and `0.00005`, I ran it only once per case. This is why `plain_error` is blank in those rows and why the 179-fold saving is a projection.

In Experiments 4–6, I used the measured variances to estimate how much work each method would need for the same sampling variance. I kept the finest grid at 64 steps. These comparisons do not check the pricing bias on that grid. In Table 2, `ratio` compares equal and optimal sample counts within MLMC. In Tables 3 and 4, `saving` compares plain MC with MLMC.

## Code and settings

- `mlmc_core.py` simulates the paths, calculates the payoffs and implements plain MC and MLMC. To see how I paired the two grids, start with `coarsen` and `level_samples`.
- `RUNME.py` runs the six experiments, fits the slopes and saves the figures and tables. The base random seed is `2043`.
- `requirements.txt` lists the package versions. I used NumPy 1.26.4, SciPy 1.11.4 and Matplotlib 3.10.9 on a MacBook Pro with an M2 Max running macOS 27.2.1. For Python 3.13 and above, the file selects NumPy 2.3.5 and SciPy 1.17.0.

I used geometric Brownian motion with an initial stock price and strike of 1, a maturity of one year, a risk-free rate of 5% and volatility of 20%. Only Experiment 6 changes the volatility. In Experiment 5, the correlation between the Brownian motions of any two stocks in a basket is 0.25.

## References

- M. B. Giles (2008). Multilevel Monte Carlo path simulation. *Operations Research* 56(3), 607–617.
- M. B. Giles (2008). Improved multilevel Monte Carlo convergence using the Milstein scheme. In *Monte Carlo and Quasi-Monte Carlo Methods 2006*, 343–358. Springer.
- M. B. Giles (2015). Multilevel Monte Carlo methods. *Acta Numerica* 24, 259–328.
- D. J. Higham (2001). An algorithmic introduction to numerical simulation of stochastic differential equations. *SIAM Review* 43(3), 525–546.
