# Multilevel Monte Carlo for option pricing

Mohith Niranjen R K  
MATH-GA.2043 Scientific Computing, New York University, Fall 2026

When we price an option by simulation, do we need the finest time grid for every path? I ran six experiments to see how much work I could save by switching from plain Monte Carlo (MC) to multilevel Monte Carlo (MLMC). I tried both Euler–Maruyama and Milstein.

With plain MC, I used the finest grid for every path. With MLMC, I first estimated the price on a coarse grid. Each time I made the grid finer, I only had to estimate how much the price changed.

Say I take 64 steps on the fine grid and 32 on the coarse grid. I add the first two Brownian increments on the fine grid to get the first coarse increment, then the next two to get the second, and so on. Both paths then use the same Brownian motion. I call the difference between their discounted payoffs the correction. If it varies very little from pair to pair, I need fewer pairs to estimate its mean.

I started with a European call because I could check two things separately. In Experiment 1, I compared the final stock price with the exact value on the same Brownian path. In Experiment 3, I compared the estimated option price with the Black–Scholes price.

## How to reproduce my results

Run `RUNME.py` once to make all five figures and four tables in the report. The code simulates the stock prices, so you don't need any external data or a notebook.

1. Clone this repository or select **Code → Download ZIP** on GitHub and unzip it.
2. Open a terminal in the folder containing `RUNME.py`, `mlmc_core.py` and `requirements.txt`.
3. Use Python 3.10 or later and run the commands below for your system. I used Python 3.10.15.

### macOS or Linux

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python RUNME.py
```

### Windows PowerShell

These commands use Python 3.12. If you have Python 3.10 or 3.11, change `-3.12` in the first line to match your version.

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe RUNME.py
```

All six experiments took about **3 minutes** on my MacBook Pro. Experiment 3 took the longest. The run time will depend on your computer.

The script prints the results as it runs and saves the figures as vector PDFs and the tables as CSV files in the folder where you ran it. Running it again replaces those nine files. Any copies in `results/` stay unchanged.I kept copies of the five PDFs in [Experiment figures](Experiment%20Figures/) and the four CSVs in [Experiment tables](Experiment%20Tables/) so you can compare them with a fresh run.

## How to check the results

The first two lines should look like this.

```text
Euler slope: 0.5
Milstein slope: 1.0
```

For a quick check of Table 1, open `table1_cost.csv` and find the row with `scheme = Milstein`, `M = 2` and `eps = 0.0005`. Here, `M = 2` means I doubled the number of steps at each level, and `eps` is the target root-mean-square error (RMSE).

| Method | Estimated work in time steps | RMSE divided by the target |
| --- | ---: | ---: |
| Plain MC | 2,789,237 | 0.89 |
| MLMC | 228,144 | 0.90 |

I used this example in my conclusion because the errors over ten runs were so close. Plain MC took about **12.2 times as many steps** as MLMC (2,789,237 divided by 228,144). That's how I got the value in the `saving` column. The saving in seconds can differ because the time per step depends on the scheme and the number of stocks.

## Where to find each experiment

| Experiment | What I wanted to check | Files made by `RUNME.py` |
| --- | --- | --- |
| 1 | How close do Euler and Milstein get to the exact stock price at maturity? | `fig1_strong_error.pdf` |
| 2 | How do the mean and variance of the correction change each time I halve the step size? | `fig2_level_decay.pdf` |
| 3 | How much work does each method take, and how close does it get to the target error? | `fig3_cost.pdf`, `table1_cost.csv` |
| 4 | With 64 steps on the finest grid, how much work do I save by choosing the path count for each level? | `table2_levels.csv` |
| 5 | How does a digital call compare with calls on baskets of 5 and 10 stocks? | `fig4_options.pdf`, `table3_options.csv` |
| 6 | How much work does MLMC save as volatility goes from 5% to 80%? | `fig5_volatility.pdf`, `table4_volatility.csv` |

## How I counted the work

One plain MC path on the 64-step grid costs 64 steps. The MLMC pair I described above costs 64 + 32 = 96 steps. So how does MLMC save work? I can take most of the paths on the cheaper grids and use far fewer of these 96-step pairs.

**Experiment 3.** I ran MLMC ten times for each combination of scheme, refinement factor and target. The finest grid could change from one run to the next. The `L` column gives the largest level reached in those ten runs. I estimated plain MC work by multiplying the average number of plain MC paths by the average number of steps on the finest grids chosen by MLMC.

For each of the three larger error targets, I also ran plain MC ten times per case. At `0.0001` and `0.00005`, I ran it only once per case, using the grid from the first MLMC run. That's why `plain_error` is blank in those rows. The **179-fold saving** for Milstein at the smallest target is a projection. I couldn't check the plain MC error over repeated runs there.

**Experiments 4 to 6.** I fixed the finest grid at 64 steps. I used the variances I measured on each level to work out how many paths each method would need for the same sampling variance. I left out the work needed to estimate those variances. Taking more paths reduces the sampling error, but the bias from using 64 steps remains.

- In Table 2, `ratio` is the work with equal sample counts divided by the work with the optimal counts.
- In Tables 3 and 4, `saving` is the estimated work for plain MC divided by the estimated work for MLMC.

## Code and settings

- [mlmc_core.py](mlmc_core.py) simulates the stock prices, calculates the payoffs and implements both methods. To see how I paired the two grids, start with `coarsen` and `level_samples`.
- [RUNME.py](RUNME.py) runs the six experiments, fits the slopes and saves the figures and tables. I used `2043` as the base random seed.
- [requirements.txt](requirements.txt) lists the package versions. For Python 3.10 to 3.12, it selects the versions I used on my Mac. For Python 3.13 and later, the file selects NumPy 2.3.5 and SciPy 1.17.0.

I ran the code on a MacBook Pro with an M2 Max, macOS 27.2.1, Python 3.10.15, NumPy 1.26.4, SciPy 1.11.4 and Matplotlib 3.10.9.

I used geometric Brownian motion with the initial stock price and strike both equal to 1, a maturity of one year, a risk-free rate of 5% and a volatility of 20%. Only Experiment 6 changes the volatility. In Experiment 5, I used a correlation of 0.25 between the Brownian motions of any two stocks in a basket.

## References

I numbered the sources in the same order as in my report. I used Giles [3] for the European call example and the stopping rule, [4] to explain why the correction variance fell faster with Milstein, and [5] to work out how many paths to take on each level.

I also discussed two ideas I didn't implement here. Collier and coauthors [6] use earlier runs to help choose the next sample counts. I started each target from scratch. Giles and Haji-Ali [10] split paths near maturity for the digital option. I used one payoff difference per pair.

1. S. Heinrich (2001). [Multilevel Monte Carlo methods](https://doi.org/10.1007/3-540-45346-6_5). In S. Margenov, J. Waśniewski and P. Yalamov, eds., *Large-Scale Scientific Computing*, Lecture Notes in Computer Science 2179, 58–67. Springer.
2. A. Kebaier (2005). [Statistical Romberg extrapolation: A new variance reduction method and applications to option pricing](https://doi.org/10.1214/105051605000000511). *Annals of Applied Probability* 15(4), 2681–2705.
3. M. B. Giles (2008). [Multilevel Monte Carlo path simulation](https://doi.org/10.1287/opre.1070.0496). *Operations Research* 56(3), 607–617.
4. M. B. Giles (2008). [Improved multilevel Monte Carlo convergence using the Milstein scheme](https://doi.org/10.1007/978-3-540-74496-2_20). In A. Keller, S. Heinrich and H. Niederreiter, eds., *Monte Carlo and Quasi-Monte Carlo Methods 2006*, 343–358. Springer.
5. M. B. Giles (2015). [Multilevel Monte Carlo methods](https://doi.org/10.1017/S096249291500001X). *Acta Numerica* 24, 259–328.
6. N. Collier, A.-L. Haji-Ali, F. Nobile, E. von Schwerin and R. Tempone (2015). [A continuation multilevel Monte Carlo algorithm](https://doi.org/10.1007/s10543-014-0511-3). *BIT Numerical Mathematics* 55(2), 399–432.
7. F. Black and M. Scholes (1973). [The pricing of options and corporate liabilities](https://doi.org/10.1086/260062). *Journal of Political Economy* 81(3), 637–654.
8. D. J. Higham (2001). [An algorithmic introduction to numerical simulation of stochastic differential equations](https://doi.org/10.1137/S0036144500378302). *SIAM Review* 43(3), 525–546.
9. P. Glasserman (2004). [Discretization methods](https://doi.org/10.1007/978-0-387-21617-1_6). In *Monte Carlo Methods in Financial Engineering*, Chapter 6, 339–376. Springer, New York.
10. M. B. Giles and A.-L. Haji-Ali (2024). [Multilevel path branching for digital options](https://doi.org/10.1214/24-AAP2083). *Annals of Applied Probability* 34(5), 4836–4862.

