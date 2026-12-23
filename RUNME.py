"""
Multilevel Monte Carlo (MLMC) experiments
"""
import csv
from functools import partial

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from mlmc_core import *

# I use a separate random stream for each experiment so I can run them individually.
SEED = 2043


def experiment_1():
    # For Figure 1 I compare both schemes with the exact stock price at maturity on the same path.
    rng = np.random.default_rng(SEED)
    levels = np.arange(1, 11)
    h = T / 2.0**levels
    errors = {"Euler": [], "Milstein": []}

    for level in levels:
        dW = brownian_increments(rng, 2**level, 20_000)
        # Adding the increments along each path gives us W at maturity.
        total_push = dW.sum(axis=0)
        truth = S0 * np.exp((R - SIGMA**2/2)*T + SIGMA*total_push)

        for scheme in errors:
            distance = terminal_price(dW, scheme) - truth
            errors[scheme].append(np.sqrt(np.mean(distance**2)))

    fig, ax = plt.subplots()
    for scheme in errors:
        slope = np.polyfit(np.log(h), np.log(errors[scheme]), 1)[0]
        print(scheme, "slope:", round(slope, 2))
        ax.loglog(h, errors[scheme], "o-", label=f"{scheme} (slope {slope:.2f})")

    # I shifted the two reference lines up so they don't cover the measured errors.
    c = 1.5 * errors["Euler"][-1] / h[-1]**0.5
    ax.loglog(h, c * h**0.5, "--", color="C0", label="slope 1/2")
    c = 1.5 * errors["Milstein"][-1] / h[-1]
    ax.loglog(h, c * h, "--", color="C1", label="slope 1")

    ax.set_xlabel("step size h (years)")
    ax.set_ylabel("RMS error of the final price")
    ax.set_title("Strong error of Euler and Milstein")
    ax.legend(loc="lower right")
    fig.savefig("fig1_strong_error.pdf")


def experiment_2():
    # Figure 2 shows how the mean correction changes in size and how fast its variance falls.
    rng = np.random.default_rng([SEED, 2])
    levels = np.arange(0, 9)
    n = 1_000_000
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.5))

    for scheme in ["Euler", "Milstein"]:
        totals = np.array([level_sums(rng, level, n, 2, scheme, "call", sampler=level_samples)
                           for level in levels])
        mean_Y = totals[:, 0] / n
        var_Y = totals[:, 1] / n - mean_Y**2
        var_P = totals[:, 3] / n - (totals[:, 2] / n)**2
        size = np.abs(mean_Y)
        bars = 2 * np.sqrt(var_Y / n)  # two standard errors of the sample mean

        # I fit levels 2 to 8. With log base 2, a slope of -1 means the value halves each level.
        rate_mean = -np.polyfit(levels[2:], np.log2(size[2:]), 1)[0]
        rate_var = -np.polyfit(levels[2:], np.log2(var_Y[2:]), 1)[0]
        print(f"{scheme}: average rate {rate_mean:.2f}, variance rate {rate_var:.2f}, "
              f"error bar at level 8 = {bars[8] / size[8]:.1%} of the average")

        left.errorbar(levels[1:], size[1:], yerr=bars[1:], marker="o", capsize=3,
                      label=f"{scheme} (rate {rate_mean:.2f})")
        right.plot(levels[1:], var_Y[1:], "o-", label=f"{scheme} (rate {rate_var:.2f})")

    # The dotted line shows the variance of the fine payoff itself.
    right.plot(levels[1:], var_P[1:], "k:", label="payoff P")

    left.set(ylabel="|average of Y|", title="Average of Y")
    right.set(ylabel="variance", title="Variance of Y")
    for ax in (left, right):
        ax.set_yscale("log")
        ax.set_xlabel("level")
    left.legend(loc="upper right")
    right.legend(loc="lower left")
    fig.tight_layout()
    fig.savefig("fig2_level_decay.pdf")


def error_over_eps(runs, eps):
    # Divide the RMSE over repeated runs by the target. A value of 1 means the two match.
    prices = np.array([run["price"] for run in runs])
    return np.sqrt(np.mean((prices - black_scholes("call"))**2)) / eps


def experiment_3(targets=(1e-3, 5e-4, 2e-4, 1e-4, 5e-5)):
    # Table 1 compares the work and the pricing errors of plain MC and MLMC at each target.
    rng = np.random.default_rng([SEED, 3])
    rows, all_runs = [], {}
    for scheme, M in [("Euler", 4), ("Euler", 2), ("Milstein", 2)]:
        for eps in targets:
            runs = [mlmc(rng, eps, M, scheme) for _ in range(10)]
            all_runs[scheme, M, eps] = runs

            # L is the highest level reached in the ten runs.
            L = max(run["L"] for run in runs)
            # At the two tightest targets I ran plain MC once per case, so I left its RMSE blank.
            repeats = 10 if eps >= 2e-4 else 1
            plain = [standard_mc(rng, eps, run["L"], M, scheme) for run in runs[:repeats]]

            mlmc_work = np.mean([run["cost"] for run in runs])
            # MLMC can stop on different grids. I use mean paths times mean steps for plain MC.
            plain_work = np.mean([run["N"] for run in plain]) * np.mean([M**run["L"] for run in runs])

            rows.append(dict(scheme=scheme, M=M, eps=eps, L=L,
                             mlmc_error=round(error_over_eps(runs, eps), 2),
                             plain_error=round(error_over_eps(plain, eps), 2) if repeats > 1 else "",
                             mlmc_work=round(mlmc_work), plain_work=round(plain_work),
                             saving=round(plain_work / mlmc_work, 1)))
            print(rows[-1])

    with open("table1_cost.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows, all_runs


def figure_3(rows, all_runs):
    # If work grows like 1/eps**2, the curve on the left of Figure 3 should be flat.
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.5))

    for scheme, color in [("Euler", "C0"), ("Milstein", "C1")]:
        mine = [row for row in rows if row["scheme"] == scheme and row["M"] == 2]
        eps = np.array([row["eps"] for row in mine])
        mlmc_work = np.array([row["mlmc_work"] for row in mine])
        plain_work = np.array([row["plain_work"] for row in mine])
        left.loglog(eps, eps**2 * mlmc_work, "o-", color=color, label=f"{scheme}, MLMC")
        left.loglog(eps, eps**2 * plain_work, "o--", color=color, label=f"{scheme}, plain")
        # Fit the slopes using the original work values.
        mlmc_slope = np.polyfit(np.log(eps), np.log(mlmc_work), 1)[0]
        plain_slope = np.polyfit(np.log(eps), np.log(plain_work), 1)[0]
        print(scheme, "work slopes:", round(mlmc_slope, 2), round(plain_slope, 2))
    left.invert_xaxis()
    left.set(xlabel="target error ε", ylabel="ε² × work (time steps)", title="Work for each target")
    left.legend(loc="upper left", fontsize="small")

    # For each target I show the path counts from the first Milstein run.
    shades = plt.cm.viridis(np.linspace(0, 0.85, len(eps)))
    for target, shade in zip(eps, shades):
        N = all_runs["Milstein", 2, target][0]["N"]
        right.semilogy(np.arange(len(N)), N, "o-", color=shade,
                       label="ε = " + f"{target:.5f}".rstrip("0"))
    right.set(xlabel="level", ylabel="paths used", title="Paths per level (Milstein, M = 2)")
    right.legend(loc="upper right", fontsize="small")

    fig.tight_layout()
    fig.savefig("fig3_cost.pdf")


def experiment_4(eps=2e-4):
    # For Table 2 I kept the finest grid at 64 steps to compare equal and optimal counts.
    rng = np.random.default_rng([SEED, 4])
    n = 1_000_000
    rows = []
    for scheme in ["Euler", "Milstein"]:
        for M, L in [(2, 6), (4, 3), (8, 2)]:
            V, C = [], []
            for level in range(L + 1):
                totals = level_sums(rng, level, n, M, scheme, "call", sampler=level_samples)
                V.append(totals[1] / n - (totals[0] / n)**2)
                C.append(cost_per_sample(level, M))
            V, C = np.array(V), np.array(C)

            # In Experiments 4 to 6 I estimate the work from the measured variances.
            N = optimal_samples(V, C, eps)
            optimal_work = np.sum(N * C)

            # With N paths on every level, the sampling variance is sum(V)/N.
            N_equal = int(np.ceil(2 * np.sum(V) / eps**2))
            equal_work = N_equal * np.sum(C)

            rows.append(dict(scheme=scheme, M=M, L=L, optimal_work=int(optimal_work),
                             equal_work=int(equal_work), ratio=round(equal_work / optimal_work, 1)))
            print(rows[-1])

    with open("table2_levels.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows


def experiment_5(eps=2e-4):
    # Figure 4 and Table 3 compare the call, the digital and the two baskets.
    rng = np.random.default_rng([SEED, 5])
    levels = np.arange(0, 9)
    options = [("call", "call", level_samples, 1_000_000),
               ("digital", "digital", level_samples, 1_000_000),
               ("basket of 5", "call", partial(basket_samples, d=5), 100_000),
               ("basket of 10", "call", partial(basket_samples, d=10), 100_000)]
    lines = {"call": "o:", "digital": "o-", "basket of 5": "o-", "basket of 10": "s--"}
    colors = {"Euler": "C0", "Milstein": "C1"}
    C = np.array([cost_per_sample(level, 2) for level in range(7)])

    rows = []
    fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.5))
    for name, kind, sampler, n in options:
        ax = left if name in ("call", "digital") else right
        for scheme in ["Euler", "Milstein"]:
            var_Y, var_P, share = measure_levels(rng, scheme, kind, levels, n, sampler=sampler)
            rate = -np.polyfit(levels[2:], np.log2(var_Y[2:]), 1)[0]

            # I use levels 2 to 8 for the fit. For the work comparison I stop at level 6 (64 steps).
            mlmc_work = np.sum(optimal_samples(var_Y[:7], C, eps) * C)
            plain_work = np.ceil(2 * var_P[6] / eps**2) * 64

            # For the digital, share[8] tells us how often the two grids disagree on the payment.
            rows.append(dict(option=name, scheme=scheme, rate=round(rate, 2), share_level_8=share[8],
                             saving=round(plain_work / mlmc_work, 1)))
            print(rows[-1])
            ax.semilogy(levels[1:], var_Y[1:], lines[name], color=colors[scheme], label=f"{name}, {scheme}")

    left.set_title("Digital and call")
    right.set_title("Baskets")
    for ax in (left, right):
        ax.set(xlabel="level", ylabel="variance of Y")
        ax.legend(loc="lower left", fontsize="small")
    fig.tight_layout()
    fig.savefig("fig4_options.pdf")

    with open("table3_options.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows


def experiment_6(eps=2e-4):
    # For Figure 5 and Table 4 I varied the volatility and kept the finest grid at 64 steps.
    # We compare the work for the same sampling variance. The pricing bias can still change.
    rng = np.random.default_rng([SEED, 6])
    levels = np.arange(0, 7)
    volatilities = [0.05, 0.1, 0.2, 0.4, 0.8]
    C = np.array([cost_per_sample(level, 2) for level in levels])
    rows = []
    fig, ax = plt.subplots()
    for scheme in ["Euler", "Milstein"]:
        savings = []
        for sigma in volatilities:
            var_Y, var_P, share = measure_levels(rng, scheme, "call", levels, 400_000,
                                                 sampler=partial(level_samples, sigma=sigma))

            mlmc_work = np.sum(optimal_samples(var_Y, C, eps) * C)
            plain_work = np.ceil(2 * var_P[6] / eps**2) * 64
            savings.append(plain_work / mlmc_work)

            # Compare the variance of the first correction with that of the 64-step payoff.
            rows.append(dict(scheme=scheme, volatility=sigma, relative_var_Y=round(var_Y[1] / var_P[6], 5),
                             saving=round(savings[-1], 1)))
            print(rows[-1])
        ax.plot(volatilities, savings, "o-", label=scheme)

    ax.axhline(1, color="gray", linestyle="--", label="no saving")
    ax.set_xscale("log")
    ax.set_xticks(volatilities)
    ax.set_xticklabels([f"{sigma:.0%}" for sigma in volatilities])
    ax.minorticks_off()
    ax.set_ylim(bottom=0)
    ax.set(xlabel="volatility", ylabel="saving (plain work ÷ MLMC work)", title="Projected MLMC saving on the 64-step grid")
    ax.legend(loc="upper right")
    fig.savefig("fig5_volatility.pdf")

    with open("table4_volatility.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows


if __name__ == "__main__":
    experiment_1()
    experiment_2()
    rows, all_runs = experiment_3()
    figure_3(rows, all_runs)
    experiment_4()
    experiment_5()
    experiment_6()
