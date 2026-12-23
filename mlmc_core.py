"""
The calculations for my project on Multilevel Monte Carlo (MLMC) for pricing options.

It contains the option payoffs, the exact Black-Scholes prices, the Euler and Milstein simulations, MLMC itself,
and plain Monte Carlo for comparison. RUNME.py uses these functions to make the figures and tables.

The method comes from M. B. Giles, "Multilevel Monte Carlo Path Simulation", Operations Research 56(3), 2008.
"""
import numpy as np
from scipy.stats import norm

# I used the same settings as Giles (2008, Section 6.1) for the European call.
S0, K, R, SIGMA, T = 1.0, 1.0, 0.05, 0.2, 1.0


def black_scholes(kind):
    # Get the exact call or digital price. I use the call price to check the error in Experiment 3.
    d1 = (np.log(S0/K) + (R + SIGMA**2/2)*T) / (SIGMA*np.sqrt(T))
    d2 = d1 - SIGMA*np.sqrt(T)
    if kind == "call":
        return S0*norm.cdf(d1) - K*np.exp(-R*T)*norm.cdf(d2)
    return np.exp(-R*T)*norm.cdf(d2)


def payoff(S, kind):
    # Discount what each path pays at maturity. The digital pays one unit only if S exceeds K.
    if kind == "call":
        return np.exp(-R*T) * np.maximum(S - K, 0)
    return np.exp(-R*T) * (S > K)


def brownian_increments(rng, n_steps, n_paths):
    # Each column is one path. Multiplying by sqrt(h) gives each increment variance h.
    h = T / n_steps
    return np.sqrt(h) * rng.standard_normal((n_steps, n_paths))


def coarsen(dW, M):
    # We add M consecutive increments so the coarse grid follows the same Brownian path.
    groups = dW.reshape(dW.shape[0] // M, M, *dW.shape[1:])
    return groups.sum(axis=1)


def terminal_price(dW, scheme, sigma=SIGMA):
    # Use Euler or Milstein to get the final stock price. Only Experiment 6 changes sigma.
    h = T / dW.shape[0]
    S = S0
    for dw in dW:
        factor = 1 + R*h + sigma*dw
        if scheme == "Milstein":
            # This term has zero mean because the expected value of dw**2 is h.
            factor = factor + 0.5 * sigma**2 * (dw**2 - h)
        S = S * factor
    return S


def level_samples(rng, level, n_paths, M, scheme, kind, sigma=SIGMA):
    # Return the correction Y and the fine payoff P for each path.
    dW = brownian_increments(rng, M**level, n_paths)
    P_fine = payoff(terminal_price(dW, scheme, sigma), kind)
    if level == 0:
        # There is no coarser grid at level 0, so Y is just the payoff.
        return P_fine, P_fine
    P_coarse = payoff(terminal_price(coarsen(dW, M), scheme, sigma), kind)
    return P_fine - P_coarse, P_fine


def cost_per_sample(level, M):
    # I count the time steps on both grids. Level 0 needs just one step.
    if level == 0:
        return 1
    return M**level + M**(level - 1)


def level_sums(rng, level, n, M, scheme, kind, sampler=level_samples):
    # I run the paths in batches so I don't have to store all of them at once.
    totals = np.zeros(5)  # sum(Y), sum(Y**2), sum(P), sum(P**2), count of nonzero Y
    batch = max(1, 2**20 // M**level)
    done = 0
    while done < n:
        size = min(batch, n - done)
        Y, P = sampler(rng, level, size, M, scheme, kind)
        totals += [Y.sum(), np.sum(Y**2), P.sum(), np.sum(P**2), np.count_nonzero(Y)]
        done += size
    return totals


def optimal_samples(V, C, eps):
    # I allow eps**2/2 for sampling variance. Levels with a higher V/C get more paths.
    total = np.sum(np.sqrt(V * C))
    N = (2 / eps**2) * np.sqrt(V / C) * total
    return np.ceil(N).astype(int)


def mlmc(rng, eps, M, scheme, kind="call", n_start=1000, L_max=10):
    # Estimate the price and return the finest level, the path counts and the total work.
    n, sum_Y, sum_Y2 = [], [], []
    for L in range(L_max + 1):
        # Start with a few paths to estimate the variance on the new level.
        totals = level_sums(rng, L, n_start, M, scheme, kind)
        n.append(n_start)
        sum_Y.append(totals[0])
        sum_Y2.append(totals[1])

        # Adding a level can change how many paths we need on earlier levels too.
        mean_Y = np.array(sum_Y) / np.array(n)
        V = np.array(sum_Y2) / np.array(n) - mean_Y**2
        C = np.array([cost_per_sample(level, M) for level in range(L + 1)])
        N = optimal_samples(V, C, eps)

        # We keep the samples we already have and run only the extra ones.
        for level in range(L + 1):
            missing = N[level] - n[level]
            if missing > 0:
                totals = level_sums(rng, level, missing, M, scheme, kind)
                n[level] += missing
                sum_Y[level] += totals[0]
                sum_Y2[level] += totals[1]

        # The last correction can be small by chance, so I check the previous one too.
        # With first-order bias, dividing the previous mean by M puts it on the scale of level L.
        mean_Y = np.array(sum_Y) / np.array(n)
        limit = (M - 1) * eps / np.sqrt(2)
        if L >= 2 and abs(mean_Y[L-1]) / M < limit and abs(mean_Y[L]) < limit:
            return dict(price=mean_Y.sum(), L=L, N=np.array(n), cost=np.sum(np.array(n) * C))
    raise RuntimeError("needs more levels than L_max")


def standard_mc(rng, eps, L, M, scheme, kind="call"):
    # Run plain MC on the same finest grid that MLMC chose for this run.
    steps = M**L
    # I use the first 10,000 paths to estimate the variance and keep them in the final average.
    done = 10_000
    P = payoff(terminal_price(brownian_increments(rng, steps, done), scheme), kind)
    total = P.sum()
    N = int(np.ceil(2 * P.var() / eps**2))

    batch = max(1, 2**20 // steps)
    while done < N:
        size = min(batch, N - done)
        P = payoff(terminal_price(brownian_increments(rng, steps, size), scheme), kind)
        total += P.sum()
        done += size

    return dict(price=total / done, N=done, cost=done * steps)


def measure_levels(rng, scheme, kind, levels, n, sampler=level_samples):
    # For M = 2, return the variances of Y and P and the fraction of paths where Y is nonzero.
    totals = np.array([level_sums(rng, level, n, 2, scheme, kind, sampler=sampler) for level in levels])
    var_Y = totals[:, 1] / n - (totals[:, 0] / n)**2
    var_P = totals[:, 3] / n - (totals[:, 2] / n)**2
    share = totals[:, 4] / n
    return var_Y, var_P, share


def basket_samples(rng, level, n_paths, M, scheme, kind, d=5, rho=0.25):
    # Get the correction and fine payoff for a basket of d correlated stocks.
    steps = M**level

    corr = np.full((d, d), rho)
    np.fill_diagonal(corr, 1.0)
    A = np.linalg.cholesky(corr)
    # Each row holds one increment per stock. Multiplying by A.T gives the required correlations.
    dW = brownian_increments(rng, steps, n_paths * d).reshape(steps, n_paths, d) @ A.T

    # The call is on the basket, so we average the stock prices first and then take the payoff.
    P_fine = payoff(terminal_price(dW, scheme).mean(axis=1), kind)
    if level == 0:
        return P_fine, P_fine
    P_coarse = payoff(terminal_price(coarsen(dW, M), scheme).mean(axis=1), kind)
    return P_fine - P_coarse, P_fine
