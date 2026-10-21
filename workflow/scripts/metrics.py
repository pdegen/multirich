import numpy as np


def weighted_mean_robustness(dat):
    return np.mean(dat * np.arange(1, len(dat) + 1)) / sum(dat)


def experiment_wise_robustness(dat):
    n_gene_sets = sum(dat)
    n_pipe = len(dat)

    score = 0
    for k_minus, n_sig in enumerate(dat):
        k = k_minus + 1
        score += n_sig * (k - 1) / (n_gene_sets * (n_pipe - 1))
    return score


def trim_leading_zeros(dat):
    for i in range(len(dat)):
        if dat[i] != 0:
            return dat[i:]
    return []


def trim_trailing_zeros(dat):
    for i in range(len(dat) - 1, -1, -1):
        if dat[i] != 0:
            return dat[: i + 1]
    return []


def polarization(dat):
    """Mass fraction at extreme tails, penalized by asymmetry."""
    n_gene_sets = sum(dat)
    dat_trimmed = trim_trailing_zeros(dat)
    dat_trimmed = trim_leading_zeros(dat_trimmed)
    if len(dat_trimmed) == 1:
        return 0
    score = (dat_trimmed[0] + dat_trimmed[-1]) / n_gene_sets
    score *= 1 - np.abs(dat_trimmed[0] - dat_trimmed[-1]) / n_gene_sets
    return score


def polarization_sqrdextrm_meanb(dat):
    """Extremity, measured by squared distance, times mean balance."""
    dat = np.asarray(dat, dtype=float)
    G = dat.sum()
    K = len(dat)

    if G == 0 or K <= 1:
        return 0.0

    p = dat / G
    x = np.arange(K) / (K - 1)
    d = 2 * np.abs(x - 0.5)

    squared_extremity = np.sum(p * d**2)
    mean_position = np.sum(p * x)
    mean_balance = 4 * mean_position * (1 - mean_position)

    return squared_extremity * mean_balance
