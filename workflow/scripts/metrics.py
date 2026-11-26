import numpy as np
from collections import Counter
from sklearn.metrics import matthews_corrcoef, precision_score, recall_score, f1_score, accuracy_score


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


def polarization_norm_std(bin_counts):
    """
    Compute the normalized standard deviation from histogram counts.
    Histogram bins range [1, len(bin_counts)] with width 1.
    """
    K = len(bin_counts)
    bin_edges = np.arange(1, K + 2)
    counts = np.asarray(bin_counts, dtype=float)
    edges = np.asarray(bin_edges, dtype=float)

    centers = (edges[:-1] + edges[1:]) / 2
    mean = np.average(centers, weights=counts)
    variance = np.average((centers - mean) ** 2, weights=counts)

    n = np.sum(bin_counts)
    max_std = (K - 1) / 2

    if n % 2 == 1:
        max_std *= np.sqrt(1 - 1 / n**2)
    return np.sqrt(variance) / max_std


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


def binary_class_metrics(pred, truth):
    mcc = matthews_corrcoef(truth, pred)
    precision = precision_score(truth, pred, zero_division=0)
    recall = recall_score(truth, pred, zero_division=0)
    f1 = f1_score(truth, pred, zero_division=0)
    accuracy = accuracy_score(truth, pred)
    return mcc, precision, recall, f1, accuracy


def print_binary_class_metrics(pred, truth):
    mcc, precision, recall, f1, accuracy = metrics(pred, truth)
    print(f"{'MCC:':<12} {mcc:.3f}")
    print(f"{'Precision:':<12} {precision:.3f}")
    print(f"{'Recall:':<12} {recall:.3f}")
    print(f"{'Accuracy:':<12} {accuracy:.3f}")
    print(f"{'F1 Score:':<12} {f1:.3f}")


def compute_pleiotropy(go_ontology: dict, genes: list[str]) -> dict[str, int]:
    counts = Counter(gene for gene_list in go_ontology.values() for gene in set(gene_list))

    return {gene: counts[gene] for gene in genes}


def gini(x):
    x = np.abs(np.asarray(x))
    x = x[~np.isnan(x)]

    if len(x) == 0 or np.sum(x) == 0:
        return np.nan

    x = np.sort(x)
    n = len(x)

    return (2 * np.sum(np.arange(1, n + 1) * x)) / (n * np.sum(x)) - (n + 1) / n
