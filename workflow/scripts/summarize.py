# scripts/combine_results.py

import os
import sys
import argparse
import numpy as np
import pandas as pd
import pickle
from pathlib import Path
from itertools import chain

sys.path.append(os.path.join(os.path.dirname(__file__), ".."))
from scripts.utils import load_config, gmt2dict
from scripts.metrics import compute_pleiotropy, gini, experiment_wise_robustness, polarization_norm_std


def main(savepath: str, fdr_deg: float, max_deg_frac: float = 0.2) -> None:
    # Get latest config file
    config_file = os.path.join(savepath, "config.yaml")
    config = load_config(config_file)

    libraries = config.get("libraries", [])
    libnames = list(libraries.keys())
    countsfile = config.get("counts", str)
    control_tag = config.get("control_tag", str)
    treat_tag = config.get("treat_tag", str)
    organism = config.get("organismKEGG", str)
    project_name = config.get("project_name", str)

    tools_dict = config.get("tools_dict", dict())
    metrics = config.get("metrics", [])
    max_robustness = len(metrics) * len(tools_dict)

    sep = "," if Path(countsfile).suffix.lower() == ".csv" else "\t"
    counts = pd.read_csv(Path(countsfile), index_col=0, sep=sep)
    dea = pd.read_csv(Path(savepath, "deseq2.csv"), index_col=0)
    disp = pd.read_csv(Path(savepath, "deseq2_dispersions.csv"), index_col=0)
    deg = dea[dea["padj"] < fdr_deg].sort_values(by="padj")["SYMBOL"]
    max_deg = int(max_deg_frac * len(dea))
    deg = deg.iloc[:max_deg]
    sample_size_control = len([col for col in counts.columns if control_tag in col])
    sample_size_treat = len([col for col in counts.columns if treat_tag in col])
    with open(Path(f"{savepath}/combined/syn.summary_dict.{project_name}.txt"), "rb") as f:
        summary_dict = pickle.load(f)

    dfout = pd.DataFrame()
    for lib in libnames:
        gmtfile = Path("../resources/Ontologies", libraries[lib])  # TO DO
        libdict = gmt2dict(gmtfile)
        p = compute_pleiotropy(libdict, deg.values)
        libgenes = set(chain.from_iterable(libdict.values()))
        db_coverage = set(dea["SYMBOL"].values).intersection(libgenes)
        robustness_df = summary_dict[lib]["robustness_df"]
        robs, _ = np.histogram(robustness_df["Robustness"], bins=max_robustness, range=(1, max_robustness + 1))

        preds = {
            "Project": project_name,
            "Library": lib,
            "Pleiotropy Median": np.median(list(p.values())),
            "Pleiotropy Mean": np.mean(list(p.values())),
            "Sample Size Control": sample_size_control,
            "Sample Size Treat": sample_size_treat,
            "Sample size": sample_size_control + sample_size_treat,
            "Organism": organism,
            "n_genes": len(dea),
            "med abs logFC": dea["logFC"].abs().median(),
            "med disp final": disp["dispersion_final"].median(),
            "signal_concentration": dea["logFC"].abs().sort_values(ascending=False).iloc[: int(0.05 * len(dea))].sum()
            / dea["logFC"].abs().sum(),
            "gini": gini(dea["logFC"].abs()),
            "db_coverage": len(db_coverage),
            "Robustness": experiment_wise_robustness(robs),
            "Polarization": polarization_norm_std(robs),
        }

        dfout = pd.concat([dfout, pd.DataFrame.from_dict(preds, orient="index").T], axis=0)

    dfout.to_csv(Path(savepath, f"combined/syn.sumstats.{project_name}.csv"), index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Summarize results.")

    # Positional argument for the save path
    parser.add_argument("savepath", type=str, help="Path to save the summary statistics.")
    parser.add_argument("fdr_deg", type=float, help="FDR threshold to define DEGs.")

    args = parser.parse_args()
    savepath = args.savepath
    fdr_deg = args.fdr_deg

    main(savepath, fdr_deg)
