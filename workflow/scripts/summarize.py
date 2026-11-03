# scripts/combine_results.py

import os
import sys
import argparse
import numpy as np
import pandas as pd
from pathlib import Path
from itertools import chain

sys.path.append(os.path.join(os.path.dirname(__file__), ".."))
from scripts.utils import load_config, gmt2dict
from scripts.metrics import compute_pleiotropy


def main(savepath: str, fdr_deg: float) -> None:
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

    counts = pd.read_csv(Path(countsfile), index_col=0)
    dea = pd.read_csv(Path(savepath, "deseq2.csv"), index_col=0)
    disp = pd.read_csv(Path(savepath, "deseq2_dispersions.csv"), index_col=0)
    deg = dea[dea["padj"] < fdr_deg].sort_values(by="padj")[:100]["SYMBOL"]  # TO DO
    sample_size_control = len([col for col in counts.columns if control_tag in col])
    sample_size_treat = len([col for col in counts.columns if treat_tag in col])
    dfout = pd.DataFrame()
    for lib in libnames:
        gmtfile = Path("../resources/Ontologies", libraries[lib])  # TO DO
        libdict = gmt2dict(gmtfile, gene_start=3)  # TO DO
        p = compute_pleiotropy(libdict, deg.values)
        libgenes = set(chain.from_iterable(libdict.values()))
        db_coverage = set(dea["SYMBOL"].values).intersection(libgenes)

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
            "med abs logFC ": dea["logFC"].abs().median(),
            "med disp final": disp["dispersion_final"].median(),
            "signal_concentration": dea["logFC"].abs().sort_values(ascending=False).iloc[: int(0.05 * len(dea))].sum()
            / dea["logFC"].abs().sum(),
            "db_coverage": len(db_coverage),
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
