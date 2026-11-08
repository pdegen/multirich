# scripts/combine_results.py

import os
import shutil
import sys
import argparse
import glob
from typing import Optional, List, Union
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import fdrcorrection

sys.path.append(os.path.join(os.path.dirname(__file__), ".."))
from scripts.utils import load_config


def mean_pval(pvals):
    pv = pvals.copy()  # pvals is read-only
    pv[pv == 0] = 1e-30  # Impute zeros with a small number; TO DO: change to 1/n_perms or something
    pv = pv.astype(float)  # else np.log10 might complain
    return 10 ** np.nanmean(np.log10(pv))


# TO DO: refactor
def combine_results(dfs, is_go: bool = False) -> pd.DataFrame:
    combined_df = pd.concat(dfs, axis=1, keys=[d.index.name for d in dfs])
    combined_df.columns = pd.MultiIndex.from_product([combined_df.columns.levels[0], combined_df.columns.levels[1]])

    # Calculate combined pvals only for common terms
    combined_df_common = combined_df  # .dropna(axis=0)
    summary_df = pd.DataFrame(index=combined_df_common.index)
    summary_df["enrichmentScore Mean"] = combined_df_common.xs("enrichmentScore", axis=1, level=1).apply(
        np.nanmean, axis=1
    )
    summary_df["enrichmentScore SD"] = combined_df_common.xs("enrichmentScore", axis=1, level=1).apply(
        np.nanstd, axis=1
    )
    if "pvalue" in combined_df.columns:
        # TO DO: use better p-val combination method
        summary_df["Combined pvalue"] = combined_df_common.xs("pvalue", axis=1, level=1).apply(mean_pval, axis=1)
        summary_df["Combined FDR"] = fdrcorrection(summary_df["Combined pvalue"])[1]
    else:
        print("TO DO: fix pvals")
        summary_df["Combined pvalue"] = combined_df_common.xs("p.adj", axis=1, level=1).apply(mean_pval, axis=1)
        summary_df["Combined FDR"] = fdrcorrection(summary_df["Combined pvalue"])[1]

    summary_df.columns = pd.MultiIndex.from_product([["Combined"], summary_df.columns])
    summary_df = pd.concat([combined_df_common, summary_df], axis=1)

    def combine_col(row):
        vals = row.dropna().unique()
        return vals[0] if vals.size > 0 else np.nan

    if "Description" in summary_df.columns:
        summary_df["Description"] = summary_df.loc[:, pd.IndexSlice[:, "Description"]].apply(combine_col, axis=1)
        summary_df.drop("Description", level=1, axis=1, inplace=True)
    else:
        summary_df["Description"] = summary_df.index

    if is_go and "ONTOLOGY" in summary_df.columns:
        summary_df["ONTOLOGY"] = summary_df.loc[:, pd.IndexSlice[:, "ONTOLOGY"]].apply(combine_col, axis=1)
        summary_df.drop("ONTOLOGY", level=1, axis=1, inplace=True)

    # Better multiindex
    lvl0 = summary_df.columns.get_level_values(level=0)
    lvl0 = [val.split(".")[0] for val in lvl0]
    lvl00 = summary_df.columns.get_level_values(level=0)
    lvl1 = [val.split(".")[1] if len(val.split(".")) > 1 else "nan" for val in lvl00]
    lvl2 = list(summary_df.columns.get_level_values(level=1))

    lvl0[-1] = "nan"

    if is_go and False:  # TO DO
        lvl0[-2] = "nan"
        lvl2[-2] = "Description"
        lvl2[-1] = "ONTOLOGY"
    else:
        lvl2[-1] = "Description"

    tuples = list(zip(*[lvl0, lvl1, lvl2], strict=True))
    summary_df.columns = pd.MultiIndex.from_tuples(tuples, names=["Tool", "Metric", "Value"])

    return summary_df


def format_table(tab: pd.DataFrame, tool: str, metric: str) -> pd.DataFrame:
    tab.rename(
        {
            "NOM p-val": "pvalue",
            "p.adjusted": "p.adj",
            "ES": "enrichmentScore",
            "score": "enrichmentScore",
            "Term": "Description",
            "FDR q-val": "qvalue",
        },
        axis=1,
        inplace=True,
    )

    tab.index.name = tool + "." + metric  # hacky
    return tab


def main(savepath: str, output_files: List[str]) -> None:
    # Get latest config file
    config_file = os.path.join(savepath, "config.yaml")
    orig_config_file = os.path.join("../config", "config.yaml")
    shutil.copy(orig_config_file, config_file)
    config = load_config(config_file)

    metrics = config.get("metrics", [])
    libraries = config.get("libraries", [])
    libnames = list(libraries.keys())
    tools_dict = config.get("tools_dict", dict())
    tools = list(tools_dict.keys())
    if any([v != "ranked" for v in tools_dict.values()]):
        metrics += ["none"]

    input_files = []

    for f in glob.glob(f"{savepath}/syn.*[tc]sv"):
        parts = os.path.basename(f).split(".")
        if len(parts) >= 4 and parts[2] in metrics and parts[3] in libnames and parts[1] in tools:
            input_files.append(f)

    if len(input_files) < 2:
        print("Savepath:", savepath)
        print("Fewer than 2 input_files found, nothing to combine...")
        return
    else:
        print(f"Found {len(input_files)} input files:\n", *[o + "\n" for o in input_files])

    for library in libraries:

        tab_dict = {}
        output_files_lib = next(o for o in output_files if library in o)  # TO DO: careful

        is_go = library == "GO"

        for tool in tools:
            for file in input_files:
                filename = os.path.basename(file)
                file_tool, file_metric, file_lib = filename[4:].split(".")[:3]  # filename[4:] = syn. prefix
                if library != file_lib or tool != file_tool:
                    continue

                metric = file_metric

                sep = "\t" if os.path.splitext(file)[-1] == ".tsv" else ","
                tab = pd.read_csv(file, index_col=0, sep=sep)
                tab = format_table(tab, tool, metric)
                tab_dict[tab.index.name] = tab

                # string contains terms enriched in "both" directions;
                # also top refers to negative value rankings and vice versa # update no 29 2025: they fixed this?
                if tool.lower() == "string":
                    tab["Direction"] = tab["direction"].apply(
                        # lambda x: "Up" if x == "bottom" else "Down" if x == "top" else "Both"
                        lambda x: "Up" if x == "top" else "Down" if x == "bottom" else "Both"
                    )
                # cerno does not have directionality info
                elif tool.lower() == "cerno":  # TO DO: add isDirectional as param
                    tab["Direction"] = "Unknown"
                else:
                    tab["Direction"] = tab["enrichmentScore"].apply(lambda x: "Up" if x > 0 else "Down")

                if is_go and "Ontology" in tab:
                    tab.rename({"Ontology": "ONTOLOGY"}, axis=1, inplace=True)

        # Combine results
        cols = ["enrichmentScore", "pvalue", "qvalue", "p.adj", "Description", "Direction"]
        if is_go:
            cols += ["ONTOLOGY"]

        common_cols = set.intersection(*(set(df.columns) for df in tab_dict.values()))  # TO DO
        cols = [col for col in cols if col in common_cols]
        dfs = [d[cols] for d in tab_dict.values()]
        summary_df = combine_results(dfs, is_go)
        summary_df.to_csv(output_files_lib, index=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Combine results and save output.")

    # Positional argument for the save path
    parser.add_argument("savepath", type=str, help="Path to save the combined results.")

    # Positional argument for a variable number of final outputs
    parser.add_argument("final_outputs", nargs="+", help="List of final output files.")

    args = parser.parse_args()
    savepath = args.savepath
    output_files = args.final_outputs

    main(savepath, output_files)
