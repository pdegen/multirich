# scripts/combine_libs.py

import os
import yaml
import argparse
import pandas as pd
from typing import List, Dict
from explore_results import get_sig_dict, create_intersection_robustness_df
from utils import pickler, gmt2df


def create_summary_dict(
    savepath: str,
    libraries: Dict[str, str],
    tools: List[str],
    metrics: List[str],
    project_name: str,
    qval: float = 0.05,
    save: bool = False,
    go_sem_sim: bool = False,
) -> Dict:
    lib_names = libraries.keys()
    summary_dict: Dict = {lib: {} for lib in lib_names}
    for lib in lib_names:
        summary_df = pd.read_csv(f"{savepath}/syn.combined.{lib}.{project_name}.csv", index_col=0, header=[0, 1, 2])
        summary_df.sort_values(by=("Combined", "nan", "Combined FDR"))
        summary_dict[lib]["summary_df"] = summary_df
        sig_dict = get_sig_dict(summary_df, tools, metrics, qval=qval, verbose=True)
        robustness_df = create_intersection_robustness_df(sig_dict)
        robustness_df = format_robustness_df(robustness_df, project_name, savepath, lib, libraries, summary_df)
        summary_dict[lib]["robustness_df"] = robustness_df

    # Store results in dictionary for meta-analysis
    if save:
        print(f"Saving summary dict with qval threshold = {qval}")
        outfile = os.path.join(savepath, f"syn.summary_dict.{project_name}.txt")
        pickler(summary_dict, outfile)

    return summary_dict


def format_robustness_df(
    robustness_df: pd.DataFrame,
    project_name: str,
    savepath: str,
    lib: str,
    libraries: Dict[str, str],
    summary_df: pd.DataFrame,
) -> pd.DataFrame:
    outfile = os.path.join(savepath, f"syn.robustness.{lib}.{project_name}.csv")
    d = robustness_df
    if len(d) < 1:
        print(f"No terms found for {lib}")
        pd.DataFrame([f"No terms found for {lib}"]).to_csv(outfile)
        return d

    is_go = d.index[0].startswith("GO:")

    # Append GO sub-ontology
    if is_go and False:  # TO DO
        d["ID"] = d.index.str.split("_").str[0]
        ont = pd.DataFrame(summary_df[("nan", "nan", "ONTOLOGY")].values, index=summary_df.index, columns=["ONTOLOGY"])
        d = d.merge(ont["ONTOLOGY"], left_on="ID", right_index=True, how="left")

    if "Direction" not in d:
        d["Direction"] = d.index.str.split("_").str[1].str.strip()

    d.index = d.index.str.split("_").str[0]
    d.rename({"Factors": "Configurations"}, axis=1, inplace=True)
    d["Combined FDR"] = summary_df.loc[d.index, ("Combined", "nan", "Combined FDR")]

    d.sort_values(by=["Robustness", "Combined FDR"], ascending=[False, True], inplace=True)

    # Column order
    cols = ["Description", "Robustness", "Direction", "Combined FDR"]

    if "Category" in d.columns:
        cols.insert(2, "Category")

    cols.append("Configurations")

    # Check if genes from gmt file can be appended
    gmt_file = libraries[lib]
    gmt_found = False
    if gmt_file.endswith(".gmt") and (os.path.isfile(gmt_file)):
        gmt_found = True
    elif os.path.isfile(os.path.join("../resources/Ontologies", gmt_file)):
        gmt_file = os.path.join("../resources/Ontologies", gmt_file)
        gmt_found = True
    if gmt_found:
        print("Attempting to append genes from .gmt to robustness df")
        gmt = gmt2df(gmt_file)
        if "Genes" in gmt:
            gmt.set_index("ID", inplace=True)
            d = d.merge(gmt["Genes"], left_index=True, right_index=True, how="left")
            d["Genes"] = d["Genes"].apply(lambda s: "; ".join(g for g in s))
            cols.append("Genes")
        else:
            print("No 'Genes' column found in gmt file...")
    elif gmt_file.endswith(".gmt"):
        print(f"gmt file not found: {gmt_file}")

    if gmt_found and (d.index[:10] == d["Description"].str.strip().iloc[:10]).all():
        print("Possibly missing term description, adding from gmt file")
        d["Description"] = gmt.loc[d.index, "Description"]

        if "Category" in gmt.columns and "Category" not in d.columns:
            d["Category"] = gmt.loc[d.index, "Category"]
            cols.insert(1, "Category")

    d = d[cols]
    d.to_csv(outfile)
    return d


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Combine results and save output.")
    parser.add_argument("savepath", type=str, help="Path to save the combined results.")
    args = parser.parse_args()
    savepath = args.savepath

    config_file_path = os.path.join(savepath, "config.yaml")
    with open(config_file_path, "r") as stream:
        config = yaml.safe_load(stream)

    libs = config.get("libraries", dict())
    tools_dict = config.get("tools_dict", dict())
    tools = list(tools_dict.keys())
    metrics = config.get("metrics", [])
    if any([v != "ranked" for v in tools_dict.values()]):
        metrics += ["none"]
    project_name = config.get("project_name")
    qval = config.get("qval")
    save = config.get("save_summary_dict")
    savepath_combined = os.path.join(savepath, "combined")

    # GoSemSim
    go_sem_sim = False
    # go_sem_sim = config.get("go_sem_sim")
    # if go_sem_sim:
    #     figpath = os.path.join("results", project_name, "figures")
    #     organismKEGG = config.get("organismKEGG")
    #     go_sem_sim_max_distance = config.get("go_sem_sim_max_distance")
    #     sim_matrix_cache_folder = os.path.join("results", project_name, ".cache")

    #     match organismKEGG:
    #         case "mmu":
    #             org = "Org.Mm.eg.db"
    #         case "hsa":
    #             org = "Org.Hs.eg.db"
    #         case _:
    #             raise Exception(f"Organism not supported: {organismKEGG}")

    create_summary_dict(savepath_combined, libs, tools, metrics, project_name, qval, save, go_sem_sim=go_sem_sim)
