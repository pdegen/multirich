import pandas as pd

def load_gmt(file_path: str) -> dict[str, list[str]]:
    """Loads a GMT-like file into a dict: pathway -> list of genes"""
    pathways = {}
    with open(file_path, "r") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                pathway_name = parts[0]
                genes = parts[2:]  # skip description
                pathways[pathway_name] = genes
    return pathways

def get_net_from_dict(library_dict: dict[str, list[str]]) -> pd.DataFrame:
    """Convert gene set dictionary to dataframe"""
    return (
        pd.DataFrame.from_dict(library_dict, orient="index")
        .stack()
        .reset_index(level=1, drop=True)
        .reset_index()
        .rename(columns={"index": "source", 0: "target"})
    )