import os
import yaml
import pickle
import gzip
import csv
import logging
import mygene
import pandas as pd
from pathlib import Path
from typing import Dict, Any

from memory_profiler import memory_usage
from functools import wraps
from pathlib import Path


def setup_logger(savepath: str, name: str, overwrite: bool = True) -> logging.Logger:
    logpath = Path(savepath, "log")
    Path(logpath).mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger(name)
    logger.setLevel(logging.DEBUG)

    # Avoid duplicate handlers if called multiple times
    if logger.handlers:
        return logger

    formatter = logging.Formatter(fmt="%(asctime)s | %(levelname)-8s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S")

    logfile = Path(logpath / f"log.{name}.txt")

    if overwrite and logfile.exists():
        logfile.unlink()

    file_handler = logging.FileHandler(logfile, mode="a")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)

    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(formatter)

    logger.addHandler(file_handler)
    logger.addHandler(console_handler)

    return logger


def profile_peak_memory(func):
    @wraps(func)
    def wrapper(*args, **kwargs):
        result = None

        def run():
            nonlocal result
            result = func(*args, **kwargs)

        peak_mem = memory_usage((run, (), {}), retval=False, max_usage=True, interval=0.05)

        print(f"{func.__name__}: peak memory = {peak_mem:.1f} MiB")
        return result

    return wrapper


def pickler(contents, filepath):
    """Store arbitrary Python object in filepath"""
    with open(filepath, "wb") as fp:
        pickle.dump(contents, fp)


def load_config(file_path: str) -> Dict[str, Any]:
    with open(file_path, "r") as file:
        config = yaml.safe_load(file)
    return config


def gmt2net(gmt_file) -> pd.DataFrame:
    """Reads a GMT-like file into a long df exploded by gene"""
    libdf = gmt2df(gmt_file)
    libnet = libdf[["ID", "Genes"]].rename({"ID": "source", "Genes": "target"}, axis=1)
    return libnet.explode("target")


def gmt2df(gmt_file: str) -> pd.DataFrame:
    """
    Reads a GMT-like file into a df
    """
    gene_sets = []
    with open(gmt_file) as file:
        for line in file:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                id = parts[0]
                description = parts[1]
                genes = parts[2:]
                gene_sets.append({"ID": id, "Description": description, "Genes": genes})
    return pd.DataFrame(gene_sets)


def gmt2dict(file_path: str) -> dict[str, list[str]]:
    """
    Loads a GMT-like file into a dict: pathway -> list of genes
    """
    pathways = {}
    with open(file_path, "r") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                pathway_name = parts[0]
                genes = parts[2:]
                pathways[pathway_name] = genes
    return pathways


def dict2net(library_dict: dict[str, list[str]]) -> pd.DataFrame:
    """Convert gene set dictionary to dataframe"""
    return (
        pd.DataFrame.from_dict(library_dict, orient="index")
        .stack()
        .reset_index(level=1, drop=True)
        .reset_index()
        .rename(columns={"index": "source", 0: "target"})
    )


def ensp_to_gene_symbol(ensp_ids, species):
    mg = mygene.MyGeneInfo()
    print("quering for", species)
    # Query mygene.info with the list of ENSP IDs
    result = mg.querymany(ensp_ids, scopes="ensembl.protein", fields="symbol", species=species)

    # Extract gene symbols
    symbols = {item["query"]: item.get("symbol", "N/A") for item in result}

    return symbols


def create_gmt_ensembleprot(df, output_file, min_size=0, max_size=1e30):
    # Group by term and description (or category), and collect the ensemblprot IDs into lists
    grouped = df.groupby(["term", "category", "description"])["#string_protein_id"].apply(list).reset_index()

    with open(output_file, "w") as f:
        for _, row in grouped.iterrows():
            # Write each line in the required GMT format
            term = row["term"]
            cat = row["category"]
            description = row["description"]
            ensemblprot_list = row["#string_protein_id"]
            if min_size <= len(ensemblprot_list) <= max_size and cat in ["BP", "MF", "CC"]:
                # Format the row: term, cat, description, and list of ensemblprots
                f.write(f"{term}\t{cat}\t{description}\t" + "\t".join(ensemblprot_list) + "\n")


def create_string_gmt(infile, outfile, orgid, species="", **kwargs):
    """
    Convert STRING db enrichment file to gmt file
    """
    if species == "":
        species = orgid

    tab = pd.read_csv(infile, sep="\t")
    tab = tab[tab["term"].str.startswith("GO:")]

    prot2symbol_file = str(Path(outfile).parent / f"prot2symbol.{species}.csv")

    if os.path.isfile(prot2symbol_file):
        gene_symbols = pd.read_csv(prot2symbol_file, index_col=0)
        gene_symbols = gene_symbols["SYMBOL"].to_dict()
    else:
        print("Retrieving gene symbols...")
        protids = list(set(tab["#string_protein_id"].str.split(f"{orgid}.").str[1]))
        gene_symbols = ensp_to_gene_symbol(protids, species=species)
        df = pd.DataFrame(gene_symbols.values(), index=gene_symbols.keys(), columns=["SYMBOL"])
        df.to_csv(prot2symbol_file)

    tab["#string_protein_id"] = tab["#string_protein_id"].str.replace(f"{orgid}.", "")
    tab["#string_protein_id"] = tab["#string_protein_id"].map(gene_symbols).fillna(tab["#string_protein_id"])
    tab["#string_protein_id"] = tab["#string_protein_id"].str.upper()

    cat_dict = {
        "Biological Process (Gene Ontology)": "BP",
        "Cellular Component (Gene Ontology)": "CC",
        "Molecular Function (Gene Ontology)": "MF",
    }

    tab["category"] = tab["category"].replace(cat_dict)

    create_gmt_ensembleprot(tab, outfile, **kwargs)


def parse_geo_series_matrix(series_matrix_file):
    opener = gzip.open if str(series_matrix_file).endswith(".gz") else open

    sample_data = {}

    with opener(series_matrix_file, "rt", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t", quotechar='"')

        for i, row in enumerate(reader):
            if not row:
                continue

            if row[0] == "!series_matrix_table_begin":
                break

            if row[0].startswith("!Sample_"):
                field = row[0].replace("!Sample_", "")

                # Data can have multiple fields with same name (e.g. Sample_characteristics)
                if field in sample_data:
                    sample_data[f"{field}_{i}"] = row[1:]
                else:
                    sample_data[field] = row[1:]
    return pd.DataFrame(sample_data)
