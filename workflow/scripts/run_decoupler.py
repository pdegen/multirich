# scripts/run_decoupler.py

import os
import sys
import numpy as np
import pandas as pd
import decoupler as dc
from typing import Union

from utils import gmt2net


def get_decoupler_results(data, libnet, method, **kwargs) -> pd.DataFrame:

    print(f"Droppping {libnet.duplicated(subset=['source', 'target']).sum()} / {len(libnet)} duplicate targets")
    libnet = libnet.drop_duplicates(subset=['source', 'target'])

    if isinstance(method, str):
        try:
            method = getattr(dc.mt, method)
        except AttributeError:
            raise ValueError(f"Unknown decoupler method: {method!r}") from None
    try:
        scores, padj = method(data=data, net=libnet, **kwargs)
    except np.linalg.LinAlgError as e:
        # TO DO: return empty?
        print("LinAlgError:", e, ". Returning None.")
        return None

    scores = scores.T

    # some methods like AUCell don't return p-value
    if padj is not None:
        padj = padj.T
        df = pd.concat([scores, padj], axis=1)
        df.columns = ["score", "p.adj"]
    else:
        df = pd.concat([scores], axis=1)
    return df


def main() -> None:
    dea_res = pd.read_csv(input_file, index_col=0)
    dea_res.index = dea_res["SYMBOL"]
    mat = pd.DataFrame(dea_res[metric])
    print(f"Dropping {mat.index.duplicated().sum()} duplicate rows")
    mat = mat.loc[~mat.index.duplicated()].T
    libnet = gmt2net(gmtfile)
    res = get_decoupler_results(mat, libnet, method)
    res.index.name = "ID"
    res.to_csv(outfile)


if __name__ == "__main__":
    input_file = sys.argv[1]
    method = sys.argv[2]
    metric = sys.argv[3]
    gmtfile = sys.argv[4]
    outfile = sys.argv[5]

    main()
