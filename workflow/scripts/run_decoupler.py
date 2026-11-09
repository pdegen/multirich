# scripts/run_decoupler.py

import os
import sys
import yaml
import numpy as np
import pandas as pd
import decoupler as dc
from typing import Union
from pathlib import Path

from utils import gmt2net


def get_decoupler_results(data, libnet, method, **kwargs) -> pd.DataFrame:

    print(f"Droppping {libnet.duplicated(subset=['source', 'target']).sum()} / {len(libnet)} duplicate targets")
    libnet = libnet.drop_duplicates(subset=['source', 'target'])

    # TO DO: pass as parameter
    hard_coded_args = dict()
    if method == "ora":
        hard_coded_args = {
            "n_up": int(len(data.columns) * 0.025),
            "n_bm": int(len(data.columns) * 0.025),
            # use default feature-specific n_bg
        }
        print(hard_coded_args)

    if isinstance(method, str):
        try:
            method = getattr(dc.mt, method)
        except AttributeError:
            raise ValueError(f"Unknown decoupler method: {method!r}") from None
    try:
        print("Running decoupler with kwargs:", kwargs)
        scores, padj = method(data=data, net=libnet, **kwargs, **hard_coded_args)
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

    savepath = Path(outfile).parent

    config_file_path = os.path.join(savepath, "config.yaml")
    with open(config_file_path, "r") as stream:
        config = yaml.safe_load(stream)

    tools_dict = config.get("tools_dict", dict())
    method_kwargs = tools_dict["dc_" + method]
    del tools_dict["dc_" + method]["is_ranked"]

    dea_res = pd.read_csv(input_file, index_col=0)
    dea_res.index = dea_res["SYMBOL"]
    mat = pd.DataFrame(dea_res[metric])
    print(f"Dropping {mat.index.duplicated().sum()} duplicate rows")
    mat = mat.loc[~mat.index.duplicated()].T

    libnet = gmt2net(gmtfile)

    res = get_decoupler_results(mat, libnet, method, **method_kwargs)
    res.index.name = "ID"
    res.to_csv(outfile)


if __name__ == "__main__":
    input_file = sys.argv[1]
    method = sys.argv[2]
    metric = sys.argv[3]
    gmtfile = sys.argv[4]
    outfile = sys.argv[5]

    main()
