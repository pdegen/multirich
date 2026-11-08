import pandas as pd
from collections import defaultdict
from typing import List, Dict, Set, Any, DefaultDict


def get_sig_dict(
    summary_df: pd.DataFrame, tools_dict: Dict[str, str], metrics: List[str], qval: float, verbose: bool = False
) -> Dict[Any, Any]:

    sig_dict: Dict = {t: {m: set() for m in metrics} for t in tools_dict}

    summary_df.index = summary_df.index.astype(str)
    summary_df["nan", "nan", "Description"] = summary_df["nan", "nan", "Description"].astype(str)

    for tool in tools_dict.keys():
        for metric in metrics:
            if (tools_dict[tool] == "unranked" and metric != "none") or (
                (tools_dict[tool] != "unranked" and metric == "none")
            ):
                continue
            terms = summary_df[tool, metric, "p.adj"].dropna()  # TO DO: qval p.adj
            direction = summary_df[tool, metric, "Direction"].dropna()

            sig = terms[terms < qval]
            if verbose:
                print(tool, metric, "Terms tested:", len(terms), "Significant:", len(sig))

            sig_dict[tool][metric] = set(
                (
                    sig.index
                    + "_"
                    + direction.loc[sig.index]
                    + " | "
                    + summary_df.loc[sig.index, ("nan", "nan", "Description")]
                )
            )

    return sig_dict


def count_combinations(d) -> int:
    if not isinstance(d, Dict):
        return 1
    return sum(count_combinations(v) for v in d.values())


def create_intersection_robustness_df(nested_dict: Dict[Dict, Set]) -> pd.DataFrame:
    """
    Counts intersection robustness of each element of a nested dict containing sets to be compared.
    Each level of the dict correpsodns to e.g. experimental factor.
    :param nested_dict: Nested dict of factors where the deepest level contains sets
    :returns: pd.DataFrame with index = union of set elements.

    Robustness: The intersection robustness (number of sets a given element appears in)
    RelativeRobustness: Robustness divided by total number of factor combinations
    Factors: String listing all the factors a given element appears in
    """

    intersection_robustness: DefaultDict = defaultdict(int)
    factors_for_element: DefaultDict = defaultdict(list)

    def calculate_robustness_factors(nested_dict, factor_list):
        for factor, sub_dict in nested_dict.items():
            new_factors = [*factor_list, factor]
            if isinstance(sub_dict, set):
                for elem in sub_dict:
                    intersection_robustness[elem] += 1
                    factors_for_element[elem].append(new_factors)
            else:
                calculate_robustness_factors(sub_dict, new_factors)

    calculate_robustness_factors(nested_dict, [])

    # Cleanup
    for f in factors_for_element:
        for i, ll in enumerate(factors_for_element[f]):
            factors_for_element[f][i] = ".".join(ll)
        factors_for_element[f] = "; ".join(factors_for_element[f])

    robustness_df = pd.DataFrame(
        intersection_robustness.values(), index=intersection_robustness.keys(), columns=["Robustness"]
    )
    robustness_df.sort_values(by="Robustness", ascending=False, inplace=True)
    factors_df = pd.DataFrame(
        factors_for_element.values(), index=factors_for_element.keys(), columns=["Configurations"]
    )
    robustness_df = pd.concat([robustness_df, factors_df], axis=1)

    combos = count_combinations(nested_dict)
    robustness_df["RelativeRobustness"] = robustness_df["Robustness"] / combos

    if len(robustness_df) < 1:
        print("No significant terms found!")
        return pd.DataFrame(columns=["Description", "Robustness", "RelativeRobustness", "Configurations"])

    if " | " in robustness_df.index[0]:
        robustness_df["Description"] = robustness_df.index.str.split("|").str[1]
        robustness_df.index = robustness_df.index.str.split("|").str[0]
        return robustness_df[["Description", "Robustness", "RelativeRobustness", "Configurations"]]

    return robustness_df[["Robustness", "RelativeRobustness", "Configurations"]]
