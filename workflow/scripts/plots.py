import os
import sys
import warnings
import argparse
import yaml
import pickle
from typing import Dict, List

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib_venn import venn2, venn3
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.axes_grid1.axes_divider import make_axes_locatable
import seaborn as sns

from upsetplot import from_memberships
from upsetplot import UpSet

sys.path.append(os.path.join(os.path.dirname(__file__), ".."))
from scripts.explore_results import get_sig_dict
from scripts.metrics import experiment_wise_robustness, polarization_norm_std


def glasbey_palette():
    # palette = glasbey.extend_palette("tab10", palette_size=20)
    palette = [
        '#1f77b4',
        '#ff7f0e',
        '#2ca02c',
        '#d62728',
        '#9467bd',
        '#8c564b',
        '#e377c2',
        '#7f7f7f',
        '#bcbd22',
        '#17becf',
        '#9a96ff',
        '#d7aa9e',
        '#6d6d24',
        '#b20096',
        '#61ce9e',
        '#00795d',
        '#6545ff',
        '#4dd728',
        '#ce7165',
        '#1ca6ff',
        '#db39ff',
        '#ae96ba',
        '#b25d00',
        '#ae924d',
        '#a6bac6',
    ]
    return sns.color_palette(palette, len(palette))


def npg_palette():
    palette = [
        "#E64B35FF",
        "#4DBBD5FF",
        "#00A087FF",
        "#3C5488FF",
        "#F39B7FFF",
        "#8491B4FF",
        "#91D1C2FF",
        "#DC0000FF",
        "#7E6148FF",
        "#B09C85FF",
    ]
    palette += palette
    return sns.color_palette(palette, len(palette))


def observable10_palette():
    palette = [
        "#4269D0",
        "#EFB118",
        "#FF725C",
        "#6CC5B0",
        "#3CA951",
        "#FF8AB7",
        "#A463F2",
        "#97BBF5",
        "#9C6B4E",
        "#9498A0",
    ]
    return sns.color_palette(palette, len(palette))


def srt_palette():
    palette = ['#00BFC4', '#B79F00', '#00BA38', '#F564E3', '#619CFF', '#F8766D']
    return sns.color_palette(palette, len(palette))


def plot_venn(sig_dict, tools, metrics, ax=None, pretty_print=None):
    if not isinstance(tools, list):
        tools = [tools]
    if not isinstance(metrics, list):
        metrics = [metrics]

    n_sets = len(tools) * len(metrics)
    if n_sets not in [2, 3]:
        Warning(f"Venn diagram with {n_sets} sets not supported, picking subset")  # TO DO: venn4
        if len(metrics) > len(tools):
            metrics = metrics[:3]
            tools = [tools[0]]
        else:
            tools = tools[:3]
            metrics = [metrics[0]]
        n_sets = len(tools) * len(metrics)

    # idx = pd.IndexSlice
    # summary_df.loc[:, idx[tools, metrics, "p.adj"]]

    tool_is_top_level = len(tools) < len(metrics)

    sets, labels = [], []
    for tool in tools:
        for metric in metrics:
            s = sig_dict[tool][metric]
            sets.append(s)
            labels.append(metric if tool_is_top_level else tool)
            if pretty_print:  # pretty print labels
                if labels[-1] in pretty_print:
                    labels[-1] = pretty_print[labels[-1]]

    if not ax:
        fig, ax = plt.subplots(1, 1, figsize=(4, 4))

    sets, labels = tuple(sets), tuple(labels)
    with warnings.catch_warnings(action="ignore"):
        try:
            if len(sets) == 2:
                venn2(sets, set_labels=labels, ax=ax)
            elif len(sets) == 3:
                venn3(sets, set_labels=labels, ax=ax)
        except:  # VennRegionException
            print("Venn plotting failed")
            venn2((set(), set()), set_labels=("Failed", "Venn"), ax=ax)

    plt.title(tool if tool_is_top_level else metric)

    if not ax:
        return fig


def plot_nterms_bars(summary_dict, lib, ax, qval=0.05, pretty_print=None, title=None, print_label=False, **kwargs):
    summary_df = summary_dict[lib]["summary_df"]
    qv = summary_df.drop(["Combined", "nan"], axis=1, level=0)
    qv = qv.xs("p.adj", level=2, axis=1)
    qv = qv.replace(np.nan, 1)
    qv = qv < qval

    qqv = qv.sum().reset_index()
    if pretty_print:
        qqv.replace({"Tool": pretty_print, "Metric": pretty_print}, inplace=True)
    # qqv.index = qqv["Tool"] + "\n" + qqv["Metric"] if len(qqv.index) < 10 else qqv["Tool"] + " " + qqv["Metric"]
    qqv.index = qqv["Tool"] + " " + qqv["Metric"]
    qqv = qqv.drop(["Tool", "Metric"], axis=1)
    qqv = qqv.sort_values(by=qqv.columns[0], ascending=False)

    qqv["hue"] = qqv.index

    b = sns.barplot(data=qqv, x=qqv.index, y=qqv.iloc[:, 0], ax=ax, alpha=1, hue="hue", **kwargs)

    if print_label:
        for c in b.containers:
            if len(b.containers) <= 15:
                labels = [f"{v:.0f}" if v < 100 else "" for v in c.datavalues]
            else:
                labels = [f"{v:.0f}" if v < 10 else "" for v in c.datavalues]
            b.bar_label(c, labels=labels)

    rotation = 60 if len(qqv.index) < 10 else 90
    ax.set_xticks(ax.get_xticks(), ax.get_xticklabels(), rotation=rotation, ha="right" if rotation == 60 else "center")
    title = lib if not title else title
    ax.set(title=title, ylabel="Terms", xlabel=None)


def plot_robustness_hist(
    summary_dict: Dict,
    lib: str,
    max_robustness: int,
    color=None,
    mark_robustness_thresh=0,
    ax=None,
    title="",
    print_scores=True,
    print_labels=False,
):

    sns.set_theme(font_scale=1.2)
    if color is None:
        color = glasbey_palette()[0]

    if ax is None:
        with sns.axes_style("ticks"):
            _, ax = plt.subplots(1, 1, figsize=(5, 5))
            sns.despine()

    robustness_df = summary_dict[lib]["robustness_df"]
    h = sns.histplot(robustness_df["Robustness"], bins=max_robustness, discrete=True, ax=ax, alpha=1, color=color)
    # h.bar_label(h.containers[0])
    if print_labels:
        if len(h.containers[0].datavalues) <= 15:
            labels = [f"{v:.0f}" if v < 100 else "" for v in h.containers[0].datavalues]
        else:
            labels = [f"{v:.0f}" if v < 10 else "" for v in h.containers[0].datavalues]
        h.bar_label(h.containers[0], labels=labels)

    ax.set(title=title, xlabel="Pipelines", ylabel="Terms")
    ax.set_xticks(range(1, max_robustness + 1))
    if max_robustness > 15:
        ax.set_xticklabels(
            [1]
            + [i if i % 5 == 0 and i < max_robustness - 4 else "" for i in range(2, max_robustness)]
            + [max_robustness]
        )
    ax.set_xlim(0.25, max_robustness + 0.75)
    if mark_robustness_thresh > 0:
        ax.axvline(mark_robustness_thresh + 0.5, ls="--", color="red")

    ax.yaxis.set_major_locator(MaxNLocator(nbins=7, integer=True))
    if print_scores:
        robs, _ = np.histogram(robustness_df["Robustness"], bins=max_robustness, range=(1, max_robustness + 1))
        ax.annotate(
            f"Robustness: {experiment_wise_robustness(robs):.2f}\nPolarization: {polarization_norm_std(robs):.2f}",
            xy=(0.5, 0.95),
            xycoords='axes fraction',
            ha='center',
            va='top',
            bbox=dict(boxstyle='round,pad=0.5', fc='white', ec='gray', lw=1, alpha=1),
            fontsize=10,
            fontfamily='sans-serif',
        )
        return ax


def make_bar_plots(
    summary_dict: Dict,
    figpath: str | None,
    project_name: str,
    libraries: Dict,
    pretty_print: Dict,
    qval: float = 0.05,
    palette=None,
    max_robustness: int = 0,
    ext: str = "pdf",
    suptitle: str = None,
    mark_robustness_thresh: int = 0,
    print_scores: bool = True,
    hue_order: list[str] = None,
    print_labels: bool = False,
):
    sns.set_theme(font_scale=1.2)
    if palette is None:
        palette = glasbey_palette()

    nlib = len(libraries.keys())

    with sns.axes_style("ticks"):
        fig, axes = plt.subplots(2, nlib, figsize=(nlib * 5, 10))
        sns.despine()
    axes = axes.flatten()

    # Robustness
    # TO DO: use functions defined above
    for ax, lib in zip(axes[:nlib], libraries.keys(), strict=False):
        robustness_df = summary_dict[lib]["robustness_df"]
        if len(robustness_df) < 1:
            print(f"No terms found for {lib}")
            continue
        h = sns.histplot(
            robustness_df["Robustness"],
            bins=robustness_df["Robustness"].max() - robustness_df["Robustness"].min() + 1,
            discrete=True,
            ax=ax,
            alpha=1,
            color=npg_palette()[3],
        )
        # h.bar_label(h.containers[0])
        if print_labels:
            if len(h.containers[0].datavalues) <= 15:
                labels = [f"{v:.0f}" if v < 100 else "" for v in h.containers[0].datavalues]
            else:
                labels = [f"{v:.0f}" if v < 10 else "" for v in h.containers[0].datavalues]
            h.bar_label(h.containers[0], labels=labels)
        ax.set(title=lib, xlabel="Robustness", ylabel="Terms")
        xmax = max_robustness if max_robustness else robustness_df["Robustness"].max()
        ax.set_xticks(range(1, xmax + 1))
        if xmax > 15:
            ax.set_xticklabels([1] + [i if i % 5 == 0 and i < xmax - 4 else "" for i in range(2, xmax)] + [xmax])
        ax.set_xlim(0.25, xmax + 0.75)
        if mark_robustness_thresh > 0:
            ax.axvline(mark_robustness_thresh + 0.5, ls="--", color="red")
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        # ax.grid(axis="x")
        if print_scores:
            robs, _ = np.histogram(robustness_df["Robustness"], bins=max_robustness, range=(1, max_robustness + 1))
            ax.annotate(
                f"Robustness: {experiment_wise_robustness(robs):.2f}\nPolarization: {polarization_norm_std(robs):.2f}",
                xy=(0.5, 0.95),
                xycoords='axes fraction',
                ha='center',
                va='top',
                bbox=dict(boxstyle='round,pad=0.5', fc='white', ec='gray', lw=1, alpha=1),
                fontsize=10,
                fontfamily='sans-serif',
            )

    # Number of terms

    for ax, lib in zip(axes[nlib:], libraries.keys(), strict=False):
        summary_df = summary_dict[lib]["summary_df"]
        qv = summary_df.drop(["Combined", "nan"], axis=1, level=0)
        qv = qv.xs("p.adj", level=2, axis=1)
        qv = qv.replace(np.nan, 1)
        qv = qv < qval

        qqv = qv.sum().reset_index()
        if pretty_print:
            qqv.replace({"Tool": pretty_print, "Metric": pretty_print}, inplace=True)
        qqv.index = qqv["Tool"] + "\n" + qqv["Metric"] if len(qqv.index) < 10 else qqv["Tool"] + " " + qqv["Metric"]
        qqv = qqv.drop(["Tool", "Metric"], axis=1)
        qqv = qqv.sort_values(by=qqv.columns[0], ascending=False)

        if ax == axes[nlib] and not hue_order:
            hue_order = {idx: palette[i % len(palette)] for i, idx in enumerate(qqv.index)} if palette else {}

        qqv["hue"] = qqv.index
        b = sns.barplot(
            data=qqv, x=qqv.index, y=qqv.iloc[:, 0], ax=ax, alpha=1, hue="hue", palette=palette, hue_order=hue_order
        )
        for c in b.containers:
            if len(b.containers) <= 15:
                labels = [f"{v:.0f}" if v < 100 else "" for v in c.datavalues]
            else:
                labels = [f"{v:.0f}" if v < 10 else "" for v in c.datavalues]
            b.bar_label(c, labels=labels)

        rotation = 60 if len(qqv.index) < 10 else 90
        ax.set_xticks(ax.get_xticks(), ax.get_xticklabels(), rotation=rotation, ha="center")
        ax.set(title=lib, ylabel="Terms", xlabel=None)

        # apply offset transform to all x ticklabels.
        if rotation == 60:
            offset = matplotlib.transforms.ScaledTranslation(12 / 72.0, 3 / 72.0, fig.dpi_scale_trans)
            for label in ax.xaxis.get_majorticklabels():
                label.set_transform(label.get_transform() + offset)
    for i in range(len(axes)):
        axes[i].annotate(
            chr(ord("A") + i),
            xy=(-0.08, 1.04),
            xycoords="axes fraction",
            weight="bold",
            va="center",
            ha="center",
            fontsize=18,
        )

    if suptitle:
        fig.suptitle(suptitle)
    fig.tight_layout()
    if figpath:
        fig.savefig(os.path.join(figpath, f"bars.{project_name}.{ext}"))


def make_venn_plots(
    summary_dict,
    figpath: str,
    project_name: str,
    libraries: Dict,
    metrics: List,
    tools_dict: Dict[str, str],
    pretty_print: Dict | None,
    qval=0.05,
    ext: str = "pdf",
):
    if pretty_print is None:
        pretty_print = {}
    tools = list(tools_dict.keys())
    ranked_tools = [t for t in tools if tools_dict[t]["is_ranked"]]

    if len(tools) == 1:
        save_empty(f"{figpath}/venn.methodcomp.{project_name}.{ext}", "")
    else:
        fig, ax = plt.subplots(
            len(libraries), len(metrics), figsize=(len(metrics) * 4, len(libraries.keys()) * 4), squeeze=False
        )

        for i, lib in enumerate(libraries.keys()):
            summary_df = summary_dict[lib]["summary_df"]
            sig_dict = get_sig_dict(summary_df, tools_dict, metrics, qval=qval)
            for j, metric in enumerate(metrics):
                plot_venn(sig_dict, ranked_tools, metric, ax[i][j], pretty_print)
                ax[i][j].set_title(f"{pretty_print[metric] if pretty_print else metric} ({lib})", fontweight="bold")

        fig.tight_layout()
        fig.savefig(os.path.join(figpath, f"venn.methodcomp.{project_name}.{ext}"))

    if len(metrics) == 1:
        save_empty(f"{figpath}/venn.metriccomp.{project_name}.{ext}", "")
    else:
        fig, ax = plt.subplots(
            len(libraries), len(ranked_tools), figsize=(len(ranked_tools) * 4, len(libraries.keys()) * 4), squeeze=False
        )

        for i, lib in enumerate(libraries.keys()):
            summary_df = summary_dict[lib]["summary_df"]
            sig_dict = get_sig_dict(summary_df, tools_dict, metrics, qval=0.05)
            for j, tool in enumerate(ranked_tools):
                plot_venn(sig_dict, tool, metrics, ax[i][j], pretty_print)
                ax[i][j].set_title(f"{pretty_print[tool] if pretty_print else tool} ({lib})", fontweight="bold")

        fig.tight_layout()
        fig.savefig(os.path.join(figpath, f"venn.metriccomp.{project_name}.{ext}"))


def make_upset_plots(
    summary_dict: Dict, libraries: Dict, figpath: str, project_name: str, pretty_print: Dict, ext: str = "pdf"
):
    for lib in libraries.keys():
        outfile = f"{figpath}/upset.{lib}.{project_name}.{ext}"
        robustness_df = summary_dict[lib]["robustness_df"]
        if len(robustness_df) < 1:
            print(f"No terms found for {lib}")
            save_empty(outfile, lib)
            continue
        memberships = robustness_df["Configurations"]
        memberships_list = [categories.split("; ") for categories in memberships.values]
        upset_ready = from_memberships(memberships_list)
        upset_ready.index.names = [
            " ".join([pretty_print[i] if pretty_print else i for i in u.split(".")]) for u in upset_ready.index.names
        ]  # pretty print

        pd.options.mode.copy_on_write = False
        print(upset_ready.head())
        try:
            UpSet(upset_ready, subset_size="count", sort_by="cardinality", show_counts="{:,}").plot()
        except AttributeError:
            save_empty(outfile, lib)
        pd.options.mode.copy_on_write = True
        plt.savefig(outfile)


def lollipop_plots(
    df,
    lib,
    figpath,
    project_name,
    max_robustness=0,
    ext="pdf",
    title=None,
    suffix="",
    x_val="SignedRobustness",
    hue_subontology=False,
    xlims=None,
    plot_vline=False,
):
    outfile = f"{figpath}/lollipop{'.' + suffix if suffix != '' else ''}.{lib}.{project_name}.{ext}"
    if len(df) < 1:
        save_empty(outfile, lib)
        return

    df["logFDR"] = -np.log10(df["Combined FDR"])

    if x_val == "SignedRobustness":
        df["SignedRobustness"] = df["Robustness"] * df["Direction"].apply(
            lambda x: 1 if x == "Up" else 0 if x == "Both" else -1
        )
        hue = "logFDR"
    elif x_val == "NegSignedlogFDR":
        df["NegSignedlogFDR"] = df["logFDR"] * df["Direction"].apply(
            lambda x: 1 if x == "Up" else 0 if x == "Both" else -1
        )
        max_robustness = df["NegSignedlogFDR"].abs().max()
        if "Genes" in df:
            df["n_genes"] = df["Genes"].str.split(";").apply(lambda x: len(x))
            hue = "n_genes"
        else:
            hue = "Robustness"
    else:
        raise Exception(f"Unknown x_val: {x_val}")

    if "ONTOLOGY" not in df:
        hue_subontology = False

    if hue_subontology:
        hue = "ONTOLOGY"

    ordered_df = df.sort_values(by=x_val)

    my_range = range(1, len(df.index) + 1)
    max_label_length = max(len(label) for label in ordered_df["Description"])

    with sns.axes_style("ticks"):
        fig_width = 4 + max_label_length * 0.08
        fig_height = max(3.6, len(df) // 3)
        fig, ax = plt.subplots(1, 1, figsize=(fig_width, fig_height))

    # hue subontology
    # pal = npg_palette()
    # palette = {"BP": pal[0], "CC": pal[1], "MF": pal[2]}
    pal = srt_palette()
    palette = {"BP": pal[0], "CC": pal[3], "MF": pal[2]}

    markers = {"BP": "o", "CC": "D", "MF": "s"}

    ax.hlines(y=my_range, xmin=0, xmax=ordered_df[x_val], zorder=98, color="grey")
    sns.scatterplot(
        data=ordered_df,
        x=x_val,
        y=range(1, 1 + len(ordered_df)),
        hue=hue,
        ax=ax,
        zorder=99,
        s=100,
        palette=palette if hue_subontology else None,
        style=hue if hue_subontology else None,
        markers=markers if hue_subontology else None,
    )

    ax.set_yticks(my_range, ordered_df["Description"])

    ax.set(title=f"Top {lib} terms {project_name}" if title is None else title)

    if hue_subontology:
        ax.legend(facecolor="white", bbox_to_anchor=(1.01, 1), loc="upper left")

    else:
        # COLOR BAR
        cmap = sns.cubehelix_palette(as_cmap=True)
        norm = plt.Normalize(ordered_df[hue].min(), ordered_df[hue].max())
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])

        divider = make_axes_locatable(ax)
        cax = divider.append_axes("right", size="5%", pad=0.05)

        # Remove the legend and add a colorbar
        ax.get_legend().remove()
        fig.colorbar(sm, cax=cax)
        # clb.ax.set_title('This is a title')
        fig.axes[1].set(title=hue, xlabel="", ylabel="")

    # some extra spacing top and bottom
    ax.set_ylim(my_range[0] - 1, my_range[-1] + 1)

    if max_robustness:
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        # ax.set_xticks(range(-max_robustness, max_robustness+1))

    if max_robustness > 0 or plot_vline:
        low, high = ax.get_xlim()
        if ordered_df[x_val].max() > 0:
            high = max_robustness + 0.5
        if ordered_df[x_val].min() < 0:
            low = -max_robustness - 0.5
        ax.set_xlim(low, high)
        if (low == -max_robustness - 0.5 and high == max_robustness + 0.5) or plot_vline:
            ax.axvline(0, ls="--", color="grey")

    if xlims is not None:
        ax.set_xlim(xlims)

    fig.tight_layout()
    fig.savefig(outfile)


def make_lollipop_plots(
    summary_dict: Dict,
    libraries: Dict,
    figpath: str,
    project_name: str,
    top_terms: int = 30,
    qval: float = 0.05,
    robustness_cutoff: int = 1,
    ext: str = "pdf",
    split_by_subontology=False,
    title: str | None = None,
    **kwargs,
):
    sns.set_theme(font_scale=1)

    for lib in libraries.keys():
        d = summary_dict[lib]["robustness_df"]

        if "ONTOLOGY" not in d:
            split_by_subontology = False

        if split_by_subontology:
            subonts = ["BP", "CC", "MF", "ALL"]
        else:
            subonts = [""]

        for ont in subonts:
            suffix = f"{ont}." if ont != "" else ""

            do = d[d["ONTOLOGY"] == ont] if ont not in ["", "ALL"] else d

            if len(do) < 1:
                print(f"No terms found for {lib}{suffix}")
                save_empty(f"{figpath}/lollipop.{suffix}{lib}.{project_name}.{ext}", lib)
                continue

            dd = do[(do["Robustness"] > robustness_cutoff) & (do["Combined FDR"] < qval)]
            if len(dd) < 1:
                print(f"No terms found for {lib}{suffix}")
                save_empty(f"{figpath}/lollipop.{suffix}{lib}.{project_name}.{ext}", lib)
                continue

            title = f"Top {lib}\n{project_name}\nRobustness>{robustness_cutoff}" if title is None else title
            lollipop_plots(
                dd.iloc[:top_terms], lib, figpath, project_name, ext=ext, title=title, suffix=f"{suffix}", **kwargs
            )

            # subset plots to enrichr terms
            if "Enrichr" in dd:
                if title is None:
                    title = f"Top {lib}\nEnrichr filtered\n" f"{project_name}\nRobustness>{robustness_cutoff}"
                dd = dd[dd["Enrichr"]]
                if len(dd) >= 1:
                    lollipop_plots(
                        dd.iloc[:top_terms],
                        lib,
                        figpath,
                        project_name,
                        ext=ext,
                        title=title,
                        suffix=f"{suffix}enrichr",
                        **kwargs,
                    )

            # subset plots to goesmsim fitlered terms
            if "Top_GO_Cluster" in dd:
                title = f"Top {lib}\nGOSemSim filtered\n{project_name}\nRobustness>{robustness_cutoff}"
                dd = dd[dd["Top_GO_Cluster"]]
                if len(dd) > 1:
                    lollipop_plots(
                        dd.iloc[:top_terms],
                        lib,
                        figpath,
                        project_name,
                        ext=ext,
                        title=title,
                        suffix=f"{suffix}gosemsim",
                        **kwargs,
                    )


# Save dummy figs to prevent SnakeMake jobs from failing when no terms are found
def save_empty(outfile, lib=""):
    fig, ax = plt.subplots(1, 1)
    if lib != "":
        ax.set_title(f"No terms found for {lib}")
    else:
        ax.set_title("No plot generated")
    fig.savefig(outfile)


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Make figures.")
    parser.add_argument("savepath", type=str, help="Path to save the figures.")
    args = parser.parse_args()
    savepath = args.savepath

    config_file_path = os.path.join(savepath, "config.yaml")
    with open(config_file_path, "r") as stream:
        config = yaml.safe_load(stream)

    libraries = config.get("libraries", dict())
    tools_dict = config.get("tools_dict", {})
    tools = list(tools_dict.keys())
    metrics = config.get("metrics", [])
    pretty_print = config.get("pretty_print", {})
    project_name = config.get("project_name")
    qval = config.get("qval")
    max_robustness = len(metrics) * len([t for t in tools if tools_dict[t]["is_ranked"]]) + len(
        [t for t in tools if not tools_dict[t]["is_ranked"]]
    )
    robustness_cutoff = config.get("robustness_cutoff_lollipop")
    x_val = config.get("x_val_lollipop")
    figpath = os.path.join(savepath, "figures")

    fig_formats = config.get("fig_formats", [])
    if isinstance(fig_formats, str):
        fig_formats = [fig_formats]

    summary_dict_file = os.path.join(savepath, "combined", f"syn.summary_dict.{project_name}.txt")

    with open(summary_dict_file, "rb") as f:
        summary_dict = pickle.load(f)

    for ext in fig_formats:
        make_bar_plots(
            summary_dict,
            figpath,
            project_name,
            libraries,
            pretty_print,
            qval=qval,
            max_robustness=max_robustness,
            ext=ext,
        )
        make_venn_plots(
            summary_dict, figpath, project_name, libraries, metrics, tools_dict, pretty_print, qval=qval, ext=ext
        )
        # make_upset_plots(summary_dict, libraries, figpath, project_name, pretty_print, ext=ext)
        make_lollipop_plots(
            summary_dict,
            libraries,
            figpath,
            project_name,
            top_terms=30,
            qval=qval,
            robustness_cutoff=robustness_cutoff,
            max_robustness=max_robustness,
            ext=ext,
            x_val=x_val,
        )
