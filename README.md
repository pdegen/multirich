# Large-scale assessment of the robustness of enrichment analysis pipelines

This is a **preliminary repository**, made available for stage 1 review of our manuscript "Large-scale assessment of the robustness of enrichment analysis pipelines". License and DOI will be added for the Stage 2 manuscript.

To cite our work, use the following BibTeX reference:

```BibTeX
@article{Degen2027,
  year = {2027},
  author = {Peter Methys Degen and Liana Hayrapetyan and Matúš Medo},
  title = {Large-scale assessment of the robustness of enrichment analysis pipelines},
  journal = {TBA},
  doi = {TBA}
}
```

## Setting up the environment

Please make sure you have [Docker](https://www.docker.com/) installed and use the provided Dockerfile to build the environment. From the project directory, run:

```{bash}
docker build -t multirich .
```

In VS Code, hit F1 and search for "Reopen in Container".

## Running multiverse enrichment analysis

The notebook `workflow/run_workflow.ipynb` is used to define parameters and create the configuration file for Snakemake.

## Input

- **Gene set library:** Can be obtained from [Enrichr](https://maayanlab.cloud/Enrichr/#libraries) or [STRING](https://string-db.org/cgi/download). Should be in `.gmt` format: tab-separated, first column ID, second column optional description, genes starting from third column. Should be stored in `resources/Ontologies` folder.
- **Gene counts file:** Raw counts as a csv or tsv file, ready to be processed with DESeq2. Should be stored in `resources` folder.

## Output

Results will be stored in `results/{project_name}`, including the following files:

- `deseq2.csv`: Table with differential expression results and ranking metrics.
- `deseq2.dispersions.csv`: Table with dispersion estimates from DESeq2.
- `report_YYYY-MM-DD-HH-MM-SS.html`: Snakemake html report.
- `workflow_bench_YYY-MM-DD-HH-MM-SS.txt`: Benchmark file for entire workflow.
- `syn.{method}.{ranking}.{library}.{project_name}.csv`: Results from individual enrichment pipelines.

And the following folders:

- `combined`: Folder with files combining results from all enrichment pipelines.
- `figures`: Folder with figures generated form workflow.
- `benchmarks`: Folder with benchmark files from individual enrichment pipelines.
- `log`: Folder with log files from individual enrichment pipelines.

## More figures

Figures summarizing results from multiple datasets can be created using `workflow/explore_results.ipynb`.

The power curve shown in the Appendix of the Stage 1 manuscript was generated using `ǹotebooks/power.ipynb`