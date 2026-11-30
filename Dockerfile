FROM bioconductor/bioconductor_docker:RELEASE_3_23

ENV DEBIAN_FRONTEND=noninteractive
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1

# Basic workflow utilities + Python
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 \
    git \
    curl \
    time \
    libzmq3-dev \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

# Install uv
COPY --from=ghcr.io/astral-sh/uv:0.13.5 /uv /uvx /bin/

# Create isolated Python environment
RUN uv venv /opt/venv

ENV VIRTUAL_ENV=/opt/venv
ENV PATH="/opt/venv/bin:${PATH}"

# Install Python dependencies
COPY requirements.txt /tmp/requirements.txt
RUN uv pip install --no-cache-dir -r /tmp/requirements.txt

# Optional sanity check
RUN python --version \
    && uv --version \
    && snakemake --version

# Install required R packages
RUN R -q -e 'BiocManager::install(c( \
    "DESeq2", \
    "edgeR", \
    "AnnotationDbi", \
    "org.Hs.eg.db", \
    "org.Mm.eg.db", \
    "clusterProfiler", \
    "piano", \
    "recount3", \
    "apeglm", \
    "GoSemSim" \
    ), ask = FALSE, update = FALSE)' && \
    R -e "install.packages('pak')" && \
    R -e "pak::pak(c('IRkernel', 'optparse', 'ordinal', 'irr', 'car', 'tmod', 'pwr'))" && \
    R -e "IRkernel::installspec(user = FALSE)"

# Verify R packages are available
RUN R -q -e 'stopifnot(all(vapply( \
    c("DESeq2", "AnnotationDbi", "org.Hs.eg.db", \
    "org.Mm.eg.db", "clusterProfiler", "recount3", "IRkernel", \
    "tmod", "car"), \
    requireNamespace, logical(1), quietly = TRUE)))' \
    && R --version

WORKDIR /work

# Save exact package versions
RUN R -q -e '
    cat("=== R Session Info ===\n");
    print(sessionInfo());
    cat("\n=== Installed Packages ===\n");
    print(installed.packages()[, c("Package", "Version")])
    ' > R-session-info.txt && \
    uv pip freeze > requirements.txt

CMD ["bash"]


