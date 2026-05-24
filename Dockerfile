FROM rocker/shiny-verse:4.5.3
LABEL authors="Alex Lemenze" \
    description="Docker image for MaGIC Differential Expression Tool"

# ── System dependencies ──────────────────────────────────────────────────────
RUN apt-get update && apt-get install -y \
    sudo \
    libhdf5-dev \
    build-essential \
    libcurl4-gnutls-dev \
    libxml2-dev \
    libssl-dev \
    libv8-dev \
    libsodium-dev \
    libglpk40 \
    libpng-dev \
    libjpeg-dev \
    libtiff-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    cmake && \
    apt-get clean && rm -rf /var/lib/apt/lists/*

# ── CRAN packages ────────────────────────────────────────────────────────────
RUN R -e "install.packages(c( \
    'BiocManager', \
    'shiny', \
    'shinyjs', \
    'shinythemes', \
    'shinycssloaders', \
    'shinyWidgets', \
    'DT', \
    'tidyverse', \
    'data.table', \
    'RColorBrewer', \
    'colourpicker', \
    'matrixStats', \
    'ggrepel' \
    ), repos='https://cran.rstudio.com/', dependencies=TRUE)"

# ── Bioconductor packages (must go through BiocManager, after CRAN) ───────────
#    DE engines + ComBat-seq batch correction (sva).
RUN R -e "BiocManager::install(c( \
    'DESeq2', \
    'edgeR', \
    'limma', \
    'sva', \
    'BiocGenerics', \
    'S4Vectors', \
    'IRanges' \
    ), ask=FALSE, update=FALSE)"

# ── Copy application files ───────────────────────────────────────────────────
COPY ./app /srv/shiny-server/
COPY shiny-customized.config /etc/shiny-server/shiny-server.conf

# ── Permissions ──────────────────────────────────────────────────────────────
RUN chown -R shiny:shiny /srv/shiny-server

EXPOSE 8080
USER shiny
CMD ["/usr/bin/shiny-server"]
