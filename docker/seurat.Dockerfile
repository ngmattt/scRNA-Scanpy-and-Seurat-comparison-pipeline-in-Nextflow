FROM rocker/r-ver:4.3.3

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libfribidi-dev \
    libgit2-dev \
    libharfbuzz-dev \
    libjpeg-dev \
    libpng-dev \
    libuv1-dev \
    procps \
    libssl-dev \
    libtiff5-dev \
    libxml2-dev \
    make \
    g++ \
    gfortran \
    && rm -rf /var/lib/apt/lists/*

RUN R -e "install.packages(c('Seurat','optparse','jsonlite','ggplot2'), repos='https://cloud.r-project.org', Ncpus=2); library(Seurat); library(optparse); library(jsonlite); library(ggplot2)"

WORKDIR /workspace
