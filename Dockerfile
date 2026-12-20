FROM rocker/r-ver:4.6.2

RUN R -e "install.packages(c('ggplot2','dplyr','tidyr','shiny','htmltools','scales','BiocManager'))" \
 && R -e "BiocManager::install(c('DESeq2','GEOquery'), ask = FALSE, update = FALSE)"

WORKDIR /project
COPY . /project

CMD ["Rscript", "run_pipeline.R"]