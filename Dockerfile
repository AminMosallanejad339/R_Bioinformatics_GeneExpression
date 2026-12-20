FROM rocker/r-ver:4.6.2

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libfreetype6-dev libpng-dev libtiff-dev libjpeg-dev \
    libharfbuzz-dev libfribidi-dev libgit2-dev \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /project
COPY . /project

RUN Rscript scripts/install_packages.R

EXPOSE 3838

CMD ["R", "-e", "shiny::runApp('app.R', host = '0.0.0.0', port = 3838)"]
