FROM rocker/r-ver:4.6.2

WORKDIR /project
COPY . /project

RUN Rscript scripts/install_packages.R

EXPOSE 3838

CMD ["R", "-e", "shiny::runApp('app.R', host = '0.0.0.0', port = 3838)"]
