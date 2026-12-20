$ErrorActionPreference = "Stop"

$Rscript = (Get-Command Rscript -ErrorAction Stop).Source
& $Rscript -e "shiny::runApp('.', launch.browser = TRUE)"
if ($LASTEXITCODE -ne 0) {
    throw "Shiny application exited with an error (Rscript exit code: $LASTEXITCODE)."
}
