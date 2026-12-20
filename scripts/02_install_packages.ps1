$ErrorActionPreference = "Stop"

$Rscript = (Get-Command Rscript -ErrorAction Stop).Source
& $Rscript "scripts/install_packages.R"
if ($LASTEXITCODE -ne 0) {
    throw "R package installation failed (Rscript exit code: $LASTEXITCODE)."
}
