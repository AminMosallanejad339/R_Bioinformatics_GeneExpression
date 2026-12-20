$ErrorActionPreference = "Stop"

$counts = "data/GSE103001/processed/counts.csv"
$metadata = "data/GSE103001/processed/metadata.csv"

if (-not (Test-Path $counts) -or -not (Test-Path $metadata)) {
    throw "GSE103001 inputs are missing. Run .\scripts\01_download_geo.ps1 first."
}

$Rscript = (Get-Command Rscript -ErrorAction Stop).Source
& $Rscript "scripts/run_GSE103001.R"
if ($LASTEXITCODE -ne 0) {
    throw "GSE103001 pipeline failed (Rscript exit code: $LASTEXITCODE)."
}
