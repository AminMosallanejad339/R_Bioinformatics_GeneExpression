param(
    [string]$GseId = "GSE103001"
)

$ErrorActionPreference = "Stop"

if ($GseId -ne "GSE103001") {
    throw "This preparation workflow is dataset-specific and currently supports GSE103001 only."
}

$Rscript = (Get-Command Rscript -ErrorAction Stop).Source
& $Rscript "scripts/prepare_GSE103001.R"
if ($LASTEXITCODE -ne 0) {
    throw "GSE103001 download/preparation failed (Rscript exit code: $LASTEXITCODE)."
}
