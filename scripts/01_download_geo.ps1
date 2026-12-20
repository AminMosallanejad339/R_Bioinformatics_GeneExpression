param([Parameter(Mandatory=$true)][string]$GseId)
$R = "C:\Program Files\R\R-4.6.2\bin\Rscript.exe"
& $R download_geo.R $GseId