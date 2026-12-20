param([string]$Repo = "R_Bioinformatics_GeneExpression")
git init
git add .
git commit -m "Initial commit: 24-stage R gene expression pipeline (DESeq2 + Docker + Snakemake)"
git branch -M main
$url = "https://github.com/AminMosallanejad339/$Repo.git"
git remote remove origin 2>$null
git remote add origin $url
git push -u origin main