param(
    [string]$CommitMessage = "Update project files"
)

$ErrorActionPreference = "Stop"

$inside = git rev-parse --is-inside-work-tree 2>$null
if ($LASTEXITCODE -ne 0 -or $inside -ne "true") {
    throw "This directory is not an initialized Git repository. Run this script from the repository root."
}

$origin = git remote get-url origin
if ($LASTEXITCODE -ne 0 -or -not $origin) {
    throw "No Git remote named 'origin' is configured. Configure it explicitly before pushing."
}

$branch = git branch --show-current
if ($LASTEXITCODE -ne 0 -or -not $branch) {
    throw "Could not determine the current Git branch."
}

git add -A
if ($LASTEXITCODE -ne 0) {
    throw "git add failed."
}

git diff --cached --quiet
$diffExit = $LASTEXITCODE
if ($diffExit -eq 0) {
    Write-Host "No staged changes; nothing to commit."
    exit 0
}
if ($diffExit -ne 1) {
    throw "Could not inspect staged changes."
}

git commit -m $CommitMessage
if ($LASTEXITCODE -ne 0) {
    throw "git commit failed."
}

git push -u origin $branch
if ($LASTEXITCODE -ne 0) {
    throw "git push failed. The local commit is preserved; inspect the remote before retrying."
}
