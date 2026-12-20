$ErrorActionPreference = "Stop"

docker build -t bioinfo-pipeline .
if ($LASTEXITCODE -ne 0) {
    throw "Docker image build failed (exit code: $LASTEXITCODE)."
}

docker run --rm -p 3838:3838 bioinfo-pipeline
if ($LASTEXITCODE -ne 0) {
    throw "Docker container exited with an error (exit code: $LASTEXITCODE)."
}
