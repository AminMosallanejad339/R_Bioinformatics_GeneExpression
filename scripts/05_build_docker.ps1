docker build -t bioinfo-pipeline .
docker run --rm -v "$PWD\outputs:/project/outputs" bioinfo-pipeline