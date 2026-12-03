# ArthOMix Explorer - Dockerfile (local use: app code + bundled data on port 3838)
#
#   cd ArthOMix
#   docker build -t arthomix .
#   docker run --rm -p 3838:3838 arthomix
#
# R 4.4.2, the system libraries, every R/Bioconductor package in renv.lock and mofapy2
# come from the base image, which GitHub Actions builds from
# deploy/huggingface/Dockerfile.base and renv.lock
# (.github/workflows/build-hf-base-image.yml) and publishes publicly. Restoring the
# ~450 packages from source takes about two hours, so this image starts from that
# result and only adds the app.
#
# To build everything from source instead of pulling the published base image:
#   docker build -t arthomix-base -f deploy/huggingface/Dockerfile.base .
#   docker build -t arthomix --build-arg BASE_IMAGE=arthomix-base .
#
# The published base image is linux/amd64. On an Apple Silicon Mac Docker runs it under
# emulation (add --platform linux/amd64 to both commands); it works but is slow.
ARG BASE_IMAGE=ghcr.io/shweta-rai11/arthomix-base:r4.4.2
FROM ${BASE_IMAGE}

WORKDIR /app

## App code and the Git LFS data tree (run `git lfs pull` before building: global.R
## stops at start-up if data files are still LFS pointers).
COPY . .

EXPOSE 3838

## Explicit host/port override the 127.0.0.1:7788 development options set in .Rprofile.
CMD ["R", "-e", "shiny::runApp(appDir = '/app', host = '0.0.0.0', port = as.integer(Sys.getenv('PORT', 3838)))"]
