# Base image with Bioconductor
FROM bioconductor/bioconductor_docker:RELEASE_3_18

# Install system dependencies for 'nat' and others
RUN apt-get update && apt-get install -y \
    python3 \
    libgl1-mesa-dev \
    libglu1-mesa-dev \
    pandoc \
    && rm -rf /var/lib/apt/lists/*

# Install R packages
# limma is usually included in bioconductor_docker or easily installable via BiocManager
# plotly, nat, argparse, readr from CRAN
RUN R -e "BiocManager::install(c('Cardinal', 'EBImage', 'limma', 'plotly', 'nat', 'argparse', 'readr'), ask=FALSE, update=FALSE)"

# Setup working directory
WORKDIR /app

# Copy scripts
COPY volcano_analysis.R /app/volcano_analysis.R

# (Optional) Copy a mask generation script for testing if needed
# COPY generate_mask.R /app/generate_mask.R

# Default command (can be overridden)
ENTRYPOINT ["Rscript", "volcano_analysis.R"]
