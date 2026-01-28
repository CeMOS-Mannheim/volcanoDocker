# Dockerized Volcano using R 

We want to create a docker image that can run volcano analysis using R on mass spectrometry imaging data.

## Input

- segmentation mask (.nrrd)
- path to folder with one nrrd file per mz value (all files have same dimensions and are aligned)
- path to output folder to write results to
- segments to compare (exatly 2 as volcano plot compares 2 groups)
- alpha (optional) default 0.05
- log2foldchange (optional) default 1

## Output

- volcano plot as html object using plotly
- or result table including mz, log2foldchange, p-value, adjusted p-value

## Dockerfile

- install R and the required packages (limma, plotly, etc.)
- create a script that takes the input arguments and runs the analysis
- the script should output the volcano plot and the result table to the output folder

## R script

- load the segmentation mask and the feature data
- create a data frame with the feature data and the segment labels
- run the volcano analysis using limma
- create the volcano plot using plotly
- save the volcano plot as html object
- save the result table as csv file
- use argparse to parse the input arguments

## Tasks
1. implement R code for volcano analysis, no need for docker or argparse at this point
2. we test the logic together and I will let you know if I'm happy with it
3. then we will implement the dockerfile
4. create git action to build and push the docker image
5. run tests with the image and show me the results
6. if everything is working, we will create a github release


## example of another working dockerized R image as reference:
```R
# Check and install required packages
suppressPackageStartupMessages({
    if (!require("Cardinal")) {
      stop("Cardinal package is not installed. Please install it.")
    }

    if (!require("nat")) {
      message("nat package not found. Installing...")
      install.packages("nat", repos = "http://cran.us.r-project.org")
      if (!require("nat")) stop("Failed to install nat package.")
    }

    if (!require("argparse")) {
      message("argparse package not found. Installing...")
      install.packages("argparse", repos = "http://cran.us.r-project.org")
      if (!require("argparse")) stop("Failed to install argparse.")
    }
})

# --- Command Line Argument Parsing ---
parser <- argparse::ArgumentParser()

# Inputs
parser$add_argument("--input", type="character", required=TRUE,
                    help="Directory path containing the input .nrrd files (one per feature/ion channel)")
parser$add_argument("--output", type="character", required=TRUE,
                    help="Path for the output .nrrd file")

# Parameters
parser$add_argument("--k", type="integer", default=4,
                    help="Number of clusters (k) [default: %(default)s]")
parser$add_argument("--r", type="double", default=1,
                    help="Smoothing radius (r) [default: %(default)s]")

args <- parser$parse_args()

# --- Configuration Mapping ---
input_dir <- args$input
output_file <- args$output
k_clusters <- args$k
r_radius <- args$r

message("--- Configuration ---")
message("Input Directory: ", input_dir)
message("Output File:     ", output_file)
message("Clusters (k):    ", k_clusters)
message("Radius (r):      ", r_radius)
message("---------------------")

if (!dir.exists(input_dir)) {
    stop("Input directory '", input_dir, "' does not exist.")
}

# --- 1. Read Data ---
message("Reading files from ", input_dir, "...")
nrrd_files <- list.files(input_dir, pattern = "\\.nrrd$", full.names = TRUE)

if (length(nrrd_files) == 0) {
    stop("No .nrrd files found in ", input_dir)
}

# Read first file to get dimensions and initialize
first_img <- nat::read.nrrd(nrrd_files[1])
input_dims <- dim(first_img)

# Extract header information to preserve metadata (space, origin, directions)
# nat::read.nrrd stores header in attr(img, "header") usually as character vector or list.
# We need to parse or extract specific fields.
full_header_attr <- attr(first_img, "header")

# Helper to extract value from header lines like "key: value"
get_header_val <- function(h, key) {
  # header can be a character vector of lines
  if (is.character(h) && is.null(names(h))) {
    line <- grep(paste0("^", key, ":"), h, value = TRUE)
    if (length(line) > 0) {
      sub(paste0("^", key, ":\\s*"), "", line[1])
    } else {
      NULL
    }
  } else {
    # or a list/named vector
    h[[key]]
  }
}

# Fields to preserve
header_fields <- c("space", "space directions", "space origin", "kinds")
output_header <- list()

for (f in header_fields) {
  val <- get_header_val(full_header_attr, f)
  if (!is.null(val)) {
    output_header[[f]] <- val
  }
}

message("Preserving header fields: ", paste(names(output_header), collapse=", "))

if (length(input_dims) != 2) {
    # If it's 3D with 3rd dim=1, handle it. If proper 3D volume, implementation needs adjustment.
    # User said "multiple single mz 3D (x,y,z) nrrds" but also "stack of images". 
    # Usually for MSI, it's 2D images per mz. 
    # If each file IS a 3D volume (e.g. z-stack) AND we have multiple MZ... that's 4D.
    # Assuming user meant "stack of 2D images" where each file is one image/feature.
    # Or "multiple single mz 3D" -> 3D spatial (x,y,z) per mz.
    # Let's assume standard 2D MSI for now based on "spatialKmeans" context which is usually 2D.
    # If inputs are truly 3D volumes (x,y,z) per feature, Cardinal 3 supports 3D.
    
    if (length(input_dims) == 3 && input_dims[3] == 1) {
        x_dim <- input_dims[1]
        y_dim <- input_dims[2]
        is_3d_spatial <- FALSE
    } else if (length(input_dims) == 3) {
         # True 3D spatial
         x_dim <- input_dims[1]
         y_dim <- input_dims[2]
         z_dim <- input_dims[3]
         is_3d_spatial <- TRUE
         message("Detected 3D spatial data per feature.")
    } else {
         stop("Subsequent logic assumes 2D or 3D spatial data (2 or 3 dims).")
    }
    
    if (!exists("is_3d_spatial")) is_3d_spatial <- FALSE
    
} else {
    x_dim <- input_dims[1]
    y_dim <- input_dims[2]
    is_3d_spatial <- FALSE
}

n_features <- length(nrrd_files)
n_pixels <- if(is_3d_spatial) x_dim * y_dim * z_dim else x_dim * y_dim

message("Found ", n_features, " feature files.")
message("Total pixels/voxels per feature: ", n_pixels)

# Initialize storage matrix: rows = features, cols = pixels
matrix_data <- matrix(NA_real_, nrow = n_features, ncol = n_pixels)

message("Loading and stacking files...")
for (i in 1:n_features) {
    img <- nat::read.nrrd(nrrd_files[i])
    
    # Validation
    if (!identical(dim(img), input_dims)) {
        stop("Dimension mismatch in file ", nrrd_files[i])
    }
    
    # Flatten spatial dims to a single row
    # Use as.vector - by default R uses column-major order (x varies fastest)
    matrix_data[i, ] <- as.vector(img)
}

# --- 1b. Data Quality Checks ---
message("Checking data quality...")
if (any(is.na(matrix_data))) {
    warning("Data contains NAs! spatialKMeans may fail. Replacing with 0.")
    matrix_data[is.na(matrix_data)] <- 0
}
if (any(is.infinite(matrix_data))) {
    warning("Data contains Infinite values! Replacing with max finite value.")
    # simple fix for now, ideally user checks why
    matrix_data[is.infinite(matrix_data)] <- max(matrix_data[is.finite(matrix_data)])
}

# Check for zero variance features (constant channels)
row_vars <- apply(matrix_data, 1, var)
if (any(row_vars == 0)) {
    warning("Found ", sum(row_vars == 0), " constant features (zero variance). These might cause issues.")
    # We could remove them, but for now just warn.
    # Cardinal might handle them, but FastMap might not if all distances are 0.
}

# --- 1c. Handle Duplicates / Zero Variance for FastMap ---
# "adaptive" method uses FastMap, which fails if pixels are identical (distance 0).
# We found significant duplicates (likely background).
# Adding small random noise (jitter) prevents zero distances.
message("Adding small jitter to prevent identical pixels (FastMap fix)...")
set.seed(42)
# Add noise on the order of 1e-6 relative to data range
noise_level <- 1e-5 * (max(matrix_data) - min(matrix_data))
if (noise_level == 0) noise_level <- 1e-6

jitter_matrix <- matrix(rnorm(length(matrix_data), sd = noise_level), 
                        nrow = nrow(matrix_data), ncol = ncol(matrix_data))
matrix_data <- matrix_data + jitter_matrix

# --- 2. Convert to Cardinal MSImagingExperiment ---
message("Converting to MSImagingExperiment...")

# Create Pixel Data (coordinates)
if (is_3d_spatial) {
    coords <- expand.grid(x = 1:x_dim, y = 1:y_dim, z = 1:z_dim)
} else {
    coords <- expand.grid(x = 1:x_dim, y = 1:y_dim)
}

pdata <- PositionDataFrame(coords)

# Create Feature Data (dummy m/z values based on file order)
# Attempt to extract number from filename if possible, else just index
fdata <- MassDataFrame(mz = seq_len(n_features))

# Create the object
mse <- MSImagingExperiment(imageData = ImageArrayList(matrix_data),
                           featureData = fdata,
                           pixelData = pdata)

# Print summary
print(mse)

# --- 3. Run spatialKmeans ---
# method="adaptive" works for both 2D and 3D in Cardinal V3+
# Reverting to adaptive as requested. Using r=3 to hopefully avoid FastMap errors.
message("\nRunning spatialKMeans (k=", k_clusters, ", r=", r_radius, ")...")
set.seed(2024)

skm <- spatialKMeans(mse, r = r_radius, k = k_clusters, method = "adaptive")

message("Analysis complete.")
print(summary(skm))

# --- 4. Process and Save Output ---
message("\nextracting and saving results...")

results_df <- resultData(skm, 1, "cluster")
cluster_vec <- as.integer(results_df)

# Reshape back to image dimensions [x, y] or [x, y, z]
if (is_3d_spatial) {
    output_dims <- c(x_dim, y_dim, z_dim)
} else {
    output_dims <- c(x_dim, y_dim, 1) # Force 3D for consistency if 2D
}

output_img <- array(cluster_vec, dim = output_dims)

nat::write.nrrd(x = output_img, file = output_file, dtype = "ushort", header = output_header)
message("Results saved to ", output_file)

```
