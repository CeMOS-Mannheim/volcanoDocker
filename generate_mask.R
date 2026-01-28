# Generate Mock Mask for Testing
# Reads one NRRD to get dimensions, creates a mask with 2 groups.

suppressPackageStartupMessages({
  library(nat)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript generate_mask.R <input_nrrd> <output_mask_nrrd>")
}

input_file <- args[1]
output_file <- args[2]

if (!file.exists(input_file)) stop("Input file not found: ", input_file)

message("Reading reference file: ", input_file)
img <- nat::read.nrrd(input_file)
dims <- dim(img)

n_pixels <- prod(dims)
message("Dimensions: ", paste(dims, collapse=" x "), " -> ", n_pixels, " pixels")

# Create a mask with Group 1 and Group 2
# Let's just split it in half for simplicity/reproducibility
# 1s and 2s, and maybe some 0s (background)
mask_vec <- rep(0, n_pixels)

# Assign first 40% to Group 1, next 40% to Group 2
n_g1 <- floor(n_pixels * 0.4)
n_g2 <- floor(n_pixels * 0.4)

mask_vec[1:n_g1] <- 1
mask_vec[(n_g1 + 1):(n_g1 + n_g2)] <- 2

message("Generated mask with:")
message("  Group 1: ", n_g1, " pixels")
message("  Group 2: ", n_g2, " pixels")
message("  Background: ", n_pixels - n_g1 - n_g2, " pixels")

# Convert back to array
mask_arr <- array(mask_vec, dim = dims)

# Save
message("Saving mask to: ", output_file)
nat::write.nrrd(mask_arr, output_file, dtype="ushort") # ushort for labels
