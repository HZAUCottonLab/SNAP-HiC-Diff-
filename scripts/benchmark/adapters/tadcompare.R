# Run TADCompare on one chromosome.
# Arguments: sparse_A sparse_B n_bins resolution window_size z_thresh gap_thresh seed output
suppressPackageStartupMessages(library(TADCompare))
args <- commandArgs(trailingOnly = TRUE)
n <- as.integer(args[3])
resolution <- as.numeric(args[4])

read_matrix <- function(path) {
  pixels <- matrix(scan(path, quiet = TRUE), ncol = 3, byrow = TRUE)
  full <- matrix(0, n, n)
  full[pixels[, 1:2, drop = FALSE] + 1] <- pixels[, 3]
  full[pixels[, 2:1, drop = FALSE] + 1] <- pixels[, 3]
  # Plain digits: "1e+05" style names would not survive as coordinates in every reader.
  labels <- format((seq_len(n) - 1) * resolution, scientific = FALSE, trim = TRUE)
  dimnames(full) <- list(labels, labels)
  full
}

set.seed(as.integer(args[8]))  # the PRIMME eigen solver starts from a random vector
result <- TADCompare(read_matrix(args[1]), read_matrix(args[2]), resolution = resolution,
                     window_size = as.numeric(args[5]), z_thresh = as.numeric(args[6]),
                     gap_thresh = as.numeric(args[7]))
write.table(result$Boundary_Scores[, c("Boundary", "TAD_Score1", "TAD_Score2", "Gap_Score")], args[9],
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat("TADCompare", as.character(packageVersion("TADCompare")), "\n")
