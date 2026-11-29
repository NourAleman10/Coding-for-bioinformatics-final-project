# Read the table prepared by Python
peptides <- read.csv("data/processed/peptides.csv", check.names = FALSE)

# List the nine samples
samples <- c(
  "LB_1", "LB_2", "LB_3",
  "LH_1", "LH_2", "LH_3",
  "ST_1", "ST_2", "ST_3"
)

# Calculate a summary for each sample
sample_summary <- data.frame()

for (sample in samples) {
  intensity_column <- paste0("Intensity ", sample)
  detected <- peptides[peptides[[intensity_column]] > 0, ]
  
  sample_summary <- rbind(
    sample_summary,
    data.frame(
      sample = sample,
      group = substr(sample, 1, 2),
      peptide_count = nrow(detected),
      mean_length = mean(detected$length)
    )
  )
}

# Save and display the summary
write.csv(sample_summary, "results/tables/sample_summary.csv", row.names = FALSE)
print(sample_summary)
# Save a figure with one panel for each measurement
png("results/figures/sample_comparison.png",
    width = 1600, height = 700, res = 120)

par(mfrow = c(1, 2))

boxplot(peptide_count ~ group, data = sample_summary,
        xlab = "Bacterial group",
        ylab = "Number of measured peptides",
        main = "Peptide count")
stripchart(peptide_count ~ group, data = sample_summary,
           vertical = TRUE, method = "jitter",
           add = TRUE, pch = 19, col = "blue")

boxplot(mean_length ~ group, data = sample_summary,
        xlab = "Bacterial group",
        ylab = "Mean peptide length (amino acids)",
        main = "Peptide length")
stripchart(mean_length ~ group, data = sample_summary,
           vertical = TRUE, method = "jitter",
           add = TRUE, pch = 19, col = "blue")

dev.off()
# Check whether each peptide was measured in each group
presence <- data.frame(
  LB = rowSums(peptides[, paste0("Intensity LB_", 1:3)]) > 0,
  LH = rowSums(peptides[, paste0("Intensity LH_", 1:3)]) > 0,
  ST = rowSums(peptides[, paste0("Intensity ST_", 1:3)]) > 0
)

# Label the groups in which each peptide was measured
presence$groups <- apply(presence, 1, function(row) {
  found <- names(row)[row]
  if (length(found) == 0) "Not measured" else paste(found, collapse = " + ")
})

# Count sequences for each group combination
overlap_summary <- as.data.frame(table(presence$groups))
names(overlap_summary) <- c("groups", "peptide_count")

# Save and display the results
write.csv(overlap_summary, "results/tables/peptide_overlap.csv",
          row.names = FALSE)
print(overlap_summary)
# Keep peptides measured in at least two samples in one group
intensity_cols <- paste0("Intensity ", samples)
intensities <- as.matrix(peptides[, intensity_cols])

keep <- (
  rowSums(intensities[, 1:3] > 0) >= 2 |
    rowSums(intensities[, 4:6] > 0) >= 2 |
    rowSums(intensities[, 7:9] > 0) >= 2
)

intensities <- intensities[keep, ]

# Convert to relative intensity and apply a log transformation
totals <- colSums(intensities)

if (any(totals == 0)) {
  stop("At least one sample has no measured intensity.")
}

relative <- sweep(intensities, 2, totals, "/") * 1000000
pca_input <- t(log2(relative + 1))

# Perform PCA on the samples
pca <- prcomp(pca_input, center = TRUE, scale. = FALSE)
variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)

pca_results <- data.frame(
  sample = samples,
  group = sample_summary$group,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

write.csv(pca_results, "results/tables/pca_results.csv",
          row.names = FALSE)

# Save the PCA figure
png("results/figures/pca.png", width = 1000, height = 800, res = 120)

colors <- c(LB = "blue", LH = "purple", ST = "darkgreen")

plot(
  pca_results$PC1, pca_results$PC2,
  col = colors[pca_results$group],
  pch = 19,
  xlab = paste0("PC1 (", round(variance[1], 1), "%)"),
  ylab = paste0("PC2 (", round(variance[2], 1), "%)"),
  main = "Peptide intensity profiles"
)

legend("top", legend = c("LB", "LH", "ST"),
       col = colors, pch = 19, horiz = TRUE, bty = "n")

dev.off()

print(pca_results)
print(round(variance[1:2], 1))
# Exploratory comparisons across the three bacterial groups
count_test <- kruskal.test(peptide_count ~ group, data = sample_summary)
length_test <- kruskal.test(mean_length ~ group, data = sample_summary)

# Adjust for the two tests performed
test_results <- data.frame(
  measurement = c("Peptide count", "Mean peptide length"),
  p_value = c(count_test$p.value, length_test$p.value)
)

test_results$adjusted_p <- p.adjust(test_results$p_value, method = "BH")

# Save and display the results
write.csv(test_results, "results/tables/statistical_tests.csv",
          row.names = FALSE)
print(test_results)
# ChatGPT helped draft and explain this script; I ran it and checked the results.