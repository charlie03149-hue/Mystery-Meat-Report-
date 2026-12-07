library(ape)
library(cluster)
library(ggplot2)

# Read the aligned DNA sequences and calculate the JC69 distances
# used in the practical example.
alignment_file <- "results/all_aligned.fasta"
hCoV_alignment <- read.dna(alignment_file, format = "fasta")
jc_dist <- ape::dist.dna(hCoV_alignment, model = "JC69")

# Perform PCoA, keeping ten coordinates as in the practical.
pcoa_result <- cmdscale(jc_dist, k = 10, eig = TRUE)
pcoa_df <- as.data.frame(pcoa_result$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))
pcoa_df$Sequence <- rownames(pcoa_df)
pcoa_df$Outlet <- sub(".*\\|", "", pcoa_df$Sequence)

eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

# Plot the first two PCoA axes by outlet.
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
       title = "PCoA by food outlet") +
  theme_classic()

# K-means and silhouette analysis follow the practical example:
# use all ten PCoA coordinates and Euclidean distances in PCoA space.
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]
pcoa_dist <- dist(pcoa_coords)
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

set.seed(123)
for (i in seq_along(k_values)) {
  km_test <- kmeans(pcoa_coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(km_test$cluster, pcoa_dist)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

optimal_k <- k_values[which.max(mean_silhouette)]
set.seed(123)
km_optimal <- kmeans(pcoa_coords, centers = optimal_k, nstart = 25)
pcoa_df$Cluster <- factor(km_optimal$cluster)

# Select one clearly assigned example per group: the member with
# the largest silhouette width within its assigned group.
sil <- silhouette(km_optimal$cluster, pcoa_dist)
pcoa_df$Silhouette <- sil[, "sil_width"]
representatives <- data.frame()
for (g in levels(pcoa_df$Cluster)) {
  members <- pcoa_df[pcoa_df$Cluster == g, ]
  representative <- members[which.max(members$Silhouette), ]
  representatives <- rbind(representatives,
                           data.frame(group = g,
                                      id = representative$Sequence,
                                      n = nrow(members),
                                      silhouette = representative$Silhouette))
}

# Plot the same first two PCoA axes by inferred group.
p2 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Cluster)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
       y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
       title = paste("K-means clusters (k =", optimal_k, ")"),
       colour = "Cluster") +
  theme_classic()

write.csv(data.frame(k = k_values, mean_silhouette = mean_silhouette),
          "results/silhouette_scores.csv", row.names = FALSE)
write.csv(data.frame(Sequence = pcoa_df$Sequence,
                     Outlet = pcoa_df$Outlet,
                     Cluster = pcoa_df$Cluster),
          "results/sequence_groups.csv", row.names = FALSE)
write.csv(representatives, "results/representatives.csv", row.names = FALSE)

cat("Best k:", optimal_k, "\n")
print(table(pcoa_df$Cluster, pcoa_df$Outlet))
print(representatives)

# In RStudio, evaluate p1 and p2 separately to show each plot in the
# Plots pane, then use Export to save each required figure as PNG.
p1
p2
