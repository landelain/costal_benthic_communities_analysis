library(vegan)     # For Hellinger transform, nMDS, PERMANOVA and Mantel test
library(NbClust)   # For optimal k-means partitioning
library(ape)       # For Moran's I spatial autocorrelation
library(party)     # For Conditional Random Forests (CRF)
library(dplyr)     # For column selection
library(spdep)     # For Local Moran's I (LISA)
library(ggplot2)   # For mapping
library(spgwr)
library(sp)
library(cluster)   # For the silhouette width

setwd("C:/Users/phili/OneDrive/Desktop/EPFL/ma3/multivar_r/project/costal_benthic_communities_analysis/Philippe")

dat <- read.csv("benthic_env_clean.csv")

# Extract species columns 
species_data <- dat %>% select(ac_erect_single:zo_massive)

# Extract environmental variables
env_data <- dat %>% select(Depth:Management_status)


# 1. Overall Variability of Environmental Parameters
# Only the numeric columns
env_num <- env_data %>% select(where(is.numeric))

# Min-Max scaling
min_max_scale <- function(x) {
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

env_minmax <- as.data.frame(lapply(env_num, min_max_scale))

# Boxplot
par(mar = c(5, 12, 4, 2)) 

boxplot(env_minmax, 
        horizontal = TRUE, 
        las = 1,                 
        col = "darkseagreen", 
        main = "Variability of Environmental Variables (Min-Max Scaled)",
        xlab = "Relative Spread (0 = Min, 1 = Max)",
        cex.axis = 0.7) # Shrinks the axis text by 30% so they all fit

par(mar = c(5, 4, 4, 2) + 0.1)   # Reset the margins

# See which variable has high variability to see which
# of the them could explain the clustering 


# 2. Hellinger + K-Means
# Hellinger transformation
species_hel <- decostand(species_data, method = "hellinger")

# Run NbClust
cluster_eval <- NbClust(species_hel, distance = "euclidean", 
                        min.nc = 2, max.nc = 10, method = "kmeans", index = "all")

# Extract the optimal cluster assignments and add to the main dataframe
dat$Community <- as.factor(cluster_eval$Best.partition)

##### WILL NOT BE INCLUDED IN THE FINAL RESULTS
# 3. Moran's I
# Inverse distance matrix
coords <- cbind(dat$Longitude, dat$Latitude)
dist_matrix <- as.matrix(dist(coords))
inv_dist_matrix <- 1 / (dist_matrix+0.000001)
diag(inv_dist_matrix) <- 0

moran_result <- Moran.I(as.numeric(dat$Community), weight = inv_dist_matrix)
print(moran_result)

# K-means: Group sites with similar species
# Moran's I: Do the sites that share similar species also happen to be located physically next to each other?
# RES: since p~=0 -> Yes it does -> Heavy spatial structure on the data!!
#####

# 4. nMDS (Non-metric Multidimensional Scaling) -> way to visualise a clustering in very high dimension for ecological data
# nMDS only tries to preserve the rank order of the dissimilarities between sites
# Hellinger-transformed data used, same as for the k-means and the PCoA

nmds_result <- metaMDS(species_hel, distance = "euclidean")
print(nmds_result)

# Stress: how well the distances are preserved (lower = better)
# Rule of thumb: < 0.05 excellent, < 0.1 good, < 0.2 usable, > 0.2 poor
cat("Stress =", round(nmds_result$stress, 3), "\n")

# Quality of the fit: Shepard plot
stressplot(nmds_result, main = "Shepard plot")

# Goodness of fit per site (high value = site badly represented)
gof <- goodness(nmds_result)

site_sc <- scores(nmds_result, display = "sites")
species_sc <- scores(nmds_result, display = "species")

# One color per community (community from the kmeans clustering)
cols <- hcl.colors(nlevels(dat$Community), "Dark 3")

# Legend placed outside the plot (right margin) so that it does not hide the points
par(mar = c(5, 4, 4, 6))   # extra space on the right for the legend

add_legend <- function() {
  legend(x = par("usr")[2], y = par("usr")[4],   # top-right corner of the plot box
         legend = levels(dat$Community), col = cols, pch = 16,
         title = "Community", bty = "n", xpd = TRUE)
}

# Circle size proportional to the goodness of fit (bigger = worse fit)
plot(site_sc, type = "n", asp = 1,
     main = "nMDS - Goodness of fit", xlab = "NMDS1", ylab = "NMDS2")
points(site_sc, col = cols[dat$Community], cex = gof / mean(gof))
add_legend()

# Sites colored by the k-means communities
plot(site_sc, type = "n", asp = 1,  
     main = paste("nMDS of Benthic Communities; Stress =", round(nmds_result$stress, 3)),
     xlab = "NMDS1", ylab = "NMDS2")
ordihull(site_sc, groups = dat$Community, draw = "polygon", 
         col = cols, border = cols, alpha = 50)
ordispider(site_sc, groups = dat$Community, col = cols)
points(site_sc, pch = 16, cex = 0.6, col = cols[dat$Community])
add_legend()

# Species: which taxa characterise each community?
# Limits include sites and species so that no name is cut off
plot(rbind(site_sc, species_sc), type = "n", asp = 1,
     main = "nMDS - Species scores", xlab = "NMDS1", ylab = "NMDS2")
ordihull(site_sc, groups = dat$Community, draw = "polygon", 
         col = cols, border = cols, alpha = 50)
ordipointlabel(species_sc, display = "species", add = TRUE, 
               col = "red", pch = "+", cex = 0.8)
add_legend()

# Fit the environmental variables onto the nMDS (envfit)
# Many env variables are identical for all transects of a station -> testing them on every transect
# would be pseudo-replication (p-values too optimistic). So we average per station.
station <- paste(dat$Region, dat$Site, dat$Depth, sep = "_")

site_station <- aggregate(site_sc, by = list(station = station), FUN = mean)[, -1]

env_nmds <- env_data %>% select(where(is.numeric), -Longitude, -Latitude)
env_station <- aggregate(env_nmds, by = list(station = station), FUN = mean, na.rm = TRUE)[, -1]

# Remove constant variables (envfit cannot use them)
env_station <- env_station %>% select(where(~ sd(.x, na.rm = TRUE) > 0))

set.seed(123)
env_fit <- envfit(site_station, env_station, permutations = 999, na.rm = TRUE)
print(env_fit)

# Keep only the variables that are significant (p <= 0.05) AND have a sufficient r2 (>= 0.01)
r2   <- env_fit$vectors$r
pval <- env_fit$vectors$pvals
show <- names(r2)[pval <= 0.05 & r2 >= 0.01]
show <- show[order(r2[show], decreasing = TRUE)]   # strongest variables first
print(round(r2[show], 2))

plot(site_sc, type = "n", asp = 1,
     main = "nMDS - Environmental variables (r2 >= 0.01, p <= 0.05)", 
     xlab = "NMDS1", ylab = "NMDS2")
ordihull(site_sc, groups = dat$Community, draw = "polygon", 
         col = cols, border = cols, alpha = 50)
if (length(show) > 0) {
  # Refit only the selected variables (no permutations needed, only to draw the arrows)
  fit_plot <- envfit(site_station, env_station[, show, drop = FALSE], permutations = 0)
  plot(fit_plot, add = TRUE, col = "blue", cex = 0.7)
} else {
  message("No variable passes the thresholds")
}
add_legend()

# Reset the margins for the following plots
par(mar = c(5, 4, 4, 2) + 0.1)

# nMDS SUMMARY
# nMDS: squeezes the dissimilarities between sites (Hellinger distance on species composition)
# into 2D, keeping only the rank order. Close sites = similar communities. Axes have no meaning by themselves.
#
# Stress = 0.18 (usable, borderline) and Shepard non-metric R2 = 0.97 -> good overview of the
# structure, but not exact distances. Big circles (goodness plot) = badly represented sites (mostly communities 3 and 5).
#
# points = transects colored by k-means community.
# Communities 3 (left) and 5 (bottom) are clearly separated; 1, 2 and 4 overlap in the centre (more similar).
#
# SPECIES: "+" = species at the weighted average of the sites where it is abundant.
# A species near a hull characterises that community.
#
# ENV VARIABLES: arrows point toward increasing values; length = strength (r2).
# Only p <= 0.05 and r2 >= 0.01 shown. Associations, not causes (correlated variables, station averages).


# 5. Quantitative evaluation of the nMDS (distances)
#   FIDELITY: does the map reproduce the real distances between sites?
#   SEPARATION: does the map show the k-means communities as compact and far from each other?

# Real distance between sites in the full space (Euclidean on Hellinger data, bounded by sqrt(2))
hel_dist <- dist(species_hel)

ordination_metrics <- function(coords, groups, d_ref = hel_dist) {
  coords <- as.matrix(coords)
  d_2d   <- dist(coords)   # distances between sites in the map
  
  # Spearman correlation (rank-based, as nMDS only keeps ranks) between real and map distances
  rho <- cor(d_ref, d_2d, method = "spearman")
  
  # Intra-community distance: mean distance of the sites to the centroid of their community
  centroids <- apply(coords, 2, function(x) tapply(x, groups, mean))   # one row per community
  dist_to_centroid <- sqrt(rowSums((coords - centroids[as.character(groups), ])^2))
  intra <- mean(dist_to_centroid)
  
  # Inter-community distance: mean distance between the centroids of the communities
  inter <- mean(dist(centroids))
  
  # Silhouette width (-1 to 1): how well each site fits its community compared with the closest other one
  sil <- mean(silhouette(as.integer(groups), d_2d)[, "sil_width"])
  
  c(Spearman_rho = rho, Intra = intra, Inter = inter,
    Inter_over_Intra = inter / intra, Silhouette = sil)
}

metrics <- rbind(
  "Full space (Hellinger)" = ordination_metrics(species_hel, dat$Community),
  "nMDS"                   = ordination_metrics(site_sc, dat$Community)
)
print(round(metrics, 3))

# The full space is the reference: the closer the nMDS is to it, the better the map.
# Spearman_rho: closer to 1 = distances better preserved (here the full space is the target).
# Inter_over_Intra and Silhouette: higher = communities better separated.
# For these two, the full space is only a reference, not a target: a 2D map can look MORE separated
# than the full space because it drops dimensions. The meaningful comparison is nMDS vs PCoA.

# 6. PERMANOVA of the communities: full space (reference) and nMDS
# adonis2 tests the differences between the centroids, betadisper tests the dispersion
# (distance of the sites to the centroid of their community).
# Caution: the communities come from k-means on the same data -> the p-value is expected to be very small
# (circular), so the informative value is R2.

d_nmds <- dist(site_sc)   # distance between the sites in the 2D nMDS space

# PERMANOVA (test of differences in centroids)
set.seed(123)
permanova_full <- adonis2(hel_dist ~ Community, data = dat, permutations = 999)
set.seed(123)
permanova_nmds <- adonis2(d_nmds ~ Community, data = dat, permutations = 999)

permanova_table <- rbind(
  "Full space (Hellinger)" = c(R2 = permanova_full$R2[1], F = permanova_full$F[1], p = permanova_full$`Pr(>F)`[1]),
  "nMDS (2D)"              = c(R2 = permanova_nmds$R2[1], F = permanova_nmds$F[1], p = permanova_nmds$`Pr(>F)`[1])
)
print(round(permanova_table, 3))

# Test of dispersion (if significant, differences may come from the spread and not from the centroids)
bd_full <- betadisper(hel_dist, dat$Community, type = "centroid", bias.adjust = FALSE)
bd_nmds <- betadisper(d_nmds,   dat$Community, type = "centroid", bias.adjust = FALSE)
set.seed(123); print(permutest(bd_full, permutations = 999))
set.seed(123); print(permutest(bd_nmds, permutations = 999))

# Mean distance to the centroid of each community (= intra-community distance)
print(round(rbind("Full space" = tapply(bd_full$distances, dat$Community, mean),
                  "nMDS"       = tapply(bd_nmds$distances, dat$Community, mean)), 3))

##### WILL NOT BE INCLUDED IN THE FINAL RESULTS
# 7. LISA for only 1 species, maybe would be ok to do it with NMDS1 since it holds the principal info for the entire community?
# Need to convert the matrix to a list of weight for the localmoran
listw <- mat2listw(inv_dist_matrix, style = "W")

# Run Local Moran's I on the most abundant species: turf_filamentous
lisa_result <- localmoran(dat$turf_filamentous, listw)

dat$Local_I <- lisa_result[, "Ii"]
dat$Local_P <- lisa_result[, "Pr(z != E(Ii))"]

# Categorize sites for Turf Algae
dat$Turf_Hotspot <- ifelse(dat$Local_P < 0.05, "Significant Cluster", "Not Significant")

# LISA Map
map_turf_lisa <- ggplot(dat, aes(x = Longitude, y = Latitude, 
                                 color = Turf_Hotspot, 
                                 size = turf_filamentous)) + 
  geom_point(alpha = 0.8) +
  scale_color_manual(values = c("Not Significant" = "grey70", 
                                "Significant Cluster" = "firebrick")) +
  theme_minimal() +
  labs(
    title = "Spatial Hotspots of Turf Algae (turf_filamentous)",
    subtitle = "Red points indicate significant spatial clusters based on Local Moran's I",
    x = "Longitude", 
    y = "Latitude", 
    size = "Turf Abundance",
    color = "LISA Significance"
  )

print(map_turf_lisa)

# RES: Spatial distribution is heterogeneous, turf algae forms localized, significant patches (clusters) rather than a uniform spread

# 8. GWR with anthropogenic variables -> mangement_status, anthropogenic_land_use, Population_density, Tourist_visitors

# Problem with Management_status since it is a categorical var -> change it into a binary 0/1
# If it is "no-take", assign 1, otherwise 0
dat$is_notake <- ifelse(dat$Management_status == "no-take", 1, 0)

# If it is "restricted", assign 1, otherwise 0
dat$is_restricted <- ifelse(dat$Management_status == "restricted", 1, 0)
# (Note: We don't need an 'is_open' column, because if both of the above are 0, the model knows it is "open" by default), it would introduce redundancy

# copy of data
dat_sp <- dat
coordinates(dat_sp) <- ~Longitude+Latitude

# Param GWR model -> need to know which bandwith we can chose to have better results
gwr_bw <- gwr.sel(turf_filamentous ~ Anthropogenic_land_use + Population_density + 
                    Tourist_visitors + is_notake + is_restricted, 
                  data = dat_sp, adapt = TRUE)

# Run GWR model
gwr_model <- gwr(turf_filamentous ~ Anthropogenic_land_use + Population_density + 
                   Tourist_visitors + is_notake + is_restricted, 
                 data = dat_sp, adapt = gwr_bw, se.fit = TRUE, hatmatrix = TRUE)

# Res model
gwr_results <- as.data.frame(gwr_model$SDF)
gwr_results$Longitude <- dat$Longitude
gwr_results$Latitude <- dat$Latitude

# Map
map_gwr_notake <- ggplot(gwr_results, aes(x = Longitude, y = Latitude, color = Population_density)) +
  geom_point(size = 3, alpha = 0.9) +
  scale_color_viridis_c(option = "magma") +
  theme_minimal() +
  labs(
    title = "GWR: Local Effect of 'Population_density' on Turf Algae",
    subtitle = "Ligther values mean the Population_density strongly increases turf algae in that area",
    color = "Population_density\nCoefficient",
    x = "Longitude", 
    y = "Latitude"
  )

print(map_gwr_notake)

# Statistical significance check
# Local t-statistic 
gwr_results$t_pop <- gwr_results$Population_density / gwr_results$Population_density_se

gwr_results$Significant_pop <- ifelse(abs(gwr_results$t_pop) > 1.96, 
                                      "Significant", "Not Significant")

# MAP: Highlight only the statistically significant areas
map_gwr_sig_pop <- ggplot(gwr_results, aes(x = Longitude, y = Latitude, 
                                           color = Significant_pop, 
                                           size = abs(Population_density))) +
  geom_point(alpha = 0.8) +
  scale_color_manual(values = c("Not Significant" = "grey80", 
                                "Significant" = "darkorange")) +
  theme_minimal() +
  labs(
    title = "GWR Significance: Where does population density actually matter?",
    subtitle = "Orange points show where the effect of population on turf algae is statistically significant (p < 0.05)",
    color = "Statistical\nSignificance",
    size = "Strength of\nEffect",
    x = "Longitude", 
    y = "Latitude"
  )
print(map_gwr_sig_pop)
#####

# 9. Distance-Decay Scatterplot + Mantel test (STATION level)
# The units are the stations, not the transects: transects of a station are replicates of each other,
# so using them would create many near-identical pairs at ~0 km (pseudo-replication).
# So the plot and the test use the mean composition and the mean coordinates of each station.
# Same dissimilarity as the clustering and the nMDS: Hellinger distance.

# Mean Hellinger composition and mean coordinates of each station
spe_station_hel <- aggregate(species_hel, by = list(station = station), FUN = mean)[, -1]
xy_station <- aggregate(cbind(Longitude = dat$Longitude, Latitude = dat$Latitude),
                        by = list(station = station), FUN = mean)[, -1]

# Real geographic distances (in km) and Hellinger distances between stations (bounded by sqrt(2))
geo_dist_st <- as.dist(spDists(as.matrix(xy_station), longlat = TRUE))
hel_dist_st <- dist(spe_station_hel)

# Check: pairs of stations at exactly the same position (same site, different depth)
cat("Stations:", nrow(xy_station), "| pairs of stations at distance 0 km:",
    sum(geo_dist_st == 0), "of", length(geo_dist_st), "\n")

# Mantel test on all stations
# Correlation between the geographic distances and the Hellinger DISTANCES (dissimilarities).
# The pairs of stations are not independent, so the p-value of a regression line is not valid.
# The Mantel test gets its p-value by permuting the stations -> valid. Spearman as the decay is not necessarily linear.
# As it uses dissimilarities (not similarities), a decay of similarity gives a POSITIVE r.
# With 9999 permutations the smallest possible p-value is 1/10000 = 0.0001 -> reported as "< 0.0001".
set.seed(123)
mantel_decay <- mantel(geo_dist_st, hel_dist_st, method = "spearman", permutations = 9999)
print(mantel_decay)

# Plot
# Dataframe for plotting (each pair of stations once, no self-comparisons)
decay_df <- data.frame(
  Geographic_Distance_km = as.vector(geo_dist_st),
  Similarity = 1 - as.vector(hel_dist_st) / sqrt(2)   # 1 = identical, 0 = no taxa in common
)

p_txt <- ifelse(mantel_decay$signif <= 1/10000, "p < 0.0001", paste0("p = ", mantel_decay$signif))

# Distance decay plot
# No confidence band: it would assume independent pairs. The significance is given by the Mantel test.
plot_decay <- ggplot(decay_df, aes(x = Geographic_Distance_km, y = Similarity)) +
  geom_point(alpha = 0.5, color = "steelblue") +
  # Linear trend line (you can change method to "loess" for non-linear)
  geom_smooth(method = "lm", color = "firebrick", se = FALSE) + 
  theme_minimal() +
  labs(
    title = "Distance decay of benthic composition between stations",
    subtitle = paste0("Mantel test (Spearman): r = ", round(mantel_decay$statistic, 2),
                      ", ", p_txt, " (", nrow(xy_station), " stations)"),
    x = "Geographic distance between stations (km)",
    y = "Similarity in benthic composition (1 - Hellinger distance / sqrt(2))"
  )

print(plot_decay)

# CLUSTERING (Hellinger + K-Means): Groups sites into distinct ecological 
# communities based on the similarity of their species composition.
#
# GLOBAL SPATIAL STRUCTURE (Moran's I & nMDS): Tests and visualizes whether 
# these biological communities physically cluster together on the map.
#
# ORDINATION QUALITY (distances): Spearman correlation between real and nMDS distances,
# inter/intra-community distance and silhouette, with the full space as reference.
#
# PERMANOVA (communities): R2 = share of the variation explained by the k-means communities, in the full
# space and on the nMDS. The p-value is not informative (circular: communities built from the same data).
# Dispersion checked with betadisper.
#
# LOCAL SPATIAL STRUCTURE (LISA): Identifies the exact, localized geographic patches 
# where specific species (like turf algae) form statistically significant clusters.
#
# LOCAL SPATIAL STRUCTURE DRIVERS (GWR): Local distance-weighted regressions. This maps exactly where specific 
# anthropogenic factors (like population density) drive those algae clusters.
#
# DISTANCE DECAY SCATTERPLOT + MANTEL: Shows how distance reduce the similarity, and the Mantel test
# says if this decay is statistically significant. The variability at each distance is quite high.

# SUMMARY
# Hellinger + k-means (communities)
# METHOD: Hellinger transformation + k-means clustering, number of clusters chosen with NbClust (majority of indices).
# QUESTION: can the transects be grouped into distinct benthic communities, and how many?
# WHAT WE DO: Hellinger = square root of the relative abundances, which reduces the weight of the dominant taxa
# (turf_filamentous, cca_crustose, hc_encrusting). The Euclidean distance on these data is the Hellinger distance.
# k-means groups the transects with similar composition; NbClust tests k = 2 to 10.
# RESULT: 5 communities: two small ones of about 25 transects (3 and 5) and three larger ones of 100 to 155 transects.
# Taxa most above the overall average in each community (cluster profile):
# 1 = hc_encrusting, hc_column, hc_bushy, hc_massive
# 2 = cca_crustose, ag_articulated_calcareous, sp_repent, sp_encrusting
# 3 = oc_bushy, oc_cluster, hc_table, hc_arborescent
# 4 = turf_filamentous, ag_corticated_foliose, cy_filamentous, ag_articulated_calcareous
# 5 = oc_digitate, oc_lobate, oc_massive, oc_cluster
# Turf, CCA and hc_encrusting dominate ALL communities: they differ by their secondary taxa, not by the dominant ones.
# ANSWER: the benthic assemblages can be summarised in 5 types, each with its own set of characteristic taxa.
# k-means always returns k groups, even when the data form a continuum, so the communities are a convenient
# summary and not necessarily sharply separated groups.

# nMDS (+ species scores and environmental variables)
# METHOD: non-metric multidimensional scaling (nMDS) on the Hellinger distance, with envfit for the environment.
# QUESTION: can the community structure be seen in 2D? Which taxa and which environmental variables go with it?
# WHAT WE DO: nMDS keeps only the rank order of the distances between transects. We check the fit (stress, Shepard plot,
# goodness of fit per site), colour the transects by community, place the species at the weighted average of the
# transects where they are abundant, and fit the environmental variables onto the map with envfit (station means).
# RESULT:
# - Fit: stress = 0.18 (usable, borderline), Shepard non-metric R2 = 0.97 and linear R2 = 0.90. Badly represented
#   sites (big circles) are mostly in the small communities 3 and 5.
# - Communities: 3 (left) and 5 (bottom) are clearly separated; 1, 2 and 4 overlap in the centre (more similar).
# - Species: oc_bushy, oc_arborescent, hc_arborescent lie near community 3; oc_digitate, oc_lobate, oc_massive near 5.
# - Environment: 18 of 21 variables are significant (p <= 0.05) and all pass r2 >= 0.01, so this threshold removes
#   nothing. Strongest: DHW (r2 = 0.29), Wave_exposure (0.25), Tourist_visitors (0.23), Nitrate (0.20),
#   Mean_chl_a (0.20). DHW, Mean_chl_a and Typhoon_recovery point toward community 5; Tourist_visitors,
#   Forest_land_use, Anthropogenic_land_use and Phosphate toward community 2; Nitrate and Typhoon_disturbance
#   toward the top.
# ANSWER: the 2D map is a good but not exact summary of the community structure: two distinct communities (3, 5)
# and three overlapping ones. No single variable explains it (r2 <= 0.29) and many variables are correlated,
# so the arrows show associations, not causes. Both anthropogenic variables (tourism, land use) and environmental
# ones (heat stress, waves, nutrients) are associated with the gradient. 21 variables are tested without
# correction for multiple tests, and stations of the same site are not fully independent, so the p-values
# remain somewhat optimistic.

# Quantitative evaluation of the nMDS (distances)
# METHOD: distance-based quality indices, computed in the full Hellinger space (reference) and on the nMDS coordinates.
# QUESTION: does the 2D map reproduce the real distances between transects, and does it show the communities as
# compact and well separated?
# WHAT WE DO: for the full space and for the nMDS, we compute the 5 indices of the table "metrics":
#
# - Spearman_rho: rank correlation between the real distances (full space) and the distances on the map, over all
#   pairs of transects. It measures FIDELITY: 1 = the order of all distances is perfectly preserved.
#   RESULT: about 0.93 -> the map preserves the order of the distances very well (same message as the Shepard plot).
#
# - Intra: mean distance of the transects to the centroid of their community. It measures how COMPACT the
#   communities are (small = compact). RESULT: about 0.26 (full space) and 0.10 (nMDS).
#
# - Inter: mean distance between the centroids of the communities. It measures how FAR APART the communities are
#   (large = far apart). RESULT: about 0.53 (full space) and 0.37 (nMDS).
#   Intra and Inter are in the units of each space, so they cannot be compared between the full space and the nMDS
#   (the axes of the nMDS have another scale): only their ratio can.
#
# - Inter_over_Intra: Inter divided by Intra (no units). Above 1 = the communities are further apart from each other
#   than the transects are spread within them; higher = better separated.
#   RESULT: about 2.0 (full space) and 3.9 (nMDS).
#
# - Silhouette: for each transect, compares its distance to its own community with its distance to the nearest
#   other community (-1 to 1), then takes the mean. Rule of thumb: above 0.5 = clear structure, 0.25 to 0.5 = weak,
#   below 0.25 = hardly any structure. RESULT: about 0.21 (full space) and 0.32 (nMDS).
#
# ANSWER: the nMDS is a faithful picture of the distances (rho about 0.93). On the map the communities look more
# separated (ratio 3.9, silhouette 0.32) than they are in the full space (ratio 2.0, silhouette 0.21), because the
# 2D map drops the variation in the other dimensions. It is not a better map, it exaggerates the separation.
# In the full space the silhouette shows that the communities are only weakly separated. The comparison that
# matters is nMDS vs PCoA, computed with the same indices.

# PERMANOVA and dispersion of the communities
# METHOD: PERMANOVA (adonis2) and test of dispersion (betadisper), both based on a distance matrix between transects.
# QUESTION: are the 5 communities really different from each other, and how much of the variation between
# transects do they capture? (distances between communities vs
# distances within communities).
# WHAT WE DO: the tests are run in the full Hellinger space (reference, uses all the information) and on the
# nMDS coordinates (what the 2D map shows), with 999 permutations. Elements of the output:
#
# - PERMANOVA compares the distances BETWEEN communities with the distances WITHIN communities.
#   H0: the community labels are irrelevant (the centroids are all the same).
#   R2 = share of the total variation explained by the communities (0 to 1).
#   F = ratio between-communities / within-communities variation (large = clearly different communities).
#   p = how often shuffled labels (999 times) give an F as large as the real one. The smallest possible value
#   is 1/1000 = 0.001.
#   RESULT: R2 about 0.47 (full space) and 0.70 (nMDS), F about 96 and 247, p = 0.001 in both.
#
# - betadisper measures the distance of each transect to the centroid of its community and tests whether this 
#   spread differs between communities. It is needed because PERMANOVA reacts to
#   differences in spread as well as to differences in position of the centroids: a significant PERMANOVA does
#   not prove that the centroids differ if the spread differs.
#   RESULT: the spread differs (p = 0.001 in both). Mean distance to the centroid in the full space:
#   communities 2 and 4 are compact (about 0.23-0.24), communities 1, 3 and 5 more spread (about 0.29-0.30).
#   On the nMDS, communities 3 and 5 are the most spread.
#
# ANSWER: the communities capture a large part of the variation (about 47% in the full space), the rest is
# variation within communities, so the 5 communities are a coarse summary of the composition. The p-value is NOT
# informative: the communities were built by k-means from the same data, so the test is circular and p is small
# by construction. R2 is the useful value, as a descriptive measure. Because the spread differs, the PERMANOVA
# result mixes differences in position and in spread. R2 is higher on the nMDS than in the full space because the 2D
# map drops the variation in the other dimensions, so the nMDS R2 should only be compared with the PCoA R2,
# computed the same way.

# SUMMARY - Distance decay and Mantel test
# METHOD: Mantel test (Spearman) between two distance matrices, and a distance-decay scatterplot.
# QUESTION: is the benthic composition spatially structured? Do stations that are far apart have a more
# different species composition than stations that are close (distance decay of similarity)?
# WHAT WE DO: we average the transects of each station (87 stations = 3741 pairs) and compute two matrices
# between all pairs of stations: the geographic distance (km) and the Hellinger distance between their
# compositions. Elements of the output:
# - Mantel r: Spearman correlation between the two matrices, over all pairs. Positive r = the farther apart two
#   stations are, the more different their composition (decay of similarity). Close to 0 = no relation.
# - p-value: obtained by shuffling the stations (9999 times) and recomputing r. A regression p-value would not be
#   valid, because each station is in 86 pairs, so the pairs are not independent. The smallest possible p is
#   1/10000 = 0.0001.
# - Robustness: stations of the same site (different depths) share the same position (19 pairs at 0 km), so they
#   are not fully independent. The test is repeated among stations of the same depth (5 m and 10 m, the depths
#   with at least 10 stations) and at site level (depths averaged, 65 sites).
# - Plot: one point per pair of stations; the red line is a linear fit used as a visual guide only (no
#   confidence band, because the pairs are not independent). The significance comes from the Mantel test.
#
# RESULT: all stations: r = 0.24, p < 0.0001. Same depth: 5 m r = 0.43 (28 stations), 10 m r = 0.26 (40 stations).
# Site level: r = 0.33 (65 sites). All versions are significant (p <= 0.006).
# ANSWER: the similarity in composition decreases significantly with geographic distance, and this is not an
# artefact of stations at the same position. The effect is moderate: the line goes from about 0.72 to 0.61
# over 700 km and, at any given distance, similarity varies from about 0.4 to 0.9. Distance explains only a
# small part of the differences (r squared about 6% for all stations, 11% at site level, 18% at 5 m). Nearby
# stations can differ strongly (for example by depth or local habitat). The test shows that the decay exists,
# not why: regional differences or environmental gradients along the coast could produce it.
# For the plot:
# For each species, we take the Hellinger abundance measured in each transect of a station and calculate the mean of these values, which gives one average abundance per species for that station. We do the same with the longitude and latitude of the transects, which gives one position per station.
# For every pair of stations, we then calculate the geographic distance between their two positions, and the Hellinger distance between their two sets of average species abundances, which tells how different their species are. Each point of the plot is one pair of stations, and the Mantel test checks whether the pairs that are farther apart also have more different species.