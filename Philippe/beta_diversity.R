library(vegan)
library(dplyr)

setwd("C:/Users/phili/OneDrive/Desktop/EPFL/ma3/multivar_r/project/costal_benthic_communities_analysis/Philippe")

# Data
dat <- read.csv("benthic_env_clean.csv")
species_data <- dat %>% select(ac_erect_single:zo_massive)

# Hellinger transformation
species_hel <- decostand(species_data, method = "hellinger")

# mean of transects and depths
dat$SiteID <- paste(dat$Region, dat$Site)
hel_site   <- aggregate(species_hel, by = list(SiteID = dat$SiteID), FUN = mean)
species    <- hel_site[, -1]                                       # composition only
region     <- dat$Region[match(hel_site$SiteID, dat$SiteID)]       # region of each site

# Beta diversity of each region = mean distance of its sites to the region centre

# betadisper() takes the distances between sites (dist(species)) and the region of each site (region).
# For each region, it finds the centre of its sites (their mean composition) and returns, for each site,
# its distance to the centre of its own region. bias.adjust = TRUE corrects for the small number of sites.
bd          <- betadisper(dist(species), region, bias.adjust = TRUE)

# The mean of these distances per region is the beta diversity of the region
# (small = similar sites, large = different sites).
beta_region <- tapply(bd$distances, region, mean)

# Tourist visitors of each region
tourists <- tapply(dat$Tourist_visitors, dat$Region, mean)

results <- data.frame(Region = names(beta_region),
                      beta_diversity = round(beta_region, 3),
                      tourists = tourists[names(beta_region)])
results <- results[order(results$tourists), ]
print(results, row.names = FALSE)

# Spearman rank correlation test between tourist visitors and beta diversity (8 regions).
# H0 (null hypothesis): there is no monotonic relation between the two (rho = 0).
# H1 (alternative hypothesis): there is one (rho != 0, two-sided test).
# We expect rho < 0 (more tourists, more similar sites), but a two-sided test is stricter.
# rho goes from -1 to 1, and p is the probability of a rho at least this extreme if H0 is true.

cor.test(results$tourists, results$beta_diversity, method = "spearman")

# Same test without Dongsha (remote without tourists and with the highest beta diversity),
# to check that this single region does not drive the result.
without_dongsha <- subset(results, Region != "Dongsha")
cor.test(without_dongsha$tourists, without_dongsha$beta_diversity, method = "spearman")

# 7. Plot
plot(results$tourists / 1e6, results$beta_diversity, pch = 16, cex = 1.5,
     xlab = "Tourist visitors per year (millions)",
     ylab = "Beta diversity (mean distance to region centre)",
     main = "Beta diversity of the sites within each region")
text(results$tourists / 1e6, results$beta_diversity, labels = results$Region,
     pos = 3, cex = 0.8, xpd = TRUE)


# SUMMARY
#
# Beta diversity measures how different the sites of a group are from
# each other. It is computed for each of the 8 regions, from the
# Hellinger-transformed benthic composition of its sites. For each
# region, we take the average distance between its sites and the centre
# of the region (betadisper). A low value means that the sites of the
# region are similar, and a high value means that they are different.
#
# QUESTION
# Do human effects make reefs more alike, which
# means that regions with more tourists have a lower beta diversity?
#
# METHOD
# 1. Each transect is Hellinger-transformed.
# 2. The transects and depths of each site are averaged, which gives 65
#    sites with one composition each.
# 3. We compute the beta diversity of each region.
# 4. We compare it with the tourist visitors of the region with a
#    Spearman correlation (8 regions), with and without Dongsha.
#
# RESULT
# Beta diversity goes from 0.144 (Xiaoliuqiu) to 0.354 (Dongsha). The two
# most visited regions have a rather low beta diversity (Kenting 0.165,
# North Taiwan 0.224), but the correlation with tourist visitors is weak
# and not significant (rho = -0.38, p = 0.36). Without Dongsha, which has
# no tourists and the highest beta diversity, it disappears (rho = -0.07,
# p = 0.91).
#
# INTERPRETATION
# We find no evidence that regions with more tourists have more similar
# sites. The most turf-dominated region (Xiaoliuqiu) has the lowest beta
# diversity but only moderate visitors and the most visited region
# (North Taiwan) is dominated by CCA. The result does not depend on the
# unit (sites or stations) or on a single region, but the test is weak.
# It has only 8 regions, so only a very strong relation (|rho| above
# about 0.7) could be detected. Depth coverage differs between regions
# and is not controlled, tourist visitors is a single proxy of human
# pressure, and the data are a snapshot, so we can only speak of
# associations and not of causes.