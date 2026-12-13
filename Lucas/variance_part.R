# ==== imports ======

library(tidyr)
library(dplyr)
library(ggplot2)
library(vegan)

library(corrplot)

# ======= data =======

df_spec <- read.csv("data_clean/benthic_clean.csv")
df_env <- read.csv("data_clean/env_clean.csv")

rownames(df_spec) <- df_spec$Transect
df_spec$Transect <- NULL
df_spec_hell <- decostand(df_spec, "hel") # hellinger transform

head(df_spec_hell, 2)



# ===== var part on env factors =========


colnames(df_env)

climate <- df_env[, c("Mean_SST", "SD_SST", "DHW", "DHW_recovery")]

chemical <- df_env[, c("Mean_chl_a", "SD_chl_a", "Nitrate", "Nitrite", "Phosphate")]

physical <- df_env[, c("Light_intensity", "Wave_exposure",
                       "Typhoon_disturbance", "Typhoon_recovery", "Typhoon_frequency")]


stopifnot(all(rownames(df_spec_hell) == df_env$Transect))

var_part <- varpart(df_spec_hell, climate, chemical, physical)
var_part
png("Lucas/var_part_env.png")
plot(var_part,
     Xnames = c("Climate", "Chemicals", "Physical"),
     bg = c("salmon", "lightblue", "lightgreen"))
dev.off()


# ======= correlations between variables ========


env_vars <- df_env[, c("Mean_SST","SD_SST","DHW","DHW_recovery","Mean_chl_a","SD_chl_a",
                       "Nitrate","Nitrite","Phosphate","Light_intensity",
                       "Wave_exposure","Typhoon_disturbance","Typhoon_recovery",
                       "Typhoon_frequency")]

cor_mat <- cor(env_vars, use = "pairwise.complete.obs")

# all correlations
png("Lucas/corr_plot.png")
corrplot(cor_mat,
         method = "color",
         type = "upper",
         order = "hclust",
         addCoef.col = "black",
         number.cex = 0.6,
         tl.col = "black", tl.cex = 0.8,
         diag = FALSE)
dev.off()

# problematic ones 
corrplot(cor_mat, method = "color", type = "upper", order = "hclust",
         addCoef.col = "black", number.cex = 0.6, tl.col = "black",
         diag = FALSE,
         p.mat = abs(cor_mat), sig.level = 0.7, insig = "blank")


round(cor(env_vars), 2)




# ==== follow up : colinearity among variables =======


vif_vals <- vif.cca(rda(df_spec_hell ~ ., data = env_vars))
vif_df <- data.frame(variable = names(vif_vals), VIF = as.numeric(vif_vals))

png("Lucas/colinearity_plot.png")
ggplot(vif_df, aes(x = reorder(variable, VIF), y = VIF)) +
  geom_col(aes(fill = VIF > 10)) +
  geom_hline(yintercept = c(5, 10), linetype = "dashed") +
  scale_fill_manual(values = c("grey60", "firebrick"), guide = "none") +
  coord_flip() +
  labs(x = NULL, y = "Variance inflation factor",
       title = "Collinearity among environmental variables") +
  theme_minimal()
dev.off()


# ====== follow up on var part : Physical close up =======

phys_vars <- c("Light_intensity", "Wave_exposure",
               "Typhoon_disturbance", "Typhoon_recovery", "Typhoon_frequency")
physical <- df_env[, phys_vars]
others   <- cbind(climate, chemical)


# how much each variable explains by itself, ignoring everything else
marginal <- sapply(phys_vars, function(v)
  RsquareAdj(rda(df_spec_hell ~ df_env[[v]]))$adj.r.squared)
sort(marginal, decreasing = TRUE)


# unique effect of each physical variable, relative to climate and chemical
unique_eff <- sapply(phys_vars, function(v) {
  vp <- varpart(df_spec_hell, df_env[v], others)
  vp$part$indfract[1, "Adj.R.squared"]
})

sort(unique_eff, decreasing = TRUE)
# -> var part for each with v | climate | chemical



# which variable matters within the physical ones (hence adjusted for just physical)

anova(rda(df_spec_hell ~ ., data = physical), by = "margin", permutations = 999)
#-> fit models and test what happens when we remove one var (one by one)
# comment : small variance explained by each -> bundled up they are good not spread out
# comment : still bigger variance explained is Wave exp and Depth



mod0 <- rda(df_spec_hell ~ 1, data = physical)
mod1 <- rda(df_spec_hell ~ ., data = physical)
rda_sel <- ordiR2step(mod0, scope = formula(mod1), permutations = 999)
#-> forward selection (keep variables with good explanatory power)
# stop when nothing more significant or whrn mod0 more R2 than mod1 (the full model)

# comment : inertia == variance in the data
#           constrained is explained by physical vars (vice versa for unconstrained)
# comment : rank 4 -> one var was dropped

formula(rda_sel)
colnames(physical)
# comment : we lost "Typhoon_recovery"

# plotting of the eigen results of the physical forward selection model variables
eig <- rda_sel$CCA$eig / rda_sel$tot.chi * 100
xl <- paste0("RDA1 (", round(eig[1], 1), "%)")
yl <- paste0("RDA2 (", round(eig[2], 1), "%)")
png("Lucas/physical_var.png")
plot(rda_sel, scaling = 2, type = "n", xlab = xl, ylab = yl)
points(rda_sel, display = "sites", scaling = 2, pch = 19,
       col = adjustcolor("grey40", 0.5), cex = 0.7)
# text(rda_sel, display = "species", scaling = 2, col = "firebrick", cex = 0.7)
text(rda_sel, display = "bp", scaling = 2, col = "blue", cex = 0.9)
dev.off()
# comment : Wave exposure and Light intensity truly leading
