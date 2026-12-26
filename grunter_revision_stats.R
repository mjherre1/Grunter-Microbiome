#MJH edit Dec 2026

####### WORKFLOW IN R ########

############### Importing data & filtering #################
library(vegan)
library(ape)
library(phytools)
library(nlme)
library(lme4)
library(lmerTest)
library(multcomp)
library(MCMCglmm)
library(coda)
library(geomorph)
library(EcolUtils)


#import OTU table and metadata
OTU_table_plus_taxonomy <- read.delim("OTU_table_plus_taxonomy.tsv", check.names = FALSE,
                                      sep = "\t", quote = "", comment.char = "",
                                      stringsAsFactors = FALSE)
metadata_txt <- read.delim("grunter_metadata.tsv", check.names = FALSE, stringsAsFactors = FALSE)

#filter mock
metadata_txt <- metadata_txt[metadata_txt$Species != "mock", ]
metadata_txt$sampleid <- as.character(metadata_txt$sampleid)

#Filters all rows that contain unassigned, mitochondria, or chloroplast
#keep Bacteria
keep_asv <- !grepl("Unassigned|Mitochondria|Chloroplast", OTU_table_plus_taxonomy$Taxon) &
  grepl("d__Bacteria", OTU_table_plus_taxonomy$Taxon)

sample_ids <- intersect(metadata_txt$sampleid, names(OTU_table_plus_taxonomy))
OTU_clean <- as.matrix(OTU_table_plus_taxonomy[keep_asv, sample_ids, drop = FALSE])
storage.mode(OTU_clean) <- "double"
OTU_clean[is.na(OTU_clean)] <- 0
rownames(OTU_clean) <- as.character(OTU_table_plus_taxonomy$Row.names[keep_asv])
OTU_clean <- t(OTU_clean)
OTU_clean <- OTU_clean[, colSums(OTU_clean) > 0, drop = FALSE]

metadata_txt <- metadata_txt[match(rownames(OTU_clean), metadata_txt$sampleid), ]

#phylum names from taxonomy
tax_keep <- OTU_table_plus_taxonomy$Taxon[keep_asv]
names(tax_keep) <- as.character(OTU_table_plus_taxonomy$Row.names[keep_asv])
tax_keep <- tax_keep[colnames(OTU_clean)]
phylum <- sub("^.*p__", "", tax_keep)
phylum <- sub(";.*$", "", phylum)
phylum[!grepl("p__", tax_keep) | phylum == ""] <- "Unclassified"
names(phylum) <- colnames(OTU_clean)

#in qiime, recall chose 6700
set.seed(2026)
Rd <- 6700
rared_OTU <- as.data.frame(rrarefy.perm(OTU_clean, sample = Rd, n = 100, round.out = T))
if (is.null(rownames(rared_OTU))) rownames(rared_OTU) <- rownames(OTU_clean)
rared_OTU <- rared_OTU[rownames(OTU_clean), , drop = FALSE]

############### Alpha diversity ##############
#Shannon diversity
shannon <- as.data.frame(diversity(rared_OTU, index = "shannon"))
shannon$sampleid <- rownames(shannon)
merged_alpha <- merge(shannon, metadata_txt, by = "sampleid")
rownames(merged_alpha) <- merged_alpha$sampleid
colnames(merged_alpha)[2] <- "shannon"

#Chao1
chao1_values <- as.data.frame(t(estimateR(rared_OTU)))
chao1_values$sampleid <- rownames(chao1_values)
merged_chao <- merge(chao1_values, metadata_txt, by = "sampleid")
rownames(merged_chao) <- merged_chao$sampleid

#Set factors
merged_alpha$Diet <- factor(merged_alpha$Diet, levels = c("Carnivore", "Omnivore", "Herbivore"))
merged_alpha$GutRegion <- factor(merged_alpha$GutRegion, levels = c("Foregut", "Midgut", "Hindgut"))
merged_alpha$Species <- factor(merged_alpha$Species)
merged_alpha$Individual <- factor(merged_alpha$Individual)
merged_chao$Diet <- merged_alpha$Diet
merged_chao$GutRegion <- merged_alpha$GutRegion
merged_chao$Species <- merged_alpha$Species
merged_chao$Individual <- merged_alpha$Individual
merged_chao$chao1 <- merged_chao$S.chao1

############### Relative abundance and unique ASVs #################
#relative abundance by species and gut region
rel <- OTU_clean / rowSums(OTU_clean)
phylum_rel <- sapply(split(seq_along(phylum), phylum), function(idx) {
  rowSums(rel[, idx, drop = FALSE])
})
phylum_rel <- as.data.frame(phylum_rel)
phylum_rel$Species <- metadata_txt$Species
phylum_rel$GutRegion <- metadata_txt$GutRegion
abund_mean <- aggregate(. ~ Species + GutRegion, data = phylum_rel, FUN = mean)
bac_col <- if ("Firmicutes" %in% names(abund_mean)) "Firmicutes" else "Bacillota"
fus_col <- if ("Fusobacteriota" %in% names(abund_mean)) "Fusobacteriota" else "Fusobacteria"
abund_out <- abund_mean[, c("Species", "GutRegion", bac_col, fus_col)]
names(abund_out)[3:4] <- c("Bacillota", "Fusobacteriota")
abund_out$Bacillota <- abund_out$Bacillota * 100
abund_out$Fusobacteriota <- abund_out$Fusobacteriota * 100
print(abund_out)

#unique and shared ASVs by gut region
for (sp in unique(metadata_txt$Species)) {
  fg <- colnames(OTU_clean)[colSums(OTU_clean[metadata_txt$Species == sp & metadata_txt$GutRegion == "Foregut", , drop = FALSE]) > 0]
  mg <- colnames(OTU_clean)[colSums(OTU_clean[metadata_txt$Species == sp & metadata_txt$GutRegion == "Midgut", , drop = FALSE]) > 0]
  hg <- colnames(OTU_clean)[colSums(OTU_clean[metadata_txt$Species == sp & metadata_txt$GutRegion == "Hindgut", , drop = FALSE]) > 0]
  cat(sp, " Foregut ", length(setdiff(fg, union(mg, hg))),
      " Midgut ", length(setdiff(mg, union(fg, hg))),
      " Hindgut ", length(setdiff(hg, union(fg, mg))),
      " shared ", length(Reduce(intersect, list(fg, mg, hg))), "\n")
}

############### ANOVA and Tukey #################
#Shannon
aov_shannon <- aov(shannon ~ Diet + GutRegion + Species, data = merged_alpha)
summary(aov_shannon)
TukeyHSD(aov(shannon ~ Diet, data = merged_alpha))
TukeyHSD(aov(shannon ~ GutRegion, data = merged_alpha))

#Chao1
aov_chao <- aov(chao1 ~ Diet + GutRegion + Species, data = merged_chao)
summary(aov_chao)
TukeyHSD(aov(chao1 ~ Diet, data = merged_chao))
TukeyHSD(aov(chao1 ~ GutRegion, data = merged_chao))

############### Mixed models #################
#fish identity as a random effect
lmm_shannon <- lmer(shannon ~ Diet + GutRegion + (1 | Individual), data = merged_alpha, REML = TRUE,
                    control = lmerControl(optimizer = "bobyqa"))
summary(lmm_shannon)
anova(lmm_shannon, type = 2, ddf = "Kenward-Roger")
summary(glht(lmm_shannon, linfct = mcp(Diet = "Tukey")))
summary(glht(lmm_shannon, linfct = mcp(GutRegion = "Tukey")))

lmm_chao <- lmer(chao1 ~ Diet + GutRegion + (1 | Individual), data = merged_chao, REML = TRUE,
                 control = lmerControl(optimizer = "bobyqa"))
summary(lmm_chao)
anova(lmm_chao, type = 2, ddf = "Kenward-Roger")
summary(glht(lmm_chao, linfct = mcp(Diet = "Tukey")))
summary(glht(lmm_chao, linfct = mcp(GutRegion = "Tukey")))

############### PERMANOVA #################
rared_OTU$sampleid <- rownames(rared_OTU)
OTU_plus_metadata <- merge(rared_OTU, metadata_txt, by = "sampleid")
rownames(OTU_plus_metadata) <- OTU_plus_metadata$sampleid
rared_OTU$sampleid <- NULL
OTU_plus_metadata$sampleid <- NULL
OTU_plus_metadata <- OTU_plus_metadata[rownames(rared_OTU), ]
OTU_plus_metadata$Diet <- factor(OTU_plus_metadata$Diet, levels = c("Carnivore", "Omnivore", "Herbivore"))
OTU_plus_metadata$GutRegion <- factor(OTU_plus_metadata$GutRegion, levels = c("Foregut", "Midgut", "Hindgut"))
OTU_plus_metadata$Individual <- factor(OTU_plus_metadata$Individual)

#Adonis is permanova
set.seed(2026)
adonis2(
  rared_OTU ~ Diet + GutRegion + Species,
  data = OTU_plus_metadata,
  permutations = 999,
  method = "bray",
  by = "terms"
)

#permutations within fish for gut region
set.seed(2026)
adonis2(
  rared_OTU ~ GutRegion,
  data = OTU_plus_metadata,
  permutations = how(nperm = 999, blocks = OTU_plus_metadata$Individual),
  method = "bray",
  by = "terms"
)

#whole fish permuted for diet and species
fish_how <- how(
  nperm = 999,
  within = Within(type = "none"),
  plots = Plots(strata = OTU_plus_metadata$Individual, type = "free")
)
set.seed(2026)
adonis2(
  rared_OTU ~ Diet,
  data = OTU_plus_metadata,
  permutations = fish_how,
  method = "bray",
  by = "terms"
)
set.seed(2026)
adonis2(
  rared_OTU ~ Species,
  data = OTU_plus_metadata,
  permutations = fish_how,
  method = "bray",
  by = "terms"
)

############### NMDS #################
set.seed(2026)
nmds <- metaMDS(rared_OTU, distance = "bray", k = 2, trymax = 50, autotransform = TRUE)
nmds$stress
merged_alpha$MDS1 <- nmds$points[rownames(merged_alpha), 1]
merged_alpha$MDS2 <- nmds$points[rownames(merged_alpha), 2]
merged_chao$MDS1 <- merged_alpha$MDS1
merged_chao$MDS2 <- merged_alpha$MDS2

############### Phylogenetic tree #################

#phylogenetic tree (newick format)
tree <- read.tree("E-PGLS/Terapontoidei_CON_TREE.nwk")

species_in_data <- unique(as.character(merged_alpha$Species))
missing_species <- setdiff(species_in_data, tree$tip.label)
missing_species

#Prune the tree to keep only species present in the data
tree.pruned <- keep.tip(tree, species_in_data)
tree.pruned <- multi2di(tree.pruned)
if (!is.ultrametric(tree.pruned)) {
  tree.pruned <- force.ultrametric(tree.pruned, method = "extend")
}

merged_alpha$Species <- factor(merged_alpha$Species, levels = tree.pruned$tip.label)
merged_chao$Species <- factor(merged_chao$Species, levels = tree.pruned$tip.label)
merged_alpha <- merged_alpha[order(match(merged_alpha$Species, tree.pruned$tip.label)), ]
merged_chao <- merged_chao[order(match(merged_chao$Species, tree.pruned$tip.label)), ]

############### Phylogenetic signal and model comparison #################
#species means
species_mean_shannon <- aggregate(shannon ~ Species, data = merged_alpha, FUN = mean)
rownames(species_mean_shannon) <- species_mean_shannon$Species
species_mean_chao <- aggregate(chao1 ~ Species, data = merged_chao, FUN = mean)
rownames(species_mean_chao) <- species_mean_chao$Species
species_mean_mds1 <- aggregate(MDS1 ~ Species, data = merged_alpha, FUN = mean)
rownames(species_mean_mds1) <- species_mean_mds1$Species
species_mean_mds2 <- aggregate(MDS2 ~ Species, data = merged_alpha, FUN = mean)
rownames(species_mean_mds2) <- species_mean_mds2$Species

#Pagel lambda
phylosig(tree.pruned, setNames(species_mean_shannon$shannon, species_mean_shannon$Species), method = "lambda", test = TRUE)
phylosig(tree.pruned, setNames(species_mean_chao$chao1, species_mean_chao$Species), method = "lambda", test = TRUE)
phylosig(tree.pruned, setNames(species_mean_mds1$MDS1, species_mean_mds1$Species), method = "lambda", test = TRUE)
phylosig(tree.pruned, setNames(species_mean_mds2$MDS2, species_mean_mds2$Species), method = "lambda", test = TRUE)

#OLS, BM, and OU on Shannon
bm_lambda0 <- corPagel(value = 0, phy = tree.pruned, fixed = TRUE)
ols_shannon <- gls(shannon ~ 1, data = species_mean_shannon, correlation = bm_lambda0, method = "ML")
summary(ols_shannon)
bm_cor <- corBrownian(phy = tree.pruned)
ou_cor <- corMartins(1, phy = tree.pruned)
bm_shannon <- gls(shannon ~ 1, data = species_mean_shannon, correlation = bm_cor, method = "ML")
summary(bm_shannon)
ou_shannon <- gls(shannon ~ 1, data = species_mean_shannon, correlation = ou_cor, method = "ML")
summary(ou_shannon)
AIC(ols_shannon, bm_shannon, ou_shannon)

#OLS, BM, and OU on Chao1
ols_chao <- gls(chao1 ~ 1, data = species_mean_chao, correlation = bm_lambda0, method = "ML")
summary(ols_chao)
bm_chao <- gls(chao1 ~ 1, data = species_mean_chao, correlation = bm_cor, method = "ML")
summary(bm_chao)
ou_chao <- gls(chao1 ~ 1, data = species_mean_chao, correlation = ou_cor, method = "ML")
summary(ou_chao)
AIC(ols_chao, bm_chao, ou_chao)

#OLS, BM, and OU on MDS1
ols_mds1 <- gls(MDS1 ~ 1, data = species_mean_mds1, correlation = bm_lambda0, method = "ML")
summary(ols_mds1)
bm_mds1 <- gls(MDS1 ~ 1, data = species_mean_mds1, correlation = bm_cor, method = "ML")
summary(bm_mds1)
ou_mds1 <- gls(MDS1 ~ 1, data = species_mean_mds1, correlation = ou_cor, method = "ML")
summary(ou_mds1)
AIC(ols_mds1, bm_mds1, ou_mds1)

#OLS, BM, and OU on MDS2
ols_mds2 <- gls(MDS2 ~ 1, data = species_mean_mds2, correlation = bm_lambda0, method = "ML")
summary(ols_mds2)
bm_mds2 <- gls(MDS2 ~ 1, data = species_mean_mds2, correlation = bm_cor, method = "ML")
summary(bm_mds2)
ou_mds2 <- gls(MDS2 ~ 1, data = species_mean_mds2, correlation = ou_cor, method = "ML")
summary(ou_mds2)
AIC(ols_mds2, bm_mds2, ou_mds2)

#AIC weights
n <- nrow(species_mean_shannon)
aic_tab <- AIC(ols_shannon, bm_shannon, ou_shannon)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n - aic_tab$df - 1)
delta_aic <- aic_tab$AIC - min(aic_tab$AIC)
aic_tab$weight_AIC <- exp(-0.5 * delta_aic) / sum(exp(-0.5 * delta_aic))
delta_aicc <- aic_tab$AICc - min(aic_tab$AICc)
aic_tab$weight_AICc <- exp(-0.5 * delta_aicc) / sum(exp(-0.5 * delta_aicc))
aic_tab

aic_tab <- AIC(ols_chao, bm_chao, ou_chao)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n - aic_tab$df - 1)
delta_aic <- aic_tab$AIC - min(aic_tab$AIC)
aic_tab$weight_AIC <- exp(-0.5 * delta_aic) / sum(exp(-0.5 * delta_aic))
delta_aicc <- aic_tab$AICc - min(aic_tab$AICc)
aic_tab$weight_AICc <- exp(-0.5 * delta_aicc) / sum(exp(-0.5 * delta_aicc))
aic_tab

aic_tab <- AIC(ols_mds1, bm_mds1, ou_mds1)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n - aic_tab$df - 1)
delta_aic <- aic_tab$AIC - min(aic_tab$AIC)
aic_tab$weight_AIC <- exp(-0.5 * delta_aic) / sum(exp(-0.5 * delta_aic))
delta_aicc <- aic_tab$AICc - min(aic_tab$AICc)
aic_tab$weight_AICc <- exp(-0.5 * delta_aicc) / sum(exp(-0.5 * delta_aicc))
aic_tab

aic_tab <- AIC(ols_mds2, bm_mds2, ou_mds2)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n - aic_tab$df - 1)
delta_aic <- aic_tab$AIC - min(aic_tab$AIC)
aic_tab$weight_AIC <- exp(-0.5 * delta_aic) / sum(exp(-0.5 * delta_aic))
delta_aicc <- aic_tab$AICc - min(aic_tab$AICc)
aic_tab$weight_AICc <- exp(-0.5 * delta_aicc) / sum(exp(-0.5 * delta_aicc))
aic_tab

############### MCMCglmm #################
prior <- list(
  R = list(V = 1, nu = 0.002),
  G = list(G1 = list(V = 1, nu = 0.002),
           G2 = list(V = 1, nu = 0.002),
           G3 = list(V = 1, nu = 0.002))
)

merged_alpha$phylo <- merged_alpha$Species
merged_chao$phylo <- merged_chao$Species
Ainv <- inverseA(tree.pruned, nodes = "TIPS", scale = TRUE)$Ainv

set.seed(2026)
mcmc_shannon <- MCMCglmm(shannon ~ Diet + GutRegion,
                         random = ~ phylo + Species + Individual,
                         ginverse = list(phylo = Ainv),
                         data = merged_alpha, prior = prior, family = "gaussian",
                         nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_shannon)
effectiveSize(mcmc_shannon$VCV)
heidel.diag(mcmc_shannon$VCV)

set.seed(2026)
mcmc_chao <- MCMCglmm(chao1 ~ Diet + GutRegion,
                      random = ~ phylo + Species + Individual,
                      ginverse = list(phylo = Ainv),
                      data = merged_chao, prior = prior, family = "gaussian",
                      nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_chao)
effectiveSize(mcmc_chao$VCV)
heidel.diag(mcmc_chao$VCV)

set.seed(2026)
mcmc_mds1 <- MCMCglmm(MDS1 ~ Diet + GutRegion,
                      random = ~ phylo + Species + Individual,
                      ginverse = list(phylo = Ainv),
                      data = merged_alpha, prior = prior, family = "gaussian",
                      nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_mds1)
effectiveSize(mcmc_mds1$VCV)
heidel.diag(mcmc_mds1$VCV)

set.seed(2026)
mcmc_mds2 <- MCMCglmm(MDS2 ~ Diet + GutRegion,
                      random = ~ phylo + Species + Individual,
                      ginverse = list(phylo = Ainv),
                      data = merged_alpha, prior = prior, family = "gaussian",
                      nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_mds2)
effectiveSize(mcmc_mds2$VCV)
heidel.diag(mcmc_mds2$VCV)

############### E-PGLS #################
#extended.pgls in geomorph package
Y <- as.matrix(merged_alpha$shannon)
set.seed(2026)
epgls_fit_dietgut_additive_shannon <- extended.pgls(f1 = Y ~ Diet + GutRegion,
                                      data = merged_alpha,
                                      phy = tree.pruned,
                                      species = "Species",
                                      lambda = 1,
                                      iter = 999)
summary(epgls_fit_dietgut_additive_shannon)
anova(epgls_fit_dietgut_additive_shannon)

Y <- as.matrix(merged_chao$chao1)
set.seed(2026)
epgls_fit_dietgut_additive_chao <- extended.pgls(f1 = Y ~ Diet + GutRegion,
                                      data = merged_chao,
                                      phy = tree.pruned,
                                      species = "Species",
                                      lambda = 1,
                                      iter = 999)
summary(epgls_fit_dietgut_additive_chao)
anova(epgls_fit_dietgut_additive_chao)

Y_beta <- cbind(merged_alpha$MDS1, merged_alpha$MDS2)
set.seed(2026)
epgls_fit_dietgut_additive <- extended.pgls(f1 = Y_beta ~ Diet + GutRegion,
                                      data = merged_alpha,
                                      phy = tree.pruned,
                                      species = "Species",
                                      lambda = 1,
                                      iter = 999)
fit_beta_m_diet_gutregion <- manova.update(epgls_fit_dietgut_additive)
manova_results_diet_gutregion <- summary(fit_beta_m_diet_gutregion, test = "Wilks")
print(manova_results_diet_gutregion)

############### Without Kuhlia rupestris #################
merged_alpha_nk <- merged_alpha[merged_alpha$Species != "Kuhlia_rupestris", ]
merged_chao_nk <- merged_chao[merged_chao$Species != "Kuhlia_rupestris", ]
merged_alpha_nk <- droplevels(merged_alpha_nk)
merged_chao_nk <- droplevels(merged_chao_nk)
rared_OTU_nk <- rared_OTU[rownames(merged_alpha_nk), , drop = FALSE]
OTU_plus_metadata_nk <- OTU_plus_metadata[rownames(merged_alpha_nk), ]
OTU_plus_metadata_nk <- droplevels(OTU_plus_metadata_nk)

#Shannon
aov_shannon_nk <- aov(shannon ~ Diet + GutRegion + Species, data = merged_alpha_nk)
summary(aov_shannon_nk)
TukeyHSD(aov(shannon ~ Diet, data = merged_alpha_nk))
TukeyHSD(aov(shannon ~ GutRegion, data = merged_alpha_nk))

#Chao1
aov_chao_nk <- aov(chao1 ~ Diet + GutRegion + Species, data = merged_chao_nk)
summary(aov_chao_nk)
TukeyHSD(aov(chao1 ~ Diet, data = merged_chao_nk))
TukeyHSD(aov(chao1 ~ GutRegion, data = merged_chao_nk))

#mixed models
lmm_shannon_nk <- lmer(shannon ~ Diet + GutRegion + (1 | Individual), data = merged_alpha_nk, REML = TRUE,
                       control = lmerControl(optimizer = "bobyqa"))
summary(lmm_shannon_nk)
anova(lmm_shannon_nk, type = 2, ddf = "Kenward-Roger")
summary(glht(lmm_shannon_nk, linfct = mcp(Diet = "Tukey")))
summary(glht(lmm_shannon_nk, linfct = mcp(GutRegion = "Tukey")))

lmm_chao_nk <- lmer(chao1 ~ Diet + GutRegion + (1 | Individual), data = merged_chao_nk, REML = TRUE,
                    control = lmerControl(optimizer = "bobyqa"))
summary(lmm_chao_nk)
anova(lmm_chao_nk, type = 2, ddf = "Kenward-Roger")
summary(glht(lmm_chao_nk, linfct = mcp(Diet = "Tukey")))
summary(glht(lmm_chao_nk, linfct = mcp(GutRegion = "Tukey")))

#PERMANOVA
set.seed(2026)
adonis2(
  rared_OTU_nk ~ Diet + GutRegion + Species,
  data = OTU_plus_metadata_nk,
  permutations = 999,
  method = "bray",
  by = "terms"
)
set.seed(2026)
adonis2(
  rared_OTU_nk ~ GutRegion,
  data = OTU_plus_metadata_nk,
  permutations = how(nperm = 999, blocks = OTU_plus_metadata_nk$Individual),
  method = "bray",
  by = "terms"
)
fish_how_nk <- how(
  nperm = 999,
  within = Within(type = "none"),
  plots = Plots(strata = OTU_plus_metadata_nk$Individual, type = "free")
)
set.seed(2026)
adonis2(
  rared_OTU_nk ~ Diet,
  data = OTU_plus_metadata_nk,
  permutations = fish_how_nk,
  method = "bray",
  by = "terms"
)
set.seed(2026)
adonis2(
  rared_OTU_nk ~ Species,
  data = OTU_plus_metadata_nk,
  permutations = fish_how_nk,
  method = "bray",
  by = "terms"
)

#NMDS
set.seed(2026)
nmds_nk <- metaMDS(rared_OTU_nk, distance = "bray", k = 2, trymax = 50, autotransform = TRUE)
nmds_nk$stress
merged_alpha_nk$MDS1 <- nmds_nk$points[rownames(merged_alpha_nk), 1]
merged_alpha_nk$MDS2 <- nmds_nk$points[rownames(merged_alpha_nk), 2]
merged_chao_nk$MDS1 <- merged_alpha_nk$MDS1
merged_chao_nk$MDS2 <- merged_alpha_nk$MDS2

#prune tree
species_in_data_nk <- unique(as.character(merged_alpha_nk$Species))
tree.pruned_nk <- keep.tip(tree, species_in_data_nk)
tree.pruned_nk <- multi2di(tree.pruned_nk)
if (!is.ultrametric(tree.pruned_nk)) {
  tree.pruned_nk <- force.ultrametric(tree.pruned_nk, method = "extend")
}
merged_alpha_nk$Species <- factor(merged_alpha_nk$Species, levels = tree.pruned_nk$tip.label)
merged_chao_nk$Species <- factor(merged_chao_nk$Species, levels = tree.pruned_nk$tip.label)

#species means
species_mean_shannon_nk <- aggregate(shannon ~ Species, data = merged_alpha_nk, FUN = mean)
rownames(species_mean_shannon_nk) <- species_mean_shannon_nk$Species
species_mean_chao_nk <- aggregate(chao1 ~ Species, data = merged_chao_nk, FUN = mean)
rownames(species_mean_chao_nk) <- species_mean_chao_nk$Species
species_mean_mds1_nk <- aggregate(MDS1 ~ Species, data = merged_alpha_nk, FUN = mean)
rownames(species_mean_mds1_nk) <- species_mean_mds1_nk$Species
species_mean_mds2_nk <- aggregate(MDS2 ~ Species, data = merged_alpha_nk, FUN = mean)
rownames(species_mean_mds2_nk) <- species_mean_mds2_nk$Species

phylosig(tree.pruned_nk, setNames(species_mean_shannon_nk$shannon, species_mean_shannon_nk$Species), method = "lambda", test = TRUE)
phylosig(tree.pruned_nk, setNames(species_mean_chao_nk$chao1, species_mean_chao_nk$Species), method = "lambda", test = TRUE)
phylosig(tree.pruned_nk, setNames(species_mean_mds1_nk$MDS1, species_mean_mds1_nk$Species), method = "lambda", test = TRUE)
phylosig(tree.pruned_nk, setNames(species_mean_mds2_nk$MDS2, species_mean_mds2_nk$Species), method = "lambda", test = TRUE)

bm_lambda0_nk <- corPagel(value = 0, phy = tree.pruned_nk, fixed = TRUE)
bm_cor_nk <- corBrownian(phy = tree.pruned_nk)
ou_cor_nk <- corMartins(1, phy = tree.pruned_nk)

ols_shannon_nk <- gls(shannon ~ 1, data = species_mean_shannon_nk, correlation = bm_lambda0_nk, method = "ML")
bm_shannon_nk <- gls(shannon ~ 1, data = species_mean_shannon_nk, correlation = bm_cor_nk, method = "ML")
ou_shannon_nk <- gls(shannon ~ 1, data = species_mean_shannon_nk, correlation = ou_cor_nk, method = "ML")
n_nk <- nrow(species_mean_shannon_nk)
aic_tab <- AIC(ols_shannon_nk, bm_shannon_nk, ou_shannon_nk)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n_nk - aic_tab$df - 1)
aic_tab

ols_chao_nk <- gls(chao1 ~ 1, data = species_mean_chao_nk, correlation = bm_lambda0_nk, method = "ML")
bm_chao_nk <- gls(chao1 ~ 1, data = species_mean_chao_nk, correlation = bm_cor_nk, method = "ML")
ou_chao_nk <- gls(chao1 ~ 1, data = species_mean_chao_nk, correlation = ou_cor_nk, method = "ML")
aic_tab <- AIC(ols_chao_nk, bm_chao_nk, ou_chao_nk)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n_nk - aic_tab$df - 1)
aic_tab

ols_mds1_nk <- gls(MDS1 ~ 1, data = species_mean_mds1_nk, correlation = bm_lambda0_nk, method = "ML")
bm_mds1_nk <- gls(MDS1 ~ 1, data = species_mean_mds1_nk, correlation = bm_cor_nk, method = "ML")
ou_mds1_nk <- gls(MDS1 ~ 1, data = species_mean_mds1_nk, correlation = ou_cor_nk, method = "ML")
aic_tab <- AIC(ols_mds1_nk, bm_mds1_nk, ou_mds1_nk)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n_nk - aic_tab$df - 1)
aic_tab

ols_mds2_nk <- gls(MDS2 ~ 1, data = species_mean_mds2_nk, correlation = bm_lambda0_nk, method = "ML")
bm_mds2_nk <- gls(MDS2 ~ 1, data = species_mean_mds2_nk, correlation = bm_cor_nk, method = "ML")
ou_mds2_nk <- gls(MDS2 ~ 1, data = species_mean_mds2_nk, correlation = ou_cor_nk, method = "ML")
aic_tab <- AIC(ols_mds2_nk, bm_mds2_nk, ou_mds2_nk)
aic_tab$AICc <- aic_tab$AIC + (2 * aic_tab$df * (aic_tab$df + 1)) / (n_nk - aic_tab$df - 1)
aic_tab

#MCMCglmm
merged_alpha_nk$phylo <- merged_alpha_nk$Species
merged_chao_nk$phylo <- merged_chao_nk$Species
Ainv_nk <- inverseA(tree.pruned_nk, nodes = "TIPS", scale = TRUE)$Ainv

set.seed(2026)
mcmc_shannon_nk <- MCMCglmm(shannon ~ Diet + GutRegion,
                            random = ~ phylo + Species + Individual,
                            ginverse = list(phylo = Ainv_nk),
                            data = merged_alpha_nk, prior = prior, family = "gaussian",
                            nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_shannon_nk)

set.seed(2026)
mcmc_chao_nk <- MCMCglmm(chao1 ~ Diet + GutRegion,
                         random = ~ phylo + Species + Individual,
                         ginverse = list(phylo = Ainv_nk),
                         data = merged_chao_nk, prior = prior, family = "gaussian",
                         nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_chao_nk)

set.seed(2026)
mcmc_mds1_nk <- MCMCglmm(MDS1 ~ Diet + GutRegion,
                         random = ~ phylo + Species + Individual,
                         ginverse = list(phylo = Ainv_nk),
                         data = merged_alpha_nk, prior = prior, family = "gaussian",
                         nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_mds1_nk)

set.seed(2026)
mcmc_mds2_nk <- MCMCglmm(MDS2 ~ Diet + GutRegion,
                         random = ~ phylo + Species + Individual,
                         ginverse = list(phylo = Ainv_nk),
                         data = merged_alpha_nk, prior = prior, family = "gaussian",
                         nitt = 210000, burnin = 10000, thin = 100, verbose = FALSE)
summary(mcmc_mds2_nk)

#E-PGLS
Y <- as.matrix(merged_alpha_nk$shannon)
set.seed(2026)
epgls_shannon_nk <- extended.pgls(f1 = Y ~ Diet + GutRegion,
                                  data = merged_alpha_nk,
                                  phy = tree.pruned_nk,
                                  species = "Species",
                                  lambda = 1,
                                  iter = 999)
summary(epgls_shannon_nk)
anova(epgls_shannon_nk)

Y <- as.matrix(merged_chao_nk$chao1)
set.seed(2026)
epgls_chao_nk <- extended.pgls(f1 = Y ~ Diet + GutRegion,
                               data = merged_chao_nk,
                               phy = tree.pruned_nk,
                               species = "Species",
                               lambda = 1,
                               iter = 999)
summary(epgls_chao_nk)
anova(epgls_chao_nk)

Y_beta <- cbind(merged_alpha_nk$MDS1, merged_alpha_nk$MDS2)
set.seed(2026)
epgls_beta_nk <- extended.pgls(f1 = Y_beta ~ Diet + GutRegion,
                               data = merged_alpha_nk,
                               phy = tree.pruned_nk,
                               species = "Species",
                               lambda = 1,
                               iter = 999)
print(summary(manova.update(epgls_beta_nk), test = "Wilks"))
