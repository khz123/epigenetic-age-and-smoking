# genomics analyses

# load libraries
library(ggplot2)
library(ggrepel)

# SKIN HORVATH ----------------------------------------------

# get data ready 
accel <- age_pred$ageAcc2.Hovarth2  # age acceleration
beta_mat_clean <- beta_mat[, -1] # drop the first column (ids)
all(colnames(beta_mat_clean) == age_pred$id)  # should be TRUE

# get the p-values
pvals <- apply(beta_mat_clean, 1, function(cpg_meth) {
  fit <- lm(accel ~ cpg_meth)
  summary(fit)$coefficients[2, 4]  # p-value for the CpG
})

# correction - choosing to use BH since Bonferroni too conservative
# pvals_bonf <- p.adjust(pvals, method = "bonferroni")
pval_fdr <- p.adjust(pvals, method = "BH")

results2 <- data.frame(
  CpG = beta_mat$CpG,
  pval = pvals,
  logp = -log10(pvals),
  pval_adj = pval_fdr,
  logp_adj = -log10(pval_fdr)
)

# merge dataset
volcano_df <- merge(results2, coefSkin, by.x = "CpG", by.y = "CpGmarker")

# x-axis
volcano_df$beta <- volcano_df$CoefficientTraining


# set significance and direction thresholds
volcano_df$sig <- volcano_df$pval_adj < 0.05 & abs(volcano_df$beta) > 0.2
volcano_df$direction <- ifelse(
  volcano_df$beta > 0.2 & volcano_df$pval_adj < 0.05, "Accelerating",
  ifelse(volcano_df$beta < -0.2 & volcano_df$pval_adj < 0.05, "Decelerating", 
         "Non-significant")
  )


# top CpGs for labeling
top_cpgs <- volcano_df[volcano_df$sig, ]
top_cpgs10 <- top_cpgs[order(top_cpgs$logp_adj, decreasing = TRUE), ][1:10, ]


# plot
ggplot(volcano_df, aes(x = beta, y = logp_adj, color = direction)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_text_repel(data = top_cpgs10, aes(label = CpG), size = 3, 
                  max.overlaps = 15) +
  geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", 
             color = "gray50", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
             color = "gray50", linewidth = 0.4) +
  scale_color_manual(values = c("Accelerating" = "#e24b4a", 
                                "Decelerating" = "#378add", 
                                "Non-significant" = "#b4b2a9")) +
  labs(x = "Horvath2 coefficient (β)",
       y = expression(-log[10](p-value)),
       title = "CpG contributions to Horvath2 clock",
       # subtitle = "FDR (Benjamini-Hochberg) correction used",
       color = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top",
        plot.title = element_text(face = "bold", size = 13))

# LEVINE (PHENOAGE) ----------------------------------------------
# get data ready 
accel <- age_pred$ageAcc2.Levine  # age acceleration
beta_mat_clean <- beta_mat[, -1] # drop the first column (ids)
all(colnames(beta_mat_clean) == age_pred$id)  # should be TRUE

# get the p-values
pvals <- apply(beta_mat_clean, 1, function(cpg_meth) {
  fit <- lm(accel ~ cpg_meth)
  summary(fit)$coefficients[2, 4]  # p-value for the CpG
})

# correction - choosing to use BH since Bonferroni too conservative
# pvals_bonf <- p.adjust(pvals, method = "bonferroni")
pval_fdr <- p.adjust(pvals, method = "BH")

results2 <- data.frame(
  CpG = beta_mat$CpG,
  pval = pvals,
  logp = -log10(pvals),
  pval_adj = pval_fdr,
  logp_adj = -log10(pval_fdr)
)

# merge dataset
volcano_df <- merge(results2, coefLevine, by.x = "CpG", by.y = "CpGmarker")

# x-axis
volcano_df$beta <- volcano_df$CoefficientTraining


# set significance and direction thresholds
volcano_df$sig <- volcano_df$pval_adj < 0.05 & abs(volcano_df$beta) > 0.2
volcano_df$direction <- ifelse(
  volcano_df$beta > 0.2 & volcano_df$pval_adj < 0.05, "Accelerating",
  ifelse(volcano_df$beta < -0.2 & volcano_df$pval_adj < 0.05, "Decelerating", 
         "Non-significant")
)


# top CpGs for labeling
top_cpgs <- volcano_df[volcano_df$sig, ]
top_cpgs10 <- top_cpgs[order(top_cpgs$logp_adj, decreasing = TRUE), ][1:10, ]


# plot
volcano_plot <- ggplot(volcano_df, aes(x = beta, y = logp_adj, color = direction)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_text_repel(data = top_cpgs10, aes(label = CpG), size = 3, 
                  max.overlaps = 15) +
  geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", 
             color = "gray50", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
             color = "gray50", linewidth = 0.4) +
  scale_color_manual(values = c("Accelerating" = "#e24b4a", 
                                "Decelerating" = "#378add", 
                                "Non-significant" = "#b4b2a9")) +
  labs(x = "Levine coefficient",
       y = expression(-log[10](p-value)),
       title = "CpG contributions to Levine's clock",
       # subtitle = "FDR (Benjamini-Hochberg) correction used",
       color = NULL) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top",
        plot.title = element_text(face = "bold", size = 13))


saveRDS(volcano_plot, file = here::here("FinalProject/Output/rds/volcano_plot.rds"))
ggsave(file = here::here("FinalProject/Output/pngs/volcano_plot.png"), 
       plot = volcano_plot)

# INFORMATION ABOUT THE CPGs ----------------------------------------------

library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
anno <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)

top_cpgs_annot <- volcano_df %>%
  arrange(pval_adj) %>%
  filter(sig == TRUE) %>%
  head(20) %>%
  merge(., 
        as.data.frame(anno)[, c("Name", "UCSC_RefGene_Name", "chr", 
                                "pos", "Relation_to_Island")],
        by.x = "CpG", by.y = "Name")
