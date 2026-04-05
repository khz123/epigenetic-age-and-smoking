# gemonic analyses

accel <- age_pred$ageAcc.Horvath  # age acceleration

pvals <- apply(beta_mat, 1, function(cpg_meth) {
  fit <- lm(accel ~ cpg_meth)
  summary(fit)$coefficients[2, 4]  # p-value for the CpG
})

results2 <- data.frame(
  CpG = rownames(beta_mat),
  pval = pvals,
  logp = -log10(pvals)
)

volcano_df <- merge(results2, coefHorvath, by.x = "CpG", by.y = "CpGmarker")

# x-axis
volcano_df$beta <- volcano_df$CoefficientTraining

library(ggplot2)
library(ggrepel)

# significance and direction thresholds
volcano_df$sig <- volcano_df$pval < 0.05 & abs(volcano_df$beta) > 0.2
volcano_df$direction <- ifelse(volcano_df$beta > 0.2 & volcano_df$pval < 0.05, "Accelerating",
                               ifelse(volcano_df$beta < -0.2 & volcano_df$pval < 0.05, "Decelerating", "Non-significant"))

# top CpGs to label
top_cpgs <- volcano_df[volcano_df$sig, ]
top_cpgs <- top_cpgs[order(top_cpgs$logp, decreasing = TRUE), ][1:10, ]

ggplot(volcano_df, aes(x = beta, y = logp, color = direction)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_text_repel(data = top_cpgs, aes(label = CpG), size = 3, max.overlaps = 15) +
  geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", color = "gray50", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50", linewidth = 0.4) +
  scale_color_manual(values = c("Accelerating" = "#e24b4a", 
                                "Decelerating" = "#378add", 
                                "Non-significant" = "#b4b2a9")) +
  labs(x = "Horvath coefficient (β)",
       y = expression(-log[10](p-value)),
       title = "CpG contributions to Horvath clock",
       color = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",
        plot.title = element_text(face = "bold", size = 13))