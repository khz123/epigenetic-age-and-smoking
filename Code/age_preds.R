# Final Project Analysis - Age Prediction Analysis

# libraries
library(methylclockData)
library(methylclock)
library(tidyverse)
library(tibble)
library(ggpmisc) # for changing figure annotations

# load data
here::i_am("FinalProject/Code/age_preds.R")
load(here::here("FinalProject/Data/GSE50660_Processed.RData"))


# 1. align data -------------------------------------------------
beta_mat <- rownames_to_column(as.data.frame(methy), var = "CpG")
meta <- rownames_to_column(pheno, var = "sample_id")
# technically already saved under GEO Accession

# should get 464
common_ids <- intersect(colnames(beta_mat), meta$sample_id)

# align columns
# order <- beta_mat[, common_ids, drop = FALSE]
meta <- meta %>% filter(sample_id %in% common_ids)
meta <- meta %>% arrange(match(sample_id, colnames(beta_mat)))

# 2. inspect probe coverage ---------------------------------------
check <- checkClocks(beta_mat)

# 3. run DNAmAge ------------------------------------------------
# default threshold is 80% present (or 20% missing)
age_pred <- DNAmAge(beta_mat, 
                    age = as.numeric(meta$`age:ch1`), 
                    cell.count = FALSE) # all from whole blood

# 4. merge output ----------------------------------------------
results <- meta %>%
  left_join(age_pred, by = c("sample_id" = "id"))

# 5. inspect one clock ----------------------------------------------
plotDNAmAge(x = age_pred$Horvath, y = as.numeric(meta$`age:ch1`),
            tit = "Horvath DNAm age") +
  stat_poly_eq(
    aes(label = paste(..eq.label.., ..rr.label.., sep = "~~~")),
    formula  = y ~ x,
    parse    = TRUE,
    label.x  = "left",    # or a value like 0.05
    label.y  = 0.95,      # move up (0 = bottom, 1 = top)
    vstep    = 0.08       # increase gap between equation and R² lines
  ) +
  scale_y_continuous(limits = c(35, 80)) +
  scale_x_continuous(limits = c(35, 80)) +
  theme_bw()


# 6. examine an age-acceleration variable returned by the package
ggplot(results, aes(x = ageAcc.Horvath)) +
  geom_histogram(bins = 30) +
  theme_classic(base_size = 14)


save(age_pred, annot, beta_mat, check, meta, 
     file = here::here("FinalProject/Data/clock_preds.RData"))

save(coefBLUP, coefEN, coefHannum, coefHorvath, coefLevine, coefPedBE,
     coefSkin, coefTL, coefWu,
     file = here::here("FinalProject/Data/clock_coefs.RData"))


