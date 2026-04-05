# choosing a few clocks to move forward with analysis

# libraries
library(methylclockData)
library(methylclock)
library(tidyverse)
library(tibble)
library(ggpmisc) # for changing figure annotations

# load data
here::i_am("FinalProject/Code/choose_clock.R")
load(here::here("FinalProject/Data/GSE50660_Processed.RData"))


# 7. quick comparison of clocks
plotCorClocks(age_pred)
# not ideal figure to use, but good to see which ones you want to look at 

results %>%
  summarise(
    cor_horvath = cor(age, Horvath, use = "complete.obs"),
    cor_levine  = cor(age, Levine, use = "complete.obs"),
    cor_wu      = cor(age, Wu, use = "complete.obs")
  )

residuals <- resid(lm(age_pred$Horvath ~ as.numeric(meta$`age:ch1`)))