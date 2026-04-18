# choosing a few clocks to move forward with analysis

# libraries
library(methylclock)
library(tidyverse)
library(tibble)
library(ggpmisc) # for changing figure annotations
library(gt)
library(gtsummary)
library(webshot2)

# load data
here::i_am("FinalProject/Code/choose_clock.R")
load(here::here("FinalProject/Data/GSE50660_Processed.RData"))
load(here::here("FinalProject/Data/clock_preds.RData"))
load(here::here("FinalProject/Data/pred_results.RData"))


# DEMOGRAPHICS

names(results)[names(results) == "gender:ch1"] <- "gender"
names(results)[names(results) == "smoking (0, 1 and 2, which represent never, former and current smokers):ch1"] <- "smoking_status"

demo <- results %>%
  mutate(smoking_status = relevel(factor(smoking_status, 
                                           labels = c("Never", "Former", "Current")), 
                                    ref = "Never")) %>%
  select(age, gender, smoking_status) %>%
  tbl_summary(
    by = smoking_status,
    label = list(
      age = "Age",
      gender = "Gender"
    ),
    statistic = list(all_continuous() ~ "{mean} ({sd})",
                     all_categorical() ~ "{n} ({p}%)"),  # missing ) here
    digits = list(all_continuous() ~ 2,
                  all_categorical() ~ 0)
  ) %>%
  add_p() %>%
  add_overall()

saveRDS(demo, file = here::here("FinalProject/Output/rds/demo_table.rds"))


# FIGURE FOR COMPARISON ----------------------------------------------

# plotCorClocks(age_pred)

# better visualization - following plotCorClocks() internals
clocks <- c("BLUP", "EN", "skinHorvath", "Hannum", "Horvath", "Levine")

res <- methylclock:::getNClockstoPlot(clocks, age_pred)

ee <- gather(res$x.nona, key = method, value = clock) %>%
  add_column(age = rep(age_pred$age, res$nclocks))

cor_plot <- ggplot(ee, aes(x = clock, y = age)) +
  geom_point(colour = "gray30", alpha = 0.25) +          
  geom_smooth(method = lm, se = FALSE, colour = "blue") + 
  xlab("DNAm clock") +
  ylab("Chronological Age") +
  # correlation label
  ggpubr::stat_cor(aes(label = paste(after_stat(r.label), sep = "~`,`~")),
                   label.x.npc = 0.01, label.y.npc = 1.0) + 
  facet_wrap(~ method, nrow = 2) +
  geom_abline(slope = 1, intercept = 0, color = "red") +
  theme_bw() +
  theme(
    panel.grid.minor = element_line(color = "grey95"),
    panel.grid.major = element_line(color = "grey95"),
  )

saveRDS(cor_plot, file = here::here("FinalProject/Output/rds/cor_plot.rds"))
ggsave(file = here::here("FinalProject/Output/pngs/cor_plot.png"), 
       plot = cor_plot)

# TABLE FOR COMPARISON ----------------------------------------------
# calculate Mean Absolute Error, Bias, and Epigenetic Age Acceleration
# ageAcc (Difference between DNAmAge and chronological age) 
# ageAcc2 (Residuals obtained after regressing chronological age and DNAmAge) 

# Table 1: correlation, MAE, bias
t1 <- results %>%
  summarise(
    across(c(Horvath, Hannum, Levine, skinHorvath, EN, BLUP),
           list(
             r    = ~cor(age, ., use = "complete.obs"),
             MAE  = ~mean(abs(. - age), na.rm = TRUE),
             Bias = ~mean(. - age, na.rm = TRUE)
           ))
  ) %>%
  pivot_longer(everything(),
               names_to = c("Clock", ".value"),
               names_sep = "_") %>%
  mutate(
    r  = round(r, 3),
    MAE  = round(MAE, 2),
    Bias = round(Bias, 2)
    )

# Table 2: mean EAA per clock
t2 <- age_pred %>%
  select(starts_with("ageAcc2")) %>%
  summarise(across(everything(), ~mean(., na.rm = TRUE))) %>%
  pivot_longer(everything(),
               names_to = "Clock",
               values_to = "EAA") %>%
  mutate(
    Clock = gsub("ageAcc2.", "", Clock),
    Clock = case_when(Clock == "Hovarth2" ~ "skinHorvath", TRUE ~ Clock))
  
# Join for final table
final_table <- left_join(t1, t2, by = "Clock") %>%
  select(Clock, r, MAE, Bias) %>%
  mutate(absBias = abs(Bias)) %>%
  arrange(desc(r)) %>%
  gt() %>%
  cols_label(Clock = "Clock", r = "Correlation (r)") %>%
  tab_header(title = "Epigenetic Clock Performance Metrics") %>%
  data_color(columns = "r",    palette = "Greens") %>%
  data_color(columns = "MAE",  palette = "Greens", reverse = TRUE) %>%
  data_color(columns = "absBias", target_columns = "Bias", 
             palette = "Greens", reverse = TRUE) %>%
  cols_hide(columns = c("absBias")) %>%
  tab_source_note(
    source_note = "Pearson's Correlation; MAE = Mean Absolute Error (years); Bias = Mean error (years)"
  )

saveRDS(final_table, file = here::here("FinalProject/Output/rds/final_table.rds"))
gtsave(final_table, file = here::here("FinalProject/Output/pngs/final_table.png"))

# planning on moving forward with BLUP, Horvath2, Levine/PhenoAge
# planning to add GrimAge, which is more smoking trained 
