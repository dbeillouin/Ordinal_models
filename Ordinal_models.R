# Load required packages for data manipulation, modeling, and plotting
library(tidyverse)   # For data wrangling and visualization
library(brms)        # To fit Bayesian ordinal regression models
library(tidybayes)   # To extract predictions from Bayesian models
library(readxl)      # To read Excel data files
library(purrr)       # For applying functions on lists (map)

# ------------------------------------------------------------------------------
# STEP 1: LOAD AND PREPARE DATA
# ------------------------------------------------------------------------------

# We load the data from an Excel file.
# Make sure to update the file path if your data is elsewhere.
data_long <- read_excel("~/Downloads/DataTemperateOnly-ForCICES.xlsx", sheet = "TempOnly") %>%
  
  # Select only the relevant columns to keep the data clean
  dplyr::select(Doi, Effect, Results_Nb_of_trials, CICESgroupdivision, PedoClimaticZone) %>%
  
  # Clean and create new variables
  mutate(
    # If number of trials is missing, replace it by the median of available values
    Results_Nb_of_trials = ifelse(
      is.na(Results_Nb_of_trials),
      median(Results_Nb_of_trials, na.rm = TRUE),
      Results_Nb_of_trials
    ),
    
    
    # Define 'Effect' as an ordered factor to model it properly later on
    Effect = factor(Effect, levels = c("Negative", "Neutral", "Positive"), ordered = TRUE),
    
    # Ensure that number of trials is numeric (important for modeling)
    Results_Nb_of_trials = as.numeric(Results_Nb_of_trials)
  )

# Quickly check the different CICES groups present in the data
print(table(data_long$CICESgroupdivision))


data_long<-data_long %>% filter(!is.na(Effect))
# ------------------------------------------------------------------------------
# STEP 2: DEFINE A FUNCTION TO FIT MODELS AND EXTRACT PROBABILITY DIFFERENCES
# ------------------------------------------------------------------------------

# This function takes a group name and dataset, fits a Bayesian ordinal regression model,
# and extracts the posterior draws of the difference in probabilities
# between Positive and Negative effects.

extract_diff_draws <- function(group_name, data) {
  cat("Processing group:", group_name, "\n")
  
  # Filtrer les données pour le groupe
  df_sub <- data %>% filter(CICESgroupdivision == group_name)
  
  # Vérifier le nombre de niveaux d'Effect
  n_levels <- n_distinct(df_sub$Effect)
  
  if (nrow(df_sub) < 10 || n_levels < 2) {
    warning("Too few data or Effect levels in group ", group_name, "- skipping.")
    return(NULL)
  }
  
  # Cas binomial : 2 niveaux
  if (n_levels == 2) {
    # S'assurer que la variable est factor avec "Positive" comme succès
    levels_effect <- unique(df_sub$Effect)
    if (!"Positive" %in% levels_effect || !"Negative" %in% levels_effect) {
      warning("Group ", group_name, " does not have both Positive and Negative - skipping.")
      return(NULL)
    }
    df_sub$Effect <- factor(df_sub$Effect, levels = c("Negative", "Positive"))
    
    mod <- tryCatch(
      brm(
        Effect ~ Results_Nb_of_trials + (1 | Doi),
        data = df_sub,
        family = bernoulli(link = "logit"),
        prior = set_prior("normal(0, 10)", class = "b"),
        chains = 4, cores = 4,
        iter = 2000, warmup = 500,
        control = list(adapt_delta = 0.95),
        silent = TRUE, refresh = 0
      ),
      error = function(e) {
        warning("Model failed for group ", group_name, ": ", e$message)
        return(NULL)
      }
    )
    
    if (is.null(mod)) return(NULL)
    
    newdata_pred <- tibble(Results_Nb_of_trials = median(df_sub$Results_Nb_of_trials, na.rm = TRUE))
    draws <- add_epred_draws(mod, newdata = newdata_pred, re_formula = NA)
    
    diff_draws <- tibble(
      .draw = draws$.draw,
      diff = draws$.epred,  # probabilité de Positive
      CICESgroupdivision = group_name
    )
    
    return(diff_draws)
  }
  
  # Cas ordinal : ≥3 niveaux
  if (n_levels >= 3) {
    mod <- tryCatch(
      brm(
        Effect ~ Results_Nb_of_trials + (1 | Doi),
        data = df_sub,
        family = cumulative(link = "logit"),
        prior = set_prior("normal(0, 10)", class = "b"),
        chains = 4, cores = 4,
        iter = 2000, warmup = 500,
        control = list(adapt_delta = 0.95),
        silent = TRUE, refresh = 0
      ),
      error = function(e) {
        warning("Model failed for group ", group_name, ": ", e$message)
        return(NULL)
      }
    )
    
    if (is.null(mod)) return(NULL)
    
    newdata_pred <- tibble(Results_Nb_of_trials = median(df_sub$Results_Nb_of_trials, na.rm = TRUE))
    draws <- add_epred_draws(mod, newdata = newdata_pred, re_formula = NA, category = "Effect")
    
    diff_draws <- draws %>%
      filter(Effect %in% c("Positive", "Negative")) %>%
      dplyr::select(.draw, Effect, .epred) %>%
      pivot_wider(names_from = Effect, values_from = .epred) %>%
      mutate(diff = Positive - Negative, CICESgroupdivision = group_name)
    
    return(diff_draws)
  }
}


# ------------------------------------------------------------------------------
# STEP 3: APPLY THE FUNCTION TO ALL GROUPS
# ------------------------------------------------------------------------------

# Get all unique CICES groups
all_groups <- unique(data_long$CICESgroupdivision)

RR<-data_long %>% filter(CICESgroupdivision=="Erosion control")
# Run the extraction function on all groups, safely skipping those with insufficient data
#diffs_list <- purrr::map(all_groups, extract_diff_draws, data = data_long)

# Remove any NULL results (groups skipped due to low data or failed models)
#diffs_list <- purrr::compact(diffs_list)


diffs_list <- list()

# Boucle sur chaque groupe
diffs_list <- list()
for (group_name in all_groups) {
  diff_draws <- extract_diff_draws(group_name, data_long)
  if (!is.null(diff_draws)) diffs_list[[group_name]] <- diff_draws
}



# Combine all results into a single data frame for analysis
diffs_df <- bind_rows(diffs_list)

# ------------------------------------------------------------------------------
# STEP 4: VISUALIZE THE DISTRIBUTION OF DIFFERENCES BY GROUP
# ------------------------------------------------------------------------------

# Plot the density of the differences (Positive - Negative) for each CICES group
ggplot(diffs_df, aes(x = diff, fill = CICESgroupdivision)) +
  geom_density(alpha = 0.6) +
  facet_wrap(~ CICESgroupdivision, scales = "free") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") +
  theme_minimal(base_size = 14) +
  labs(
    title = "Distribution of Differences in Probability (Positive - Negative) by CICES Group",
    x = "Difference in Probability (Positive - Negative)",
    y = "Density"
  ) +
  theme(legend.position = "none")

# ------------------------------------------------------------------------------
# STEP 5: SUMMARIZE RESULTS WITH SIMPLE INTERPRETATION
# ------------------------------------------------------------------------------

# Calculate mean difference, 95% credible interval, and probability Positive > Negative
summary_table <- diffs_df %>%
  group_by(CICESgroupdivision) %>%
  summarise(
    mean_diff = mean(diff),
    ci_low = quantile(diff, 0.025),
    ci_high = quantile(diff, 0.975),
    p_pos_gt_neg = mean(diff > 0),
    .groups = "drop"
  ) %>%
  
  # Add a human-friendly conclusion based on how confident we are that Positive > Negative
  mutate(
    conclusion = case_when(
      p_pos_gt_neg > 0.95 ~ "Strong evidence Positive > Negative",
      p_pos_gt_neg > 0.75 ~ "Moderate evidence Positive > Negative",
      p_pos_gt_neg > 0.55 ~ "Weak evidence Positive > Negative",
      p_pos_gt_neg >= 0.45 & p_pos_gt_neg <= 0.55 ~ "No evidence of difference",
      p_pos_gt_neg < 0.45 ~ "Evidence Negative >= Positive"
    )
  )

# Display the summary table to the user
print(summary_table)

#write.csv(diffs_df,"TempOnly_ANDREA.csv")
#write.csv(diffs_df,"FULL_ANDREA.csv")


# ------------------------------------------------------------------------------
# STEP 6: COMPARE BETWEEN TEMP AND FULL DATASET
# ------------------------------------------------------------------------------
library(dplyr)

# Charger les fichiers
diffs_full <- read.csv("~/Downloads/FULL_ANDREA.csv")
diffs_temp <- read.csv("~/Downloads/TempOnly_ANDREA.csv")

# S'assurer que .draw est bien présent et identique dans les deux
# On va faire inner_join par .draw et CICESgroupdivision
df_compare_groups <- inner_join(diffs_full, diffs_temp,
                                by = c(".draw", "CICESgroupdivision"),
                                suffix = c("_full", "_temp")) %>%
  mutate(diff_between = diff_full - diff_temp) %>%
  group_by(CICESgroupdivision) %>%
  summarise(
    mean_diff = mean(diff_between, na.rm = TRUE),
    ci_low = quantile(diff_between, 0.025, na.rm = TRUE),
    ci_high = quantile(diff_between, 0.975, na.rm = TRUE),
    p_full_gt_temp = mean(diff_between > 0, na.rm = TRUE),
    conclusion = case_when(
      p_full_gt_temp > 0.975 ~ "Strong evidence Full > TempOnly",
      p_full_gt_temp > 0.9  ~ "Moderate evidence Full > TempOnly",
      p_full_gt_temp < 0.025 ~ "Strong evidence Full < TempOnly",
      p_full_gt_temp < 0.1  ~ "Moderate evidence Full < TempOnly",
      TRUE ~ "No strong evidence"
    )
  )

df_compare_groups


# Plot
ggplot(df_compare_groups, aes(x = reorder(CICESgroupdivision, mean_diff), y = mean_diff, color = conclusion)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.2) +
  coord_flip() +  # pour lisibilité des noms de groupes
  labs(
    x = "CICES Group",
    y = "Difference (Full - TempOnly)",
    title = "Comparison of Full vs TempOnly datasets by CICES Group",
    color = "Evidence"
  ) +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c(
    "Strong evidence Full > TempOnly" = "darkgreen",
    "Moderate evidence Full > TempOnly" = "green",
    "No strong evidence" = "gray50",
    "Moderate evidence Full < TempOnly" = "orange",
    "Strong evidence Full < TempOnly" = "red"
  ))
