setwd("C:/Users/yq1424/OneDrive - Imperial College London/Documents")
install.packages("metafor")
install.packages("readr")
library(metafor)
library(readr)

telo_length <- read_csv("telomeres_vs_reproduction(Sheet1).csv")
hist(telo_length$Zr)
###metafor fro exploring patterns
# Prepare data: calculate variance from SE
telo_length$vi <- telo_length$SE_Zr^2
# Fit the general intercept-only model
baseline_model0<- rma(yi = Zr, vi = vi, data = telo_length, method = "REML")
# Multiple effect sizes come from the same study, so I added a random effect for study
telo_length_clean <- telo_length[!is.na(telo_length$Author), ]

baseline_model1 <- rma.mv(yi = Zr, 
                         V = vi,  
                         random = ~ 1 | Author, 
                         data = telo_length_clean, 
                         method = "REML")
# Summarize the model
summary(baseline_model1)
telo_length_clean$obs<-1:nrow(telo_length_clean)
# Add single moderator: Sex
sex_model_pilot <- rma.mv(yi = Zr, 
                               V = vi,  
                               mods = ~ Sex,
                               random = ~ 1 | Author, 
                               data = telo_length_clean, 
                               method = "REML")
summary(sex_model_pilot)
# Change reference to males
telo_length_clean$Sex <- relevel(factor(telo_length_clean$Sex), ref = "males")


sex_model_pilot <- rma.mv(yi = Zr, 
                          V = vi,  
                          mods = ~ Sex,
                          random = ~ 1 | Author, 
                          data = telo_length_clean, 
                          method = "REML")
summary(sex_model_pilot)

#add single moderator: method
method_model_pilot <- rma.mv(yi = Zr, 
                          V = vi,  
                          mods = ~ Method,
                          random = ~ 1 | Author, 
                          data = telo_length_clean, 
                          method = "REML")
summary(method_model_pilot)
#add single moderator:stage
stage_model_pilot <- rma.mv(yi = Zr, 
                             V = vi,  
                             mods = ~ Stage,
                             random = ~ 1 | Author, 
                             data = telo_length_clean, 
                             method = "REML")
summary(stage_model_pilot)
# Check the levels and frequency of your Stage variable
table(telo_length_clean$Stage)
levels(as.factor(telo_length_clean$Stage))
telo_length_clean$Stage <- tolower(telo_length_clean$Stage)
table(telo_length_clean$Stage) 
#add single moderator: proxy
proxy_model_pilot <- rma.mv(yi = Zr, 
                            V = vi,  
                            mods = ~ Proxy,
                            random = ~ 1 | Author, 
                            data = telo_length_clean, 
                            method = "REML")
summary(proxy_model_pilot)

##phelogenetic influence
install.packages("ape")
library(ape)
install.packages("rotl")
library(rotl)
species_names <- as.character(unique(telo_length_clean$Species))
names_matched <- tnrs_match_names(species_names)
print(names_matched)

length(unique(telo_length_clean$Species2))  # Should be 18

# Check the species in phylo_matrix
rownames(phylo_matrix)
length(rownames(phylo_matrix))  

ott_ids <- names_matched$ott_id
phylo_tree <- tol_induced_subtree(ott_ids = ott_ids, label_format = "name")
plot(phylo_tree, no.margin = TRUE)
phylo_tree <- compute.brlen (phylo_tree)
phylo_matrix <- vcv(phylo_tree, corr = TRUE)

set.seed(123)  

# Randomize the tip labels
phylo_tree_random <- phylo_tree
phylo_tree_random$tip.label <- sample(phylo_tree$tip.label)

# Recalculate the correlation matrix from the randomized tree
phylo_matrix_random <- vcv(phylo_tree_random, corr = TRUE)


#add phylogenetic tree as random effect
baseline_model_phylo <- rma.mv(yi = Zr, 
                               V = vi, 
                               random = list(~1|Species2/Author),
                               R = list(Species2 = phylo_matrix), 
                               data = telo_length_clean, 
                               method = "REML")
summary(baseline_model_phylo)

first_try_phylo <- rma.mv(yi = Zr, 
                               V = vi, 
                               random = ~ 1 | Species2,
                               R = list(Species2 = phylo_matrix), 
                               data = telo_length_clean, 
                               method = "REML")
summary(first_try_phylo)


baseline_model_nested <- rma.mv(yi = Zr, 
                                V = vi, 
                                random = ~ 1 | Author/Species2,  # Nest Author within Species2
                                R = list(Species2 = phylo_matrix),
                                data = telo_length_clean, 
                                method = "REML")
summary(baseline_model_nested) # no help


#TL, males, sensitivity analysis, subgroup analysis
telo_length_males <- subset(telo_length_clean, Sex == "males")

telo_length_males$vi <- telo_length_males$SE_Zr^2
baseline_model_TLmales <- rma.mv(yi = Zr, 
                          V = vi,  
                          random = ~ 1 | Author, 
                          data = telo_length_males, 
                          method = "REML")
summary(baseline_model_TLmales)

###Bayesian meta-analyses

install.packages("brms", type = "source")
library(brms)
##main model
set.seed(75)
library(brms)
priors <- c(set_prior ("normal (0,0.6)", class = "Intercept", lb = -1, ub = 1),
                 set_prior ("cauchy(0,0.5)", class = "sd")) 
                 
priors1<-c(prior(normal(0,1),class= Intercept,lb=-1, ub=1),
           prior(cauchy(0,0.5),class=sd))    

priors_moderator1 <- c(
  prior(normal(0, 1), class = Intercept, lb=-1, ub=1),
  prior(normal(0, 0.6), class = b),
  prior(cauchy(0, 0.5), class = sd)
)

priors_moderator <- c(
  prior(normal(0, 0.6), class = Intercept, lb=-1, ub=1),
  prior(normal(0, 0.6), class = b),
  prior(cauchy(0, 0.5), class = sd)
)
           
set.seed(75)              
brm_main_try <- brm(
  Zr | se(SE_Zr) ~ 1 + (1 | Author),
  family = gaussian(link = "identity"),
  data = telo_length_clean,
  prior = priors,
  iter = 40000,
  warmup = 1000
)
summary(brm_main_try)
pp_check(brm_main_try)
# model with all moderators
brm_all_try <- brm(Zr|se(SE_Zr) ~ 1 + Sex + Method + Stage + Age_accounted + Long_Cross + (1|Author),
family = gaussian (link = "identity"),
data = telo_length_clean,
prior = priors_moderator,
iter = 40000,
warmup = 1000)
summary(brm_all_try)

##reduced model: drop non-significant terms
brm_reduced_model <- brm(Zr|se(SE_Zr) ~ 1 + Sex + Age_accounted + (1|Author),
                   family = gaussian (link = "identity"),
                   data = telo_length_clean,
                   prior = priors_moderator,
                   iter = 40000,
                   warmup = 1000)
summary(brm_reduced_model)
emmeans(brm_reduced_model, ~ Sex)
emmeans(brm_reduced_model, ~ Age_accounted)
## sex plot with data points
install.packages("ggplot2")
library(ggplot2)
extract_emmeans_data_sex <- function(brm_model) {
  # Get emmeans results
  em_results <- emmeans(brm_model, ~ Sex)
  em_summary <- summary(em_results)
  
  # Create plot data
  plot_data <- data.frame(
    level = em_summary$Sex,  # Sex levels (e.g., Male, Female)
    estimate = em_summary$emmean,
    lower_ci = em_summary$lower.HPD,
    upper_ci = em_summary$upper.HPD
  )
  
  return(plot_data)
}

extract_emmeans_data_age <- function(brm_model) {
  # Get emmeans results
  em_results <- emmeans(brm_model, ~ Age_accounted)
  em_summary <- summary(em_results)
  
  # Create plot data
  plot_data <- data.frame(
    level = em_summary$Age_accounted,  
    estimate = em_summary$emmean,
    lower_ci = em_summary$lower.HPD,
    upper_ci = em_summary$upper.HPD
  )
  
  return(plot_data)
}

# Extract data
sex_data <- extract_emmeans_data_sex(brm_reduced_model)
create_sex_forest_plot_with_raw_data <- function(emmeans_data, raw_data, title = "Sex") {
  
  # First, let's see what we're working with
  print("=== Raw data structure ===")
  print(head(raw_data))
  print("\n=== Unique sex levels ===")
  print(unique(raw_data$Sex))
  
  p <- ggplot() +
    # Add horizontal reference line at y = 0
    geom_hline(yintercept = 0, linetype = "dotted", color = "gray50", alpha = 0.7) +
    
    # THESE ARE THE BACKGROUND POINTS FROM YOUR SCREENSHOT
    # Add individual study effect sizes as background points
    geom_jitter(data = raw_data, 
                aes(x = Sex, y = Zr),  # Zr is your effect size column
                alpha = 0.4,           # Make them semi-transparent
                color = "lightgray",   # Light gray color
                size = 1.5,            # Small size
                width = 0.15,          # Horizontal jitter amount
                height = 0) +          # No vertical jitter
    
    # Add the main summary results (from emmeans)
    # Error bars (confidence intervals)
    geom_errorbar(data = emmeans_data,
                  aes(x = level, ymin = lower_ci, ymax = upper_ci), 
                  width = 0.1, color = "steelblue", size = 1) +
    
    # Main point estimates
    geom_point(data = emmeans_data,
               aes(x = level, y = estimate),
               size = 3, color = "red", shape = 16) +
    
    # Labels and theme
    labs(title = NULL,
         x = "Sex",
         y = "Effect Size (Zr)") +
    
    theme_minimal() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "gray90", size = 0.5),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    
    scale_y_continuous(breaks = seq(-1, 1, 0.25), limits = c(-1, 1))
  
  return(p)
}


# 2. Use your original dataset as the raw_data
# This contains individual study effect sizes before meta-analysis
raw_data <- telo_length_clean

# 3. Create the plot with background points
plot_with_background <- create_sex_forest_plot_with_raw_data(
  emmeans_data = sex_data,
  raw_data = raw_data,
  title = "Sex"
)

print(plot_with_background)

age_data <- extract_emmeans_data_age(brm_reduced_model)
create_age_forest_plot_with_raw_data <- function(emmeans_data, raw_data, title = "Study accounted for age") {
  
  # First, let's see what we're working with
  print("=== Raw data structure ===")
  print(head(raw_data))
  print("\n=== Unique age levels ===")
  print(unique(raw_data$Age_accounted))
  
  p <- ggplot() +
    # Add horizontal reference line at y = 0
    geom_hline(yintercept = 0, linetype = "dotted", color = "gray50", alpha = 0.7) +
    
    # THESE ARE THE BACKGROUND POINTS FROM YOUR SCREENSHOT
    # Add individual study effect sizes as background points
    geom_jitter(data = raw_data, 
                aes(x = Age_accounted, y = Zr),  # Zr is your effect size column
                alpha = 0.4,           # Make them semi-transparent
                color = "lightgray",   # Light gray color
                size = 1.5,            # Small size
                width = 0.15,          # Horizontal jitter amount
                height = 0) +          # No vertical jitter
    
    # Add the main summary results (from emmeans)
    # Error bars (confidence intervals)
    geom_errorbar(data = emmeans_data,
                  aes(x = level, ymin = lower_ci, ymax = upper_ci), 
                  width = 0.1, color = "steelblue", size = 1) +
    
    # Main point estimates
    geom_point(data = emmeans_data,
               aes(x = level, y = estimate),
               size = 3, color = "red", shape = 16) +
    
    # Labels and theme
    labs(title = NULL,
         x = "Study accounted for age",
         y = "Effect Size (Zr)") +
    
    theme_minimal() +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "gray90", size = 0.5),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    
    scale_y_continuous(breaks = seq(-1, 1, 0.25), limits = c(-1, 1))
  
  return(p)
}


# 2. Use your original dataset as the raw_data
# This contains individual study effect sizes before meta-analysis
raw_data <- telo_length_clean

# 3. Create the plot with background points
plot_with_backgroundAge <- create_age_forest_plot_with_raw_data(
  emmeans_data = age_data,
  raw_data = raw_data,
  title = "Study accounted for age"
)

print(plot_with_backgroundAge)
install.packages("patchwork")
library(patchwork)
library(ggplot2)
library(cowplot)
combined_plot <- plot_grid(
  plot_with_background, 
  plot_with_backgroundAge,
  labels = c('a)', 'b)'),
  label_size = 14,
  ncol = 1,
  align = "v"
)
print(combined_plot)

# model with "Sex" as single moderator
set.seed(123)
install.packages("emmeans")
library(emmeans)
brm_sex_try <- brm(Zr|se(SE_Zr) ~ 1 + Sex + (1|Author),
family = gaussian (link = "identity"),
data = telo_length_clean,
prior = priors_moderator,
iter = 40000,
warmup = 1000)
summary(brm_sex_try)
emmeans(brm_sex_try, ~ Sex)


# model with "Age_accounted" as single moderator

table(telo_length_clean$Age_accounted)

brm_age_try <- brm(Zr|se(SE_Zr) ~ 1 + Age_accounted + (1|Author),
family = gaussian (link = "identity"),
data = telo_length_clean,
prior = priors_moderator,
iter = 40000,
warmup = 1000)
summary(brm_age_try)

library(emmeans)
emmeans(brm_age_try, ~ Age_accounted)

# model with "Method" as single moderator

brm_method_try <- brm(Zr|se(SE_Zr) ~ 1 + Method + (1|Author),
family = gaussian (link = "identity"),
data = telo_length_clean,
prior = priors_moderator,
iter = 40000,
warmup = 1000)
summary(brm_method_try)

# model with "Stage" as single moderator
brm_stage_try <- brm(Zr|se(SE_Zr) ~ 1 + Stage + (1|Author),
family = gaussian (link = "identity"),
data = telo_length_clean,
prior = priors_moderator,
iter = 40000,
warmup = 1000)
summary(brm_stage_try)

# model with "Long_Cross" as single moderator
brm_design_try <- brm(Zr|se(SE_Zr) ~ 1 + Long_Cross + (1|Author),
family = gaussian (link = "identity"),
data = telo_length_clean,
prior = priors_moderator,
iter = 40000,
warmup = 1000)
summary(brm_design_try)

# model with "Proxy_type" as single moderator
brm_proxytype_try<- brm(Zr|se(SE_Zr) ~ 1 + Proxy_type + (1|Author),
family = gaussian (link = "identity"),
data = telo_length_clean,
prior = priors_moderator,
iter = 4000,
warmup = 1000)
summary(brm_proxytype_try)
library(emmeans)
emmeans(brm_proxytype_try, ~ Proxy_type)

# model with original phylogenetic tree
telo_length_clean$obs<-1:nrow(telo_length_clean)
set.seed(12)
brm_phylo_try <- brm(Zr|se(SE_Zr) ~ 1 + (1|Author) +
(1|gr (Species2, cov = phylo_matrix)) + (1|obs),
family = gaussian(link = "identity"),
data = telo_length_clean,
data2 = list (phylo_matrix = phylo_matrix),
prior = priors,
iter = 40000,
warmup = 1000,
thin = 1,
control = list(adapt_delta = 0.9999, max_treedepth = 15),)
summary(brm_phylo_try)

# model with randomized phylogenetic tree
set.seed(12)
brm_phylo_random <- brm(
  Zr | se(SE_Zr) ~ 1 + (1 | Author) +
    (1 | gr(Species2, cov = phylo_matrix_random)) +
    (1 | obs),
  family = gaussian(link = "identity"),
  data = telo_length_clean,
  data2 = list(phylo_matrix_random = phylo_matrix_random),
  prior = priors,
  iter = 40000,
  warmup = 1000,
  thin = 1,
  control = list(adapt_delta = 0.9999, max_treedepth = 15)
)
summary(brm_phylo_random)
# model with shuffling Zr and SE_Zr
# Function to run analysis with shuffled data
run_shuffled_analysis <- function(data, phylo_matrix, priors, seed_val) {
  set.seed(seed_val)
  
  # Create shuffled dataset
  data_shuffled <- data
  # Shuffle Zr and SE_Zr values together (keep them paired)
  shuffle_indices <- sample(nrow(data))
  data_shuffled$Zr <- data$Zr[shuffle_indices]
  data_shuffled$SE_Zr <- data$SE_Zr[shuffle_indices]
  
  # Run the model with shuffled data
  brm_shuffled <- brm(Zr|se(SE_Zr) ~ 1 + (1|Author) +
                        (1|gr(Species2, cov = phylo_matrix)) + (1|obs),
                      family = gaussian(link = "identity"),
                      data = data_shuffled,
                      data2 = list(phylo_matrix = phylo_matrix),
                      prior = priors,
                      iter = 40000,
                      warmup = 1000,
                      thin = 1,
                      control = list(adapt_delta = 0.9999, max_treedepth = 15))
  
  return(brm_shuffled)
}
# Run multiple shuffled analyses
n_shuffles <- 5 
shuffled_results <- list()

for(i in 1:n_shuffles) {
  cat("Running shuffled analysis", i, "of", n_shuffles, "\n")
  shuffled_results[[i]] <- run_shuffled_analysis(
    data = telo_length_clean,        # HERE is where you specify your dataset
    phylo_matrix = phylo_matrix,     # Your phylogenetic matrix
    priors = priors,                 # Your priors
    seed_val = 100 + i              # Different seed for each shuffle
  )
}

summary(shuffled_results[[1]])
summary(shuffled_results[[2]])
summary(shuffled_results[[3]])
summary(shuffled_results[[4]])
summary(shuffled_results[[5]])

## interpret the results of main model
ranef(brm_main_try)
library(posterior)
post.samples<- posterior_samples(brm_main_try, c("^b","^sd"))
names(post.samples)
names(post.samples)<- c("Zr","tau")

#create a density plot of the posterior distributions
library(ggplot2)
Zr_plot <- ggplot(aes(x = Zr), data = post.samples) +
  geom_density(fill = "lightblue", color = "lightblue", alpha = 0.7) + 
  geom_point(y = 0, x = mean(post.samples$Zr)) + 
  labs(x = expression(italic(Zr)), y = element_blank()) +
  theme_minimal()

tau_plot <- ggplot(aes(x = tau), data = post.samples) +
  geom_density(fill = "lightgreen", color = "lightgreen", alpha = 0.7) + 
  geom_point(y = 0, x = mean(post.samples$tau)) + 
  labs(x = expression(tau), y = element_blank()) +
  theme_minimal()
install.packages("gridExtra")
library(gridExtra)
grid.arrange(Zr_plot, tau_plot, ncol=2)

summary(post.samples$tau)

# Calculate mean
mean_tau <- mean(post.samples$tau)

# Calculate 95% credible interval (2.5% and 97.5% quantiles)
ci_tau <- quantile(post.samples$tau, probs = c(0.025, 0.975))

# Print results neatly
cat("Mean tau:", mean_tau, "\n")
cat("95% credible interval for tau:", ci_tau[1], "-", ci_tau[2], "\n")
# Step 1: Calculate tau squared (τ²) for each sample
tau_squared <- post.samples$tau^2

# Step 2: Calculate mean and 95% credible interval for tau squared
mean_tau_squared <- mean(tau_squared)
ci_tau_squared <- quantile(tau_squared, probs = c(0.025, 0.975))

# Print results
cat("Mean tau squared (τ²):", mean_tau_squared, "\n")
cat("95% credible interval for tau squared (τ²):", ci_tau_squared[1], "-", ci_tau_squared[2], "\n")


install.packages("gridExtra")
library(gridExtra)
grid.arrange(Zr_plot, tau_plot, ncol=2)

###forest plot
install.packages("tidybayes")
install.packages("dplyr")
install.packages("ggplot2")
install.packages("ggridges")
install.packages("glue")
install.packages("stringr")
install.packages("forcats")
library(tidybayes)
library(dplyr)
library(ggplot2)
library(ggridges)
library(glue)
library(stringr)
library(forcats)
#Prepare before generating the forest plot
study_draws <- spread_draws(brm_main_try, r_Author[Author,], b_Intercept) %>%
  mutate(b_Intercept = r_Author + b_Intercept)

pooled_effect_draws <- spread_draws(brm_main_try, b_Intercept) %>%
  mutate(Author = "Pooled Effect")

forest_data <- bind_rows(study_draws, pooled_effect_draws) %>%
  ungroup() %>%
  mutate(Author = str_replace_all(Author, "[.]", " ")) %>%
  mutate(Author = reorder(Author, b_Intercept))

forest_data_summary <- group_by(forest_data, Author) %>%
  mean_qi(b_Intercept)




# Extract intercept and random-effect SD (between-study variation)
install.packages("tidyverse")
install.packages("tidybayes")
library(tidyverse)
library(tidybayes)

pi_draws <- brm_main_try %>%
  gather_draws(b_Intercept, `sd_Author__Intercept`) %>%
  pivot_wider(names_from = .variable, values_from = .value) %>%
  mutate(pred = rnorm(n(), mean = b_Intercept, sd = sd_Author__Intercept))

# Compute 95% prediction interval
prediction_interval <- pi_draws %>%
  summarise(pred_lower = quantile(pred, 0.025),
            pred_upper = quantile(pred, 0.975))

pi_lower <- prediction_interval$pred_lower
pi_upper <- prediction_interval$pred_upper
cat("Prediction Interval: [", round(pi_lower, 2), "; ", round(pi_upper, 2), "]\n")

# Meta-Analysis Forest Plot new
# Description: Forest plot showing standardized correlation coefficients from meta-analysis
#Note: Forest plot showing individual study effects (blue) and the pooled effect (green).
#Light green background = pooled effect confidence region
#Dark green lines = pooled effect estimate and CI boundaries
#Sky blue = individual study distributions
#Navy = individual study point estimates

# Load required libraries
library(ggplot2)
library(ggridges)
library(ggdist)
library(dplyr)
library(glue)
library(forcats)
library(brms)
# Extract pooled effect estimates from Bayesian model
pooled_estimate <- fixef(brm_main_try)[1, 1]  # Point estimate
pooled_ci_lower <- fixef(brm_main_try)[1, 3]  # Lower CI
pooled_ci_upper <- fixef(brm_main_try)[1, 4]  # Upper CI



# Create the forest plot
forest_plot <- ggplot(data = forest_data,
                     aes(x = b_Intercept, 
                         y = relevel(Author, "Pooled Effect", after = Inf))) +
  
  annotate("rect",
           xmin = pooled_ci_lower,
           xmax = pooled_ci_upper,
           ymin = -Inf, 
           ymax = Inf,
           fill = "lightgreen", 
           alpha = 0.3) +
  
  geom_vline(xintercept = 0, 
             color = "black", 
             size = 1, 
             alpha = 0.7) +  
  
  geom_vline(xintercept = pooled_estimate,
             color = "darkgreen", 
             size = 1.2) +  
  
  geom_vline(xintercept = c(pooled_ci_lower, pooled_ci_upper),
             color = "darkgreen", 
             linetype = "dashed",
             size = 0.8) +  
  
  geom_density_ridges(fill = "skyblue",
                      color = "white",
                      rel_min_height = 0.01,
                      scale = 1,
                      alpha = 0.8,
                      bandwidth = 0.02) +
  
  geom_pointintervalh(data = forest_data_summary,
                     size = 1.2,
                     color = "navy",
                     alpha = 0.8) +
  
  geom_text(data = forest_data_summary %>%
                   mutate_if(is.numeric, round, digits = 2),
            aes(label = glue("{b_Intercept} [{.lower}, {.upper}]"),
                x = Inf), 
            hjust = "inward",
            size = 3.5,
            color = "black") +
  
  
  labs(x = "Standardized Correlation Coefficient",
       y = element_blank()) +
  
  theme_minimal() +
  theme(axis.title.x = element_text(size = 12, color = "black", face = "bold"))+
        xlim(-0.8,0.8)       

print(forest_plot)

####moderator plot
library(ggplot2)
library(dplyr)
library(emmeans)
library(bayesplot)
library(tidyr)
install.packages("patchwork")
library(patchwork) 

# Function to extract emmeans results and create plot data
extract_emmeans_data <- function(brm_model, moderator_name) {
  # Create formula dynamically
  formula_str <- paste("~", moderator_name)
  
  # Get emmeans results
  em_results <- emmeans(brm_model, as.formula(formula_str))
  em_summary <- summary(em_results)
  
  # Create plot data using the actual column structure
  plot_data <- data.frame(
    moderator = rep(moderator_name, nrow(em_summary)),
    level = em_summary[[1]],  # First column contains the factor levels
    estimate = em_summary$emmean,
    lower_ci = em_summary$lower.HPD,
    upper_ci = em_summary$upper.HPD
  )
  
  return(plot_data)
}

sex_data <- extract_emmeans_data(brm_sex_try, "Sex")
age_data <- extract_emmeans_data(brm_age_try, "Age_accounted")
method_data <- extract_emmeans_data(brm_method_try, "Method")
stage_data <- extract_emmeans_data(brm_stage_try, "Stage")
design_data <- extract_emmeans_data(brm_design_try, "Long_Cross")

create_forest_plot <- function(plot_data, title) {
  p <- ggplot(plot_data, aes(x = estimate, y = level)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
    geom_errorbarh(aes(xmin = lower_ci, xmax = upper_ci), 
                   height = 0.1, color = "black", size = 0.8) +
    geom_point(size = 3, color = "black") +
    labs(title = title,
         x = "Zr",
         y = "") +
    theme_minimal() +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      plot.title = element_text(size = 12, hjust = 0.5),
      plot.margin = margin(9, 9, 9, 9)
    ) +
    scale_x_continuous(breaks = seq(-1, 1, 0.25), limits = c(-0.5, 0.5))
  
  return(p)
}

plot_sex <- create_forest_plot(sex_data, "Sex")
plot_age <- create_forest_plot(age_data, "Age accounted")
plot_method <- create_forest_plot(method_data, "Method")
plot_stage <- create_forest_plot(stage_data, "Stage")
plot_design <- create_forest_plot(design_data, "Study design")

combined_plot <- (plot_sex | plot_age) / 
  (plot_method | plot_stage | plot_design)  # plot_new() creates empty space
print(combined_plot)

#funnel plot
install.packages("metafor")
library(metafor)
all_authors<-as.data.frame(ranef(brm_main_try))
par(mar=c(5,5,2,2))
funnel_plotTL<-funnel(x=all_authors$Author.Estimate.Intercept,
                      sei=all_authors$Author.Est.Error.Intercept,
                      ylab="Standard error",
                      xlab="Correlational coefficient Zr",cex=1.2,
                      back="#E5E4E2")
par(cex.axis=1.2,cex.lab=1.5)

library(ggplot2)
ggplot(telo_length_clean,aes(x=Individuals,y=Zr))+
  geom_point()+
  theme_minimal()+
  labs(x="Number of Individuals", y= expression(Z[r]))
telo_length_clean$Year<-as.factor(telo_length_clean$Year)
ggplot(telo_length_clean,aes(x=Year,y=Zr))+
  geom_point()+
  theme_minimal()+
  labs(x="Year of Publication", y= expression(Z[r]))
   
#combining a phylogenetic tree with distribution of Zr
library(brms)
set.seed(75)
brm_treeTL_try<-brm(Zr|se(SE_Zr)~1 + Species2 + (1|Author),
                    family=gaussian(link="identity"),
                    data=telo_length_clean,
                    prior=priors,
                    control=list(adapt_delta=0.99),
                    iter=40000,
                    warmup=1000)
summary(brm_treeTL_try)
##gradient plot
telomereTL<-fixef(brm_treeTL_try)
telomereTL_est<-telomereTL[1:18]

ci_lower<-as.data.frame(summary(brm_treeTL_try)$fixed)[,"l-95% CI"]
ci_upper<-as.data.frame(summary(brm_treeTL_try)$fixed)[,"u-95% CI"]

library(dplyr)
common_names<-unique(select(telo_length_clean,c(Species2,Common_name)))
common_names$new_tip_labels<-paste(common_names$Common_name,"(", common_names$Species2, ")",sep="")
phylo_for_gradient<-phylo_tree
phylo_for_gradient$tip.label<-common_names$new_tip_labels[match(gsub("_","",phylo_tree$tip.label),common_names$Species2)]
phylo_for_gradient$tip.label <- common_names$new_tip_labels[match(gsub("_", "", phylo_tree$tip.label), gsub("_", "", common_names$Species2))]
plot(phylo_for_gradient)

common_names<-common_names[order(common_names$Species2),]
species_est<-data.frame(common_names$new_tip_labels,telomereTL_est,ci_lower,ci_upper,row.names = NULL)
species_est$common_names.new_tip_labels<-factor(species_est$common_names.new_tip_labels,
                                                levels = c("House sparrow (Passer domesticus)",
                                                           "King penguin (Aptenodytes patagonicus)",
                                                           "Tree swallow (Tachycineta bicolor)",
                                                           "Seychelles warbler (Acrocephalus sechellensis)",
                                                           "Hihi (Notiomystis cincta)",
                                                           "Common eider (Somateria mollissima)",
                                                           "Zebra finch (Taeniopygia guttata)",
                                                           "Great tit (Parus major)",
                                                           "Black-legged kittiwake (Rissa tridactyla)",
                                                           "Barn swallow (Hirundo rustica)",
                                                           "Common tern (Sterna hirundo)",
                                                           "Pied flycatcher (Ficedula hypoleuca)",
                                                           "Purple-crowned fairywren (Malurus coronatus)",
                                                           "Bluethroat (Luscinia svecica)",
                                                           "Cory's shearwater (Calonectris borealis)",
                                                           "Dark-eyed junco (Junco hyemalis)",
                                                           "Black-browed albatross (Thalassarche melanophrys)",
                                                           "Magellanic penguins (Spheniscus magellanicus)"))



tree <- ggtree(phylo_for_gradient, ladderize = FALSE, aes(color=telomereTL_est),size=1.5) %<+% species_est +
  scale_color_continuous(low="#00008B", high="#00FFFF")+
  geom_tiplab(as_ylab = TRUE)+
  theme(legend.position = "bottom",
        axis.text.y = element_text(size=12, colour = "black"))+
  labs(color = "Zr\n")
  
###fix no color

telomereTL <- fixef(brm_treeTL_try)
telomereTL_est <- telomereTL[1:18]
ci_lower <- as.data.frame(summary(brm_treeTL_try)$fixed)[,"l-95% CI"]
ci_upper <- as.data.frame(summary(brm_treeTL_try)$fixed)[,"u-95% CI"]

library(dplyr)
common_names <- unique(select(telo_length_clean, c(Species2, Common_name)))
common_names$new_tip_labels <- paste(common_names$Common_name, "(", common_names$Species2, ")", sep="")
# Create phylo_for_gradient
phylo_for_gradient <- phylo_tree
phylo_for_gradient$tip.label <- common_names$new_tip_labels[match(gsub("_", "", phylo_tree$tip.label), gsub("_", "", common_names$Species2))]

# Create species_est WITHOUT the problematic factor code
species_est <- data.frame(
  label = phylo_for_gradient$tip.label,  # Key: use 'label' column name
  telomereTL_est = telomereTL_est,
  ci_lower = ci_lower[1:18],
  ci_upper = ci_upper[1:18]
)

# Check that everything matches now
print("Tree tips:")
print(phylo_for_gradient$tip.label)
print("Species est labels:")
print(species_est$label)
print("Do they match?")
print(identical(phylo_for_gradient$tip.label, species_est$label))

# Create the tree
tree <- ggtree(phylo_for_gradient, ladderize = FALSE, size=1.5) %<+% species_est +
  aes(color = telomereTL_est) +
  scale_color_continuous(low="#00008B", high="#00FFFF")+
  geom_tiplab(as_ylab = TRUE)+
  theme(legend.position = "bottom",
        axis.text.y = element_text(size=12, colour = "black"))+
  labs(color = "Zr\n")

print(tree)

# Use the same species_effects_complete from your forest plot
tree_data <- data.frame(
  label = phylo_for_gradient$tip.label,
  telomereTL_est = species_effects_complete$Zr[match(
    gsub(".*\\((.*)\\).*", "\\1", gsub("_", "", phylo_for_gradient$tip.label)), 
    gsub("_", "", species_effects_complete$Species)
  )]
)

# Create tree with matching values
tree <- ggtree(phylo_for_gradient, ladderize = FALSE, size=1.5) %<+% tree_data +
  aes(color = telomereTL_est) +
  scale_color_continuous(low="#00008B", high="#00FFFF")+
  geom_tiplab(as_ylab = TRUE)+
  theme(legend.position = "bottom")+
  labs(color = "Zr\n")

###polish
tree_polished_alt <- ggtree(phylo_for_gradient, ladderize = FALSE, size = 1.2) %<+% tree_data +
  aes(color = telomereTL_est) +
  scale_color_gradient2(
    low = "#00008B",           
    mid = "#D3D3D3",           
    high = "#00FFFF",          
    midpoint = 0,
    breaks = seq(-0.8, 0.5, 0.2),
    labels = c("-0.8", "-0.6", "-0.4", "-0.2", "0.0", "0.2", "0.4"),
    name = "Effect size (Zr)",
    guide = guide_colorbar(
      barwidth = 15,
      barheight = 1.2,
      title.position = "top",
      title.hjust = 0.5,
      frame.colour = "black",
      frame.linewidth = 0.5
    )
  ) +
  geom_tiplab(as_ylab = TRUE, size = 3.2, face = "italic") +
  theme_tree2() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10),
    axis.text.y = element_text(size = 10, color = "black", face = "italic"),
    axis.line.x = element_line(color = "black", size = 0.5),
    axis.ticks.x = element_line(color = "black", size = 0.5),
    axis.text.x = element_text(size = 10, color = "black"),
    plot.margin = margin(15, 15, 15, 15),
    panel.background = element_blank()
  )
print(tree_polished_alt)
##combine with species forest plot
library(tidybayes)
str(telo_length_clean$Species2)
telo_length_clean$Species2 <- as.factor(telo_length_clean$Species2)
posterior_samples <- as_draws_df(brm_treeTL_try)
colnames(posterior_samples)
library(tidybayes)
library(ggplot2)
library(dplyr)
intercept_cols <- grep("b_Intercept", colnames(posterior_samples), value = TRUE)
species_coef_cols <- grep("b_Species", colnames(posterior_samples), value = TRUE)

# extraction - no loops
library(dplyr)
intercept_col <- grep("b_Intercept", colnames(posterior_samples), value = TRUE)[1]
species_cols <- grep("b_Species", colnames(posterior_samples), value = TRUE)
# Create a smaller dataset with what I need
small_data <- posterior_samples[, c(intercept_col, species_cols)]

# Calculate effects for each species 
species_effects <- data.frame(
  Species = gsub("b_Species2", "", species_cols),
  Zr = sapply(species_cols, function(col) {
    median(small_data[[intercept_col]] + small_data[[col]])
  }),
  .lower = sapply(species_cols, function(col) {
    quantile(small_data[[intercept_col]] + small_data[[col]], 0.025)
  }),
  .upper = sapply(species_cols, function(col) {
    quantile(small_data[[intercept_col]] + small_data[[col]], 0.975)
  })
) %>%
  arrange(Zr)
print(species_effects)

library(ggplot2)
forest_plot <- ggplot(species_effects, aes(y = reorder(Species, Zr), x = Zr)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  geom_pointrange(aes(xmin = .lower, xmax = .upper), 
                  size = 0.5, 
                  fatten = 2,
                  color = "steelblue") +
  labs(
    x = "Correlational coefficient Zr (95% CI)",
    y = "Species"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 10)
  )

print(forest_plot)
# Create a vector with species in the same order as your gradient plot
# Add the reference species (Acrocephalus_sechellensis) back to the forest plot
reference_effect <- data.frame(
  Species = "Acrocephalus_sechellensis",
  Zr = median(small_data[[intercept_col]]),
  .lower = quantile(small_data[[intercept_col]], 0.025),
  .upper = quantile(small_data[[intercept_col]], 0.975)
)

# Combine with existing species effects
species_effects_complete <- rbind(species_effects, reference_effect)

# Now use the complete order with all 18 species
complete_order <- c("Ficedula_hypoleuca", 
                    "Luscinia_svecica", 
                    "Taeniopygia_guttata", 
                    "Junco_hyemalis", 
                    "Passer_domesticus", 
                    "Tachycineta_bicolor", 
                    "Hirundo_rustica", 
                    "Acrocephalus_sechellensis",  # Now included!
                    "Parus_major", 
                    "Notiomystis_cincta", 
                    "Malurus_coronatus", 
                    "Sterna_hirundo", 
                    "Rissa_tridactyla", 
                    "Calonectris_borealis", 
                    "Thalassarche_melanophrys", 
                    "Spheniscus_magellanicus", 
                    "Aptenodytes_patagonicus", 
                    "Somateria_mollissima")

# Apply this order to complete forest plot
species_effects_complete$Species <- factor(species_effects_complete$Species, levels = complete_order)
phylo_intercept <- median(small_data[[intercept_col]])
# Create the forest plot with all 18 species
forest_plot <- ggplot(species_effects_complete, aes(y = Species, x = Zr)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  geom_vline(xintercept = phylo_intercept, linetype = "solid", color = "steelblue", size = 0.8) +  # Add this line
  geom_pointrange(aes(xmin = .lower, xmax = .upper), 
                  size = 0.5, 
                  fatten = 2,
                  color = "steelblue") +
  labs(
    x = "Effect Size (Zr) with 95% Credible Intervals",
    y = "Species"
  ) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 10)
  )

print(forest_plot)
#Histogram
# Calculate the intercepts
main_intercept <- fixef(brm_main_try)[1, "Estimate"]  
unadjusted_mean <- mean(telo_length_clean$Zr, na.rm = TRUE)  
print(unadjusted_mean)

Zr_hist_try <- ggplot(telo_length_clean, aes(x = Zr)) +
  geom_histogram(binwidth = 0.1, 
                 fill = "lightgray", 
                 color = "black",
                 boundary = 0) + 
  # Red line - changed 'size' to 'linewidth' for consistency
  geom_vline(xintercept = main_intercept, 
             color = "red", 
             linetype = "dashed", 
             linewidth = 1) +
  # Blue line for unadjusted mean
  geom_vline(xintercept = unadjusted_mean,
             color = "blue",
             linetype = "dashed",
             linewidth = 1) +
  scale_x_continuous(breaks = seq(-1, 1, by = 0.2),
                     limits = c(-1, 1)) +
  scale_y_continuous(breaks = seq(0, 16, by = 2),
                     expand = c(0, 0),  # This removes extra space
                     limits = c(0, 16)) +  # Adjust this to your max frequency
  labs(title = "Distribution of Correlational Coefficient (Zr)",
       x = "Correlational coefficient (Zr)",
       y = "Frequency") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5),
        axis.line = element_line(color = "black"))

print(Zr_hist_try)

###bar plots
install.packages("ggplot2")
install.packages("dplyr")
library(ggplot2)
library(dplyr)
plot_species <- ggplot(telo_length_clean, aes(x = Species)) +
  geom_bar(fill = "black", color = "white", width = 0.7) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.3, 
            size = 2.5, fontface = "bold") +
  labs(title = "(a)",
       x = "Species",
       y = "Frequency") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text.x = element_text(angle = 90, hjust = 1, size = 8),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))

print(plot_species)
plot_sex <- ggplot(telo_length_clean, aes(x = Sex )) +
  geom_bar(fill = "black", color = "white", width = 0.3) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5, 
            size = 4, fontface = "bold") +
  labs(title = "(b)",
       x = "Sex",
       y = "Frequency") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
print(plot_sex)


plot_stage <- ggplot(telo_length_clean, aes(x = Stage )) +
  geom_bar(fill = "black", color = "white", width = 0.15) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5, 
            size = 4, fontface = "bold") +
  labs(title = "(c)",
       x = "Age at measurement",
       y = "Frequency") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
print(plot_stage)

plot_method <- ggplot(telo_length_clean, aes(x = Method )) +
  geom_bar(fill = "black", color = "white", width = 0.15) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5, 
            size = 4, fontface = "bold") +
  labs(title = "(d)",
       x = "Laboratory method",
       y = "Frequency") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
print(plot_method)
plot_age <- ggplot(telo_length_clean, aes(x = Age_accounted )) +
  geom_bar(fill = "black", color = "white", width = 0.15) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5, 
            size = 4, fontface = "bold") +
  labs(title = "(e)",
       x = "Accounted for age",
       y = "Frequency") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
print(plot_age)
plot_design <- ggplot(telo_length_clean, aes(x = Long_Cross )) +
  geom_bar(fill = "black", color = "white", width = 0.15) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5, 
            size = 4, fontface = "bold") +
  labs(title = "(f)",
       x = "Sample collection design",
       y = "Frequency") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
print(plot_design)

install.packages("gridExtra")  
library(gridExtra)            
grid.arrange(plot_species, plot_sex, plot_stage, plot_method, plot_age, plot_design, ncol = 3, nrow = 2)



