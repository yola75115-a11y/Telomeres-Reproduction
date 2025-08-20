setwd("C:/Users/yq1424/OneDrive - Imperial College London/Documents")
install.packages("metafor")
install.packages("readr")
library(metafor)
library(readr)

telo_attrition <- read_csv("telomeres_vs_reproduction - Copy(Sheet3).csv")
TA_clean <- telo_attrition[!is.na(telo_attrition$Zr), ]
hist(TA_clean$Zr)
install.packages("brms", type = "source")
library(brms)
##main model
set.seed(75)
library(brms)
priors <- c(set_prior ("normal (0,0.6)", class = "Intercept", lb = -1, ub = 1),
            set_prior ("cauchy(0,0.5)", class = "sd")) 

priors1<-c(prior(normal(0,1),class= Intercept,lb=-1, ub=1),
           prior(cauchy(0,0.5),class=sd))    

priors_moderator <- c(
  prior(normal(0, 1), class = Intercept),
  prior(normal(0, 0.6), class = b),
  prior(cauchy(0, 0.5), class = sd)
)
weakpriors_moderator <- c(
  prior(normal(0, 1), class = Intercept),
  prior(normal(0, 1), class = b),
  prior(cauchy(0, 0.5), class = sd)
)


set.seed(75)              
brm_main_tryTA <- brm(
  Zr | se(SE_Zr) ~ 1 + (1 | Author),
  family = gaussian(link = "identity"),
  data = TA_clean,
  prior = priors1,
  iter = 10000,
  warmup = 1000,
  control = list(adapt_delta = 0.95))
summary(brm_main_tryTA)
pp_check(brm_main_tryTA)
# model with all moderators
brm_all_tryTA <- brm(Zr|se(SE_Zr) ~ 1 + Sex + Method + Age_accounted + (1|Author),
                   family = gaussian (link = "identity"),
                   data = TA_clean,
                   prior = weakpriors_moderator,
                   iter = 10000,
                   warmup = 1000,
                   control = list(adapt_delta = 0.99))
summary(brm_all_tryTA)

# model with "Sex" as single moderator
set.seed(123)

brm_sex_tryTA <- brm(Zr|se(SE_Zr) ~ 1 + Sex + (1|Author),
                   family = gaussian (link = "identity"),
                   data = TA_clean,
                   prior = priors_moderator,
                   iter = 10000,
                   warmup = 1000)

summary(brm_sex_tryTA)
library(emmeans)
emmeans(brm_sex_tryTA, ~ Sex)
brm_age_tryTA <- brm(Zr|se(SE_Zr) ~ 1 + Age_accounted + (1|Author),
                   family = gaussian (link = "identity"),
                   data = TA_clean,
                   prior = priors_moderator,
                   iter = 10000,
                   warmup = 1000,
                   control = list(adapt_delta = 0.95))
summary(brm_age_tryTA)
install.packages("emmeans")
library(emmeans)
emmeans(brm_age_tryTA, ~ Age_accounted)

brm_method_tryTA <- brm(Zr|se(SE_Zr) ~ 1 + Method + (1|Author),
                     family = gaussian (link = "identity"),
                     data = TA_clean,
                     prior = weakpriors_moderator,
                     iter = 10000,
                     warmup = 1000,
                     control = list(adapt_delta = 0.95))
summary(brm_method_tryTA)
emmeans(brm_method_tryTA, ~ Method)
install.packages("metafor")
library(metafor)
TA_clean$vi<-TA_clean$SE_Zr^2
TA_clean$Method <- factor(TA_clean$Method)
TA_clean$Method <- relevel(TA_clean$Method, ref = "TRF")
method_model_TA <- rma.mv(yi = Zr, 
                          V = vi,  
                          mods = ~ Method,
                          random = ~ 1 | Author, 
                          data = TA_clean, 
                          method = "REML")

summary(method_model_TA)

brm_proxy_tryTA <- brm(Zr|se(SE_Zr) ~ 1 + Proxy + (1|Author),
                        family = gaussian (link = "identity"),
                        data = TA_clean,
                        prior = priors_moderator,
                        iter = 10000,
                        warmup = 1000,
                        control = list(adapt_delta = 0.95))
summary(brm_proxy_tryTA)
emmeans(brm_proxy_tryTA, ~ Proxy)
##phelogenetic influence
install.packages("ape")
library(ape)
install.packages("rotl")
library(rotl)
species_namesTA <- as.character(unique(TA_clean$Species2))
names_matchedTA <- tnrs_match_names(species_namesTA)
print(names_matchedTA)

length(unique(TA_clean$Species2))  # Should be 18

# Check the species in phylo_matrix
rownames(phylo_matrix)
length(rownames(phylo_matrix))  

ott_idsTA <- names_matchedTA$ott_id
phylo_treeTA <- tol_induced_subtree(ott_ids = ott_idsTA, label_format = "name")
plot(phylo_treeTA, no.margin = TRUE)
phylo_treeTA <- compute.brlen (phylo_treeTA)
phylo_matrixTA <- vcv(phylo_treeTA, corr = TRUE)

# model with original phylogenetic tree for TA
TA_clean$obs<-1:nrow(TA_clean)
set.seed(12)
library(brms)
brm_phylo_tryTA <- brm(Zr|se(SE_Zr) ~ 1 + (1|Author) +
                       (1|gr (Species2, cov = phylo_matrixTA)) + (1|obs),
                     family = gaussian(link = "identity"),
                     data = TA_clean,
                     data2 = list (phylo_matrixTA = phylo_matrixTA),
                     prior = priors1,
                     iter = 10000,
                     warmup = 1000,
                     thin = 1,
                     control = list(adapt_delta = 0.9999, max_treedepth = 15),)
summary(brm_phylo_tryTA)
# model with shuffling Zr and SE_Zr
# Function to run analysis with shuffled data
run_shuffled_analysisTA <- function(data, phylo_matrixTA, priors1, seed_val) {
  set.seed(seed_val)
  
  # Create shuffled dataset
  data_shuffled <- data
  # Shuffle Zr and SE_Zr values together (keep them paired)
  shuffle_indices <- sample(nrow(data))
  data_shuffled$Zr <- data$Zr[shuffle_indices]
  data_shuffled$SE_Zr <- data$SE_Zr[shuffle_indices]
  
  # Run the model with shuffled data
  brm_shuffledTA <- brm(Zr|se(SE_Zr) ~ 1 + (1|Author) +
                        (1|gr(Species2, cov = phylo_matrixTA)) + (1|obs),
                      family = gaussian(link = "identity"),
                      data = data_shuffled,
                      data2 = list(phylo_matrixTA = phylo_matrixTA),
                      prior = priors1,
                      iter = 10000,
                      warmup = 1000,
                      thin = 1,
                      control = list(adapt_delta = 0.9999, max_treedepth = 15))
  
  return(brm_shuffledTA)
}
# Run multiple shuffled analyses
n_shuffles <- 5  # Start with 3 to test, increase later
shuffled_resultsTA <- list()

for(i in 1:n_shuffles) {
  cat("Running shuffled analysisTA", i, "of", n_shuffles, "\n")
  shuffled_resultsTA[[i]] <- run_shuffled_analysisTA(
    data = TA_clean,        # HERE is where you specify your dataset
    phylo_matrixTA = phylo_matrixTA,     # Your phylogenetic matrix
    priors = priors1,                 # Your priors
    seed_val = 100 + i              # Different seed for each shuffle
  )
}

summary(shuffled_resultsTA[[1]])
summary(shuffled_resultsTA[[2]])
summary(shuffled_resultsTA[[3]])
summary(shuffled_resultsTA[[4]])
summary(shuffled_resultsTA[[5]])


## interpret the results of main model
ranef(brm_main_tryTA)
library(posterior)
post.samplesTA<- posterior_samples(brm_main_tryTA, c("^b","^sd"))
names(post.samplesTA)
names(post.samplesTA)<- c("Zr","tau")

#create a density plot of the posterior distributions
library(ggplot2)
Zr_plotTA <- ggplot(aes(x = Zr), data = post.samplesTA) +
  geom_density(fill = "lightblue", color = "lightblue", alpha = 0.7) + 
  geom_point(y = 0, x = mean(post.samplesTA$Zr)) + 
  labs(x = expression(italic(Zr)), y = element_blank()) +
  theme_minimal()

tau_plotTA <- ggplot(aes(x = tau), data = post.samplesTA) +
  geom_density(fill = "lightgreen", color = "lightgreen", alpha = 0.7) + 
  geom_point(y = 0, x = mean(post.samplesTA$tau)) + 
  labs(x = expression(tau), y = element_blank()) +
  theme_minimal()

install.packages("gridExtra")
library(gridExtra)
grid.arrange(Zr_plotTA, tau_plotTA, ncol=2)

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
library(brms)
#Prepare before generating the forest plot
study_drawsTA <- spread_draws(brm_main_tryTA, r_Author[Author,], b_Intercept) %>%
  mutate(b_Intercept = r_Author + b_Intercept)

pooled_effect_drawsTA <- spread_draws(brm_main_tryTA, b_Intercept) %>%
  mutate(Author = "Pooled Effect")

forest_dataTA <- bind_rows(study_drawsTA, pooled_effect_drawsTA) %>%
  ungroup() %>%
  mutate(Author = str_replace_all(Author, "[.]", " ")) %>%
  mutate(Author = reorder(Author, b_Intercept))

forest_data_summaryTA <- group_by(forest_dataTA, Author) %>%
  mean_qi(b_Intercept)
# Extract pooled effect estimates from Bayesian model
pooled_estimateTA <- fixef(brm_main_tryTA)[1, 1]  # Point estimate
pooled_ci_lowerTA <- fixef(brm_main_tryTA)[1, 3]  # Lower CI
pooled_ci_upperTA <- fixef(brm_main_tryTA)[1, 4]  # Upper CI

# Create the forest plot
forest_plotTA <- ggplot(data = forest_dataTA,
                      aes(x = b_Intercept, 
                          y = relevel(Author, "Pooled Effect", after = Inf))) +
  
  annotate("rect",
           xmin = pooled_ci_lowerTA,
           xmax = pooled_ci_upperTA,
           ymin = -Inf, 
           ymax = Inf,
           fill = "lightgreen", 
           alpha = 0.2) +
  
  geom_vline(xintercept = 0, 
             color = "black", 
             size = 1, 
             alpha = 0.7) +  
  
  geom_vline(xintercept = pooled_estimateTA,
             color = "darkgreen", 
             size = 1.2) +  
  
  geom_vline(xintercept = c(pooled_ci_lowerTA, pooled_ci_upperTA),
             color = "darkgreen", 
             linetype = "dashed",
             size = 0.8) +  
  
  geom_density_ridges(fill = "skyblue",
                      color = "white",
                      rel_min_height = 0.01,
                      scale = 0.8,
                      alpha = 0.7,
                      bandwidth = 0.025) +
  
  geom_pointintervalh(data = forest_data_summaryTA,
                      size = 1.5,
                      color = "navy",
                      alpha = 0.9) +
  
  geom_text(data = forest_data_summaryTA %>%
              mutate_if(is.numeric, round, digits = 2),
            aes(label = glue("{b_Intercept} [{.lower}, {.upper}]"),
                x = 0.69), 
            hjust = 0,
            size = 3.1,
            color = "black") +
  
  
  labs(x = "Standardized Correlation Coefficient",
       y = element_blank()) +
  
  theme_minimal() +
  theme(axis.title.x = element_text(size = 12, color = "black", face = "bold"),
        plot.margin = margin(r = 50))+
  xlim(-0.6,0.99)       

print(forest_plotTA)

#funnel plot
library(metafor)
all_authorsTA<-as.data.frame(ranef(brm_main_tryTA))
par(mar=c(5,5,2,2))
funnel_plotTA<-funnel(x=all_authorsTA$Author.Estimate.Intercept,
                      sei=all_authorsTA$Author.Est.Error.Intercept,
                      ylab="Standard error",
                      xlab="Correlational coefficient Zr",cex=1.2,
                      back="#E5E4E2")
par(cex.axis=1.2,cex.lab=1.5)

library(ggplot2)
ggplot(TA_clean,aes(x=Individuals,y=Zr))+
  geom_point()+
  theme_minimal()+
  labs(x="Number of Individuals", y= expression(Z[r]))
TA_clean$Year<-as.factor(TA_clean$Year)
ggplot(TA_clean,aes(x=Year,y=Zr))+
  geom_point()+
  theme_minimal()+
  labs(x="Year of Publication", y= expression(Z[r]))


###combining a phylogenetic tree with distribution of Zr
library(brms)
set.seed(12)
brm_treeTA_try<-brm(Zr|se(SE_Zr)~1 + Species2 + (1|Author),
                    family=gaussian(link="identity"),
                    data=TA_clean,
                    prior=priors1,
                    control=list(adapt_delta=0.999,
                                 max_treedepth = 15),
                    iter=10000,
                    warmup=2000)
summary(brm_treeTA_try)
library(emmeans)
emmeans(brm_treeTA_try, ~ Species2)
#gradient plot for TA
telomereTA <- fixef(brm_treeTA_try)
telomereTA_est <- telomereTA[1:7]
ci_lowerTA <- as.data.frame(summary(brm_treeTA_try)$fixed)[,"l-95% CI"]
ci_upperTA <- as.data.frame(summary(brm_treeTA_try)$fixed)[,"u-95% CI"]

library(dplyr)
common_namesTA <- unique(select(TA_clean, c(Species2, Common_name)))
common_namesTA$new_tip_labels <- paste(common_namesTA$Common_name, "(", common_namesTA$Species2, ")", sep="")
# Create phylo_for_gradient
phylo_for_gradientTA <- phylo_treeTA
phylo_for_gradientTA$tip.label <- common_namesTA$new_tip_labels[match(gsub("_", "", phylo_treeTA$tip.label), gsub("_", "", common_namesTA$Species2))]

# Create species_est WITHOUT the problematic factor code
species_estTA <- data.frame(
  label = phylo_for_gradientTA$tip.label,  # Key: use 'label' column name
  telomereTA_est = telomereTA_est,
  ci_lowerTA = ci_lowerTA[1:7],
  ci_upperTA = ci_upperTA[1:7]
)

# Check that everything matches now
print("Tree tips:")
print(phylo_for_gradientTA$tip.label)
print("Species est labels:")
print(species_estTA$label)
print("Do they match?")
print(identical(phylo_for_gradientTA$tip.label, species_estTA$label))
library(ggtree)
# Create the tree

tree_dataTA <- data.frame(
  label = phylo_for_gradientTA$tip.label,
  telomereTA_est = species_effects_completeTA$Zr[match(
    gsub(".*\\((.*)\\).*", "\\1", gsub("_", "", phylo_for_gradientTA$tip.label)), 
    gsub("_", "", species_effects_completeTA$Species)
  )]
)

# Create tree with matching values
treeTA <- ggtree(phylo_for_gradientTA, ladderize = FALSE, size=1.5) %<+% tree_dataTA +
  aes(color = telomereTA_est) +
  scale_color_continuous(low="#00008B", high="#00FFFF")+
  geom_tiplab(as_ylab = TRUE)+
  theme(legend.position = "bottom")+
  labs(color = "Zr\n")
treeTA

tree_polished_altTA <- ggtree(phylo_for_gradientTA, ladderize = FALSE, size = 1.2) %<+% tree_dataTA +
  aes(color = telomereTA_est) +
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
print(tree_polished_altTA)

##combine with species forest plot
library(tidybayes)
str(TA_clean$Species2)
TA_clean$Species2 <- as.factor(TA_clean$Species2)
posterior_samplesTA <- as_draws_df(brm_treeTA_try)
colnames(posterior_samplesTA)
library(tidybayes)
library(ggplot2)
library(dplyr)
# extraction - no loops
intercept_colsTA <- grep("b_Intercept", colnames(posterior_samplesTA), value = TRUE)
species_colsTA <- grep("b_Species", colnames(posterior_samplesTA), value = TRUE)
# Create a smaller dataset with what I need
small_dataTA <- posterior_samplesTA[, c(intercept_colsTA, species_colsTA)]

# Calculate effects for each species 
species_effectsTA <- data.frame(
  Species = gsub("b_Species2", "", species_colsTA),
  Zr = sapply(species_colsTA, function(col) {
    median(small_dataTA[[intercept_colsTA]] + small_dataTA[[col]])
  }),
  .lower = sapply(species_colsTA, function(col) {
    quantile(small_dataTA[[intercept_colsTA]] + small_dataTA[[col]], 0.025)
  }),
  .upper = sapply(species_colsTA, function(col) {
    quantile(small_dataTA[[intercept_colsTA]] + small_dataTA[[col]], 0.975)
  })
) %>%
  arrange(Zr)
print(species_effectsTA)

library(ggplot2)
forest_plot <- ggplot(species_effectsTA, aes(y = reorder(Species, Zr), x = Zr)) +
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
levels(TA_clean$Species2)
reference_effectTA <- data.frame(
  Species = "Acrocephalus_sechellensis",
  Zr = median(small_dataTA[[intercept_colsTA]]),
  .lower = quantile(small_dataTA[[intercept_colsTA]], 0.025),
  .upper = quantile(small_dataTA[[intercept_colsTA]], 0.975)
)

# Combine with existing species effects
species_effects_completeTA <- rbind(species_effectsTA, reference_effectTA)

# Now use the complete order with all 18 species
complete_orderTA <- c("Junco_hyemalis",
                      "Hirundo_rustica",
                      "Acrocephalus_sechellensis",
                      "Cyanistes_caeruleus",
                      "Strix_aluco",
                      "Sterna_hirundo",
                      "Calonectris_borealis")
                      
# Apply this order to complete forest plot
species_effects_completeTA$Species <- factor(species_effects_completeTA$Species, levels = complete_orderTA)
phylo_interceptTA <- median(small_dataTA[[intercept_colsTA]])
# Create the forest plot with all 7 species
forest_plotTA <- ggplot(species_effects_completeTA, aes(y = Species, x = Zr)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
  geom_vline(xintercept = phylo_interceptTA, linetype = "solid", color = "steelblue", size = 0.8) +  # Add this line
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

print(forest_plotTA)
#Histogram
# Calculate the intercepts
main_interceptTA <- fixef(brm_main_tryTA)[1, "Estimate"]  
unadjusted_meanTA <- mean(TA_clean$Zr, na.rm = TRUE)  
print(unadjusted_meanTA)
summary(TA_clean$Zr)

Zr_hist_tryTA <- ggplot(TA_clean, aes(x = Zr)) +
  geom_histogram(breaks = seq(-0.6, 0.8, by = 0.1),
                 fill = "lightgray", 
                 color = "black",
                 closed = "right") +
  geom_vline(xintercept = main_interceptTA, 
             color = "red", 
             linetype = "dashed", 
             linewidth = 1) +
  # Blue line for unadjusted mean
  geom_vline(xintercept = unadjusted_meanTA,
             color = "blue",
             linetype = "dashed",
             linewidth = 1) +
  scale_x_continuous(breaks = seq(-0.8, 0.8, by = 0.2),
                     limits = c(-0.6, 0.8)) +
  scale_y_continuous(breaks = seq(0, 10, by = 1),
                     expand = c(0, 0)) +  # Removed the limits parameter
  labs(title = "Distribution of Correlational Coefficient (Zr)",
       x = "Correlational coefficient (Zr)",
       y = "Frequency") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5),
        axis.line = element_line(color = "black"))  
print(Zr_hist_tryTA)
###bar plots
install.packages("ggplot2")
install.packages("dplyr")
library(ggplot2)
library(dplyr)
plot_speciesTA <- ggplot(TA_clean, aes(x = Species)) +
  geom_bar(fill = "black", color = "white", width = 0.5) +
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

print(plot_speciesTA)
plot_sexTA <- ggplot(TA_clean, aes(x = Sex )) +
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
print(plot_sexTA)
plot_methodTA <- ggplot(TA_clean, aes(x = Method )) +
  geom_bar(fill = "black", color = "white", width = 0.15) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5, 
            size = 4, fontface = "bold") +
  labs(title = "(c)",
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
print(plot_methodTA)
plot_ageTA <- ggplot(TA_clean, aes(x = Age_accounted )) +
  geom_bar(fill = "black", color = "white", width = 0.15) +
  geom_text(stat = "count", aes(label = ..count..), vjust = -0.5, 
            size = 4, fontface = "bold") +
  labs(title = "(d)",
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
print(plot_ageTA)

install.packages("gridExtra")  
library(gridExtra)            
grid.arrange(plot_speciesTA, plot_sexTA, plot_methodTA, plot_ageTA, ncol = 2, nrow = 2)


