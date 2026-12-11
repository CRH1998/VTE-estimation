#-------------------------------------------------------------------------------
# Process simulation results
#-------------------------------------------------------------------------------

# Load simulations
load("MainFiles/rough28112026_vs_Dukes.rda")


# One list element per setting, with replicates in columns
results_df <- bind_rows(resl)


# results_df <- results_df %>%
#   mutate(
#     V_tau = case_when(
#       near(V_tau, 0.01041667, tol = 1e-6) ~ 0.12095,
#       near(V_tau, 0.04166667, tol = 1e-6) ~ 0.48379,
#       .default = V_tau
#     )
#   )

source("heterogeneity_plots.R")


# Summarize simulations into dataframe and plot
pm_alpha <- 0.05  # Match the level used to construct the SB interval and the PM decision.
pm_summary <- pm_rejection_summary(results_df = results_df, 
                                   settings = settings, 
                                   analysis_type = c("TwoStep", "Dukes"), 
                                   alpha = pm_alpha)
pm_plots <- pm_rejection_plots(pm_summary, pm_alpha)
print(pm_plots$combined)


# Save plot
ggsave(
  "rough28112026_vs_Dukes.pdf",
  plot = pm_plots$combined,
  width = 200, height = 100, units = "mm",
  device = grDevices::pdf,
  useDingbats = FALSE, bg = "white"
)













