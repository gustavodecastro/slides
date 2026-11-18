# Simple MCMC Demo: Beta-Binomial (where we know the answer!)
# Data: 7 successes out of 10 trials
# Prior: Beta(2, 2) 
# True posterior: Beta(9, 5) - they already learned this!

library(ggplot2)
library(gridExtra)

# Set up the problem
n_trials <- 10
n_success <- 7
prior_a <- 2
prior_b <- 2

# True posterior (for comparison)
true_post_a <- prior_a + n_success
true_post_b <- prior_b + n_trials - n_success

# Log posterior function (unnormalized)
log_posterior <- function(theta) {
  if(theta <= 0 | theta >= 1) return(-Inf)
  
  # Log likelihood + Log prior
  n_success * log(theta) + (n_trials - n_success) * log(1 - theta) +
    (prior_a - 1) * log(theta) + (prior_b - 1) * log(1 - theta)
}



# Metropolis Algorithm with detailed tracking
metropolis_demo <- function(n_iter = 1000, step_size = 0.1) {
  
  # Storage
  samples <- numeric(n_iter)
  accepted <- logical(n_iter)
  proposals <- numeric(n_iter)
  
  # Starting value
  current_theta <- 0.5
  current_logpost <- log_posterior(current_theta)
  
  for(i in 1:n_iter) {
    # 1. PROPOSE new value
    proposal <- rnorm(current_theta, 0, step_size)
    proposals[i] <- proposal
    
    # 2. EVALUATE proposal
    proposal_logpost <- log_posterior(proposal)
    
    # 3. ACCEPTANCE PROBABILITY
    alpha <- min(1, exp(proposal_logpost - current_logpost))

    # 4. ACCEPT or REJECT
    if(runif(1) < alpha) {
      # ACCEPT
      current_theta <- proposal
      current_logpost <- proposal_logpost
      accepted[i] <- TRUE
    } else {
      # REJECT - keep current value
      accepted[i] <- FALSE
    }
    
    samples[i] <- current_theta
  }
  
  return(list(
    samples = samples,
    accepted = accepted,
    proposals = proposals,
    acceptance_rate = mean(accepted, na.rm = TRUE)
  ))
}

# Run the algorithm
set.seed(123)
results <- metropolis_demo(n_iter = 500, step_size = 0.05)

# Create visualization data
demo_data <- data.frame(
  iteration = 1:length(results$samples),
  current = results$samples,
  proposed = results$proposals,
  accepted = results$accepted
)

# Add true posterior for comparison
theta_grid <- seq(0.01, 0.99, length.out = 100)
true_density <- dbeta(theta_grid, true_post_a, true_post_b)




# Plot 1: Show the chain moving through parameter space
p1 <- ggplot(demo_data[1:50,], aes(x = iteration)) +
  geom_line(aes(y = current), color = "blue", size = 1) +
  geom_point(aes(y = proposed, color = accepted), size = 2, alpha = 0.7) +
  scale_color_manual(values = c("TRUE" = "green", "FALSE" = "red"),
                     labels = c("Rejected", "Accepted")) +
  labs(title = "MCMC Chain: First 500 iterations",
       subtitle = paste("Acceptance Rate:", 
                        round(mean(demo_data$accepted[1:50], na.rm=TRUE)*100, 1), "%"),
       y = "Parameter θ", 
       color = "Proposal") +
  theme_minimal() +
  theme(legend.position = "bottom")

print(p1)





# Plot 2: Zoomed view of acceptance decisions
zoom_data <- demo_data[10:25,]
zoom_data$decision <- ifelse(zoom_data$accepted, "ACCEPT", "REJECT")
zoom_data$decision[is.na(zoom_data$decision)] <- "START"

p2 <- ggplot(zoom_data, aes(x = iteration)) +
  geom_step(aes(y = current), color = "blue", size = 1.5, direction = "hv") +
  geom_point(aes(y = current), color = "blue", size = 3) +
  geom_point(aes(y = proposed, color = decision), size = 4, alpha = 0.8) +
  geom_segment(aes(x = iteration, xend = iteration, 
                   y = current, yend = proposed, 
                   color = decision), 
               linetype = "dashed", alpha = 0.6) +
  scale_color_manual(values = c("ACCEPT" = "green", 
                                "REJECT" = "red", 
                                "START" = "blue")) +
  labs(title = "Accept/Reject Decisions (Iterations 10-25)",
       subtitle = "Blue line = actual chain, Points = proposed values",
       y = "Parameter θ", 
       color = "Decision") +
  theme_minimal()

print(p2)







# Plot 3: Final result vs truth
comparison_data <- data.frame(
  theta = theta_grid,
  true_posterior = true_density,
  type = "True Posterior"
)

p3 <- ggplot() +
  # True posterior
  geom_line(data = comparison_data, 
            aes(x = theta, y = true_posterior), 
            color = "red", size = 2, alpha = 0.8) +
  # MCMC histogram
  geom_histogram(data = data.frame(theta = results$samples[-(1:50)]), 
                 aes(x = theta, y = ..density..), 
                 alpha = 0.6, bins = 30, fill = "skyblue", color = "black") +
  labs(title = "MCMC Results vs True Posterior",
       subtitle = paste("Total Acceptance Rate:", 
                        round(results$acceptance_rate * 100, 1), "%"),
       x = "Parameter θ", 
       y = "Density") +
  annotate("text", x = 0.3, y = max(true_density) * 0.8, 
           label = "Red = True Beta(9,5)\nBlue = MCMC samples", 
           color = "black", size = 4) +
  theme_minimal()

print(p3)









# Function to show step-by-step decisions
show_mcmc_step <- function(step_num) {
  if(step_num < 2) return("Need at least step 2")
  
  current <- results$samples[step_num - 1]
  proposed <- results$proposals[step_num]
  accepted <- results$accepted[step_num]
  
  cat("=== STEP", step_num, "===\n")
  cat("Current θ:", round(current, 3), "\n")
  cat("Proposed θ:", round(proposed, 3), "\n")
  
  if(!is.na(proposed)) {
    current_logpost <- log_posterior(current)
    proposal_logpost <- log_posterior(proposed)
    
    cat("Log-posterior (current):", round(current_logpost, 3), "\n")
    cat("Log-posterior (proposed):", round(proposal_logpost, 3), "\n")
    
    if(is.finite(proposal_logpost)) {
      alpha <- min(1, exp(proposal_logpost - current_logpost))
      cat("Acceptance probability:", round(alpha, 3), "\n")
      cat("Decision:", ifelse(accepted, "ACCEPT ✓", "REJECT ✗"), "\n")
    } else {
      cat("Proposed value out of bounds → REJECT ✗\n")
    }
  }
  cat("Next θ:", round(results$samples[step_num], 3), "\n\n")
}

# Show a few steps
for(i in 2:5) {
  show_mcmc_step(i)
}





# Summary statistics to emphasize
cat("=== MCMC SUMMARY ===\n")
cat("True posterior mean:", round(true_post_a / (true_post_a + true_post_b), 3), "\n")
cat("MCMC posterior mean:", round(mean(results$samples[-(1:50)]), 3), "\n")
cat("True 95% CI:", round(qbeta(c(0.025, 0.975), true_post_a, true_post_b), 3), "\n")
cat("MCMC 95% CI:", round(quantile(results$samples[-(1:50)], c(0.025, 0.975)), 3), "\n")
cat("Acceptance rate:", round(results$acceptance_rate * 100, 1), "%\n")
