####################################
############ PS 7 ##################
####################################

# Load packages # 

library(dplyr)
library (ggplot2)
library(tidyr)
library(readr)
library(xtable)
library(fixest)
library(broom)
library(sandwich)
library(purrr)
library(knitr)
library(patchwork)
library(readxl)
library(stargazer)
library(car)
library(modelsummary)
library(data.table)



######### Question 1 ###############


### Generate data ## 

N <- 100

# Generate X # 

set.seed(123)

states <- expand.grid(X1=c(0,1), X2=c(0,1))
probs <- c(0.9,0.02,0.05,0.03)

sample <- states[sample(1:4, N, replace=TRUE, prob=probs), ]

# Generate error # 

set.seed (123)
e <- rbinom(N, size = 1, prob = 0.1) - 0.1

# Put together table) 

df <- cbind(sample, e)

 # Create Y variable # 

beta_0 <- 2
beta_1 <- 3
beta_2 <- 2

df <- df %>% 
  mutate (Y = beta_0 + beta_1 * X1 + beta_2*X2 + e)

# Summaries the data # 

summary(df)


# Plot the X variables # 

count_X1 <- as.data.frame(table(df$X1))
colnames(count_X1) <-  c("X1_value", "Count")

count_X2 <- as.data.frame(table(df$X2))
colnames(count_X2) <-  c("X2_value", "Count")

sum_table <- cbind(count_X1,count_X2)

# Print # 

df_long <- pivot_longer(df,
                        cols = c(X1, X2),
                        names_to = "Variable",
                        values_to = "X")

# Jitterplots means that we add some noise to all observations to see the difference between them# 

plot_1 <- ggplot(df_long, aes(x = factor(X), y = Y)) +
  geom_jitter(width = 0.1, alpha = 0.5) +
  facet_wrap(~Variable) +
  theme_minimal()

print(plot_1)

ggsave(
  filename = "jitter_plot.pdf",
  plot     = plot_1,
  width    = 8,
  height   = 6
)


##### a #####

# Estimate the OLS # 

model <- lm(Y ~ X1 + X2, data = df)

# calculate coefs and rejection rates # 
coefs <- coef(model)
vcov_classical <- vcov(model)
vcov_hc2       <- vcovHC(model, type = "HC2")

# build a table with estimate + both SEs and CIs
coef_tbl <- tibble(
  term = names(coefs),
  estimate = as.numeric(coefs),
  se_classical = sqrt(diag(vcov_classical)),
  se_HC2       = sqrt(diag(vcov_hc2))
) 


# Print coefficients # 

print(kable(coef_tbl,
            format = "latex",
            booktabs = TRUE,
            digits = 10,
            caption = "Estimated coefficients"))

# Calculate the t-statistic for test with beta_1 = 3# 

t_test_a <- coef_tbl%>%
  filter(term == "X1") %>%
  mutate(T_classical = (estimate - 3)/se_classical, 
         T_HC2 = (estimate - 3)/se_HC2)%>%
  select(term, T_classical, T_HC2)

# Print result # 

print(kable(t_test_a,
            format = "latex",
            booktabs = TRUE,
            digits = 10,
            caption = "Result from t-test 1"))


#Investigate residuals between X_1 values#

df$u  <- residuals(model)
df$h <- hatvalues(model)

sum_influence <- df %>%
  group_by(X1, X2) %>%
  summarise(
    n = n(), 
    mean_resid = mean(u),
    mean_h = mean(h),
    .groups = "drop"
  ) %>%
  complete(X1 = c(0,1), X2 = c(0,1))

print(kable(sum_influence,
            format = "latex",
            booktabs = TRUE,
            digits = 10,
            caption = "Leverage and residuals among X1 and X2"))

### b ####

theta_null <- 2
beta1_hat <- coef(model)[2]
beta2_hat <- coef(model)[3]
theta_hat <- beta1_hat/beta2_hat
R <- matrix(c(0, 
              (1/beta2_hat), 
              -beta1_hat/(beta2_hat^2)), 
            ncol=1)

v_theta <- t(R)%*% vcov_classical%*% R
v_theta <- as.numeric(v_theta)
se_theta <- sqrt(v_theta)

# Make t - test # 

t_test_2 <- (theta_hat - theta_null) / se_theta

#### c #### 
df_long_2 <- pivot_longer(df,
                        cols = c(X1, X2),
                        names_to = "Variable",
                        values_to = "X")

# Jitterplots means that we add some noise to all observations to see the difference between them# 

plot_2 <- ggplot(df_long, aes(x = factor(X), y = u)) +
  geom_jitter(width = 0.1, alpha = 0.5) +
  facet_wrap(~Variable) +
  theme_minimal()

print(plot_2)

ggsave(
  filename = "jitter_plot_2.pdf",
  plot     = plot_2,
  width    = 8,
  height   = 6
)

#### d ####

# write a function that calculates jackknife standard errors # 

jackknife_beta1 <- function(df,
                            formula = Y ~ X1 + X2,
                            coef_name = "X1",
                            warn = TRUE) {
  # df: data.frame with your data
  # formula: model formula (default: Y ~ X1 + X2)
  # coef_name: name of coefficient whose jackknife SE you want (exact name in coef(model))
  # warn: whether to print warnings about failures / small successful sample
  
  n <- nrow(df)
  if (n < 2) stop("Need at least 2 observations for jackknife.")
  
  # Fit full model
  full_fit <- tryCatch(lm(formula, data = df), error = function(e) e)
  if (inherits(full_fit, "error")) stop("Full-sample lm() failed: ", full_fit$message)
  
  coefs_full <- coef(full_fit)
  if (!coef_name %in% names(coefs_full)) {
    stop("coef_name '", coef_name, "' not found in full model coefficients: ",
         paste(names(coefs_full), collapse = ", "))
  }
  beta1_full <- as.numeric(coefs_full[coef_name])
  
  # Prepare vector to collect leave-one-out estimates
  theta_lo <- rep(NA_real_, n)
  failed_idx <- integer(0)
  
  for (i in seq_len(n)) {
    # remove i-th observation
    df_minus_i <- df[-i, , drop = FALSE]
    fit_i <- tryCatch(lm(formula, data = df_minus_i), error = function(e) e)
    
    if (inherits(fit_i, "error")) {
      # store NA and remember index
      theta_lo[i] <- NA_real_
      failed_idx <- c(failed_idx, i)
      next
    }
    coef_i <- coef(fit_i)
    if (!coef_name %in% names(coef_i) || is.na(coef_i[coef_name])) {
      theta_lo[i] <- NA_real_
      failed_idx <- c(failed_idx, i)
      next
    }
    theta_lo[i] <- as.numeric(coef_i[coef_name])
  }
  
  # Successful leaveouts
  success_mask <- !is.na(theta_lo)
  m <- sum(success_mask)          # number of successful leave-one-out estimates
  if (m == 0) stop("All leave-one-out fits failed. Cannot compute jackknife.")
  theta_lo_success <- theta_lo[success_mask]
  
  # Jackknife mean of leave-one-out estimates
  theta_dot <- mean(theta_lo_success)
  
  # Jackknife variance formula adjusted for m successful leaveouts:
  # var_jack = (m - 1) / m * sum( (theta_i - theta_dot)^2 )
  # (m should be close to n; if some leaveouts failed, we use m.)
  var_jack <- (m - 1) / m * sum((theta_lo_success - theta_dot)^2)
  se_jack  <- sqrt(var_jack)
  
  # Optional warning about failures and small m
  if (warn) {
    if (length(failed_idx) > 0) {
      warning(sprintf("jackknife: %d leave-one-out fits failed (rows: %s). Using %d successful leaveouts.",
                      length(failed_idx), paste(head(failed_idx, 10), collapse = ", "), m))
    }
    if (m < n) {
      if (warn) message("Note: some leave-one-out fits failed; jackknife adjusted to use only successful leaveouts (m).")
    }
    # caution when few treated observations
    if (any(grepl("^X1$|\\bX1\\b", coef_name) && sum(df$X1 == 1, na.rm = TRUE) < 5)) {
      # only print caution if the user actually used X1 and X1 exists in df
      message("Caution: there are very few observations with X1 == 1; jackknife SE may be unstable.")
    }
  }
  
  # Return a list with diagnostics
  out <- list(
    full_fit = full_fit,
    coef_name = coef_name,
    theta_full = beta1_full,
    theta_lo = theta_lo,             # length n, with NAs for failures
    theta_lo_success = theta_lo_success,
    n = n,
    m_success = m,
    failed_indices = failed_idx,
    theta_dot = theta_dot,
    var_jack = as.numeric(var_jack),
    se_jack = as.numeric(se_jack)
  )
  class(out) <- c("jackknife_beta", class(out))
  return(out)
}

result <- jackknife_beta1(df, formula = Y ~ X1 + X2, coef_name = "X1")

se_jack <- result$se_jack 



###### e ##### 


# Create bootstrap algorithm # 

bootstrap <- function(df, formula = Y ~ X1 + X2, coef_name = "X1",
                               B = 1000, seed = 1, verbose = TRUE) {
  if (!is.null(seed)) set.seed(seed)
  n <- nrow(df)
  beta1_boot <- rep(NA_real_, B)
  
  for (b in seq_len(B)) {
    # sample rows with replacement
    idx <- sample.int(n, size = n, replace = TRUE)
    df_b <- df[idx, , drop = FALSE]
    
    # fit
    fit_b <- tryCatch(lm(formula, data = df_b), error = function(e) e)
    if (inherits(fit_b, "error")) {
      beta1_boot[b] <- NA_real_
      next
    }
    coefs_b <- coef(fit_b)
    if (!coef_name %in% names(coefs_b) || is.na(coefs_b[coef_name])) {
      beta1_boot[b] <- NA_real_
      next
    }
    beta1_boot[b] <- as.numeric(coefs_b[coef_name])
  }
  
  n_success <- sum(!is.na(beta1_boot))
  if (verbose) {
    message(sprintf("B = %d : successful bootstrap draws = %d (failed = %d)",
                    B, n_success, B - n_success))
  }
  # bootstrap standard error (sd of bootstrap estimates)
  se_boot <- sd(beta1_boot, na.rm = TRUE)
  # bootstrap mean estimate
  mean_boot <- mean(beta1_boot, na.rm = TRUE)
  
  list(B = B,
       n = n,
       n_success = n_success,
       beta1_boot = beta1_boot,
       se_boot = se_boot,
       mean_boot = mean_boot)
}

# ------- Run bootstrap for different B values -------
B_values <- c(10, 100, 1000, 10000)

# Run bootstraps 
set.seed(123)  
results <- lapply(B_values, function(B) {
  # you may vary seed if you want different random draws; here I use different seeds for each B for reproducibility
  bootstrap(df = df, formula = Y ~ X1 + X2, coef_name = "X1",
                     B = B, seed = 100 + B, verbose = TRUE)
})

# Build summary table
summary_tbl <- tibble(
  B = sapply(results, `[[`, "B"),
  n_success = sapply(results, `[[`, "n_success"),
  boot_se = sapply(results, `[[`, "se_boot"),
  boot_mean = sapply(results, `[[`, "mean_boot")
)


print(kable(summary_tbl,
            format = "latex",
            booktabs = TRUE,
            digits = 10,
            caption = "Result bootstrap"))


###### f ########

## Redo t -test from a with bootstrap SE ## 
se_boot_beta1 <- summary_tbl$boot_se[4]
t_test_f_1 <- (beta1_hat - 3)/se_boot_beta1

p_value_test_f_1 <- 2 * (1 - pnorm(abs(t_test_f_1)))

#### bootstrap the estimates #### 


# ---------- Parameters ----------
B <- 10000          # bootstrap draws
seed <- 123         # reproducible
coef_name <- "X1"   # name of coefficient of interest
null_val <- 3       # H0: beta1 = null_val
formula <- Y ~ X1 + X2
df_work <- df       # your data frame (already in environment)
# -------------------------------

set.seed(seed)

# Prepare storage for bootstrap t-statistics and raw beta1
t_class_vec <- rep(NA_real_, B)
t_hc2_vec   <- rep(NA_real_, B)
beta1_vec   <- rep(NA_real_, B)

n <- nrow(df_work)

for (b in seq_len(B)) {
  # resample rows with replacement
  idx <- sample.int(n, size = n, replace = TRUE)
  df_b <- df_work[idx, , drop = FALSE]
  
  fit_b <- tryCatch(lm(formula, data = df_b), error = function(e) e)
  if (inherits(fit_b, "error")) {
    # failed fit
    next
  }
  coefs_b <- coef(fit_b)
  # check coefficient presence
  if (!coef_name %in% names(coefs_b) || is.na(coefs_b[coef_name])) next
  beta1_b <- as.numeric(coefs_b[coef_name])
  
  # classical SE for this draw
  # (vcov may still be available; if solve fails etc, we'll skip)
  vcov_b_class <- tryCatch(vcov(fit_b), error = function(e) e)
  if (inherits(vcov_b_class, "error")) next
  if (!(coef_name %in% colnames(vcov_b_class))) next
  se_b_class <- sqrt(vcov_b_class[coef_name, coef_name])
  if (!is.finite(se_b_class) || se_b_class <= 0) next
  
  # HC2 SE for this draw
  vcov_b_hc2 <- tryCatch(vcovHC(fit_b, type = "HC2"), error = function(e) e)
  if (inherits(vcov_b_hc2, "error")) next
  if (!(coef_name %in% colnames(vcov_b_hc2))) next
  se_b_hc2 <- sqrt(vcov_b_hc2[coef_name, coef_name])
  if (!is.finite(se_b_hc2) || se_b_hc2 <= 0) next
  
  # store
  beta1_vec[b] <- beta1_b
  t_class_vec[b] <- (beta1_b - null_val) / se_b_class
  t_hc2_vec[b]   <- (beta1_b - null_val) / se_b_hc2
}

# remove NAs
t_class_success <- t_class_vec[is.finite(t_class_vec)]
t_hc2_success   <- t_hc2_vec[is.finite(t_hc2_vec)]
beta1_success   <- beta1_vec[is.finite(beta1_vec)]

summary(t_class_success)
summary(t_hc2_success)


cat("Bootstrap draw counts:\n")
cat(sprintf(" requested B = %d\n", B))
cat(sprintf(" successful draws for classical t-stat: %d (failed = %d)\n",
            length(t_class_success), B - length(t_class_success)))
cat(sprintf(" successful draws for HC2 t-stat:       %d (failed = %d)\n\n",
            length(t_hc2_success), B - length(t_hc2_success)))

mean(abs(t_hc2_success))
mean(abs(t_class_success))

## Compute p-values from bootstrap 2 ## 

p_value_test_f_2 <- mean(abs(t_class_success) >= abs(t_test_f_1))
p_value_test_f_3 <- mean(abs(t_hc2_success) >= abs(t_test_f_1))in 99

sum_p_values <- tibble(
  Method = c("Bootstrap SE", "Bootsrtap T-stat classical", "Bootstrap T-stat HC2"), 
  `P-value` = c(p_value_test_f_1, p_value_test_f_2, p_value_test_f_3))

print(kable(sum_p_values,
            format = "latex",
            booktabs = TRUE,
            digits = 10,
            caption = "Bootstrap p-values"))


#### g ####

# Normal / bootstrap-SE CI (symmetric) =========
ci_normal <- c(beta1_hat - 1.96 * se_boot_beta1, beta1_hat + 1.96 * se_boot_beta1 )

# Percentile CI #
alpha <- 0.05
beta1_boot_10000 <- results[[4]]$beta1_boot
ci_perc <- quantile(beta1_boot_10000, probs = c(alpha/2, 1 - alpha/2), na.rm = TRUE, type = 6)

# Summary  ci -values # 
ci_table <- tibble(
  Method = c("Bootstrap percentile", "Bootstrap Normal"),
  `Lower bound` = c(ci_perc[1], ci_normal[1]),
  `Upper bound` = c(ci_perc[2], ci_normal[2])
)

print(kable(ci_table,
            format = "latex",
            booktabs = TRUE,
            digits = 10,
            caption = "Bootstrap confidence interval"))


#### h ##### 

# Estimate new and simpler model # 

model_simple <- lm(Y ~ X1, data = df)

beta1_hat_h <- coef(model_simple)["X1"]
se_hat_h <- sqrt(vcov(model_simple)["X1","X1"])

t_obs_h <- (beta1_hat_h - 3.5) / se_hat_h

 # Null imposed income # 
beta_null_h <- 3.5
Y_null_h <- df$Y - beta_null_h * df$X1

# Rerandomize the treatment # 

set.seed(123)

B_h <- 10000
n <- nrow(df)

beta_rand <- numeric(B_h)
t_rand <- numeric(B_h)

for (b in 1:B_h) {
  
  # permute treatment (keep treated count fixed)
  X1_perm <- sample(df$X1, replace = FALSE)
  
  # regression under null outcome
  mod_b <- lm(Y_null_h ~ X1_perm)
  
  beta_b <- coef(mod_b)["X1_perm"]
  se_b <- sqrt(vcov(mod_b)["X1_perm","X1_perm"])
  
  beta_rand[b] <- beta_b
  t_rand[b] <- beta_b / se_b   # under null, coefficient should be 0
}

# Compute RBI p-values # 

p_rand_c <- mean(abs(beta_rand) >= abs(beta1_hat_h - beta_null_h))
p_rand_c <- mean(abs(t_rand) >= abs(t_obs_h))

RBI_results <- tibble(
  Method = c("Rand-c", 
             "Rand-t"),
  `P-value` = c(p_rand_c, p_rand_t)
)

print(kable(RBI_results,
            format = "latex",
            booktabs = TRUE,
            digits = 10,
            caption = "RBI p-values"))
