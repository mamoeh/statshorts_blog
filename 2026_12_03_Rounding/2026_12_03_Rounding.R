# ----- Further arguments against conventional rounding for SDC -----
# M. Möhler, Dec. 2026

library(dplyr)
library(ggplot2)
library(latex2exp)


# ----- Rounding bias via Poisson model -----

b <- 5     # rounding base
k <- 1:100 # frequencies / outcomes

lams <- seq(0.1, 3*b, by = 0.1) # Poisson parameters to test

res  <- vector("numeric", length(lams))
for(i in 1:length(lams)) {
  
  probs <- dpois(k, lams[i]) # probabilities for outcomes, given lambda
  
  pup   <- sum(probs[(k %% b) > b/2])
  pdown <- sum(probs[(k %% b) < b/2 & (k %% b) > 0])
  
  res[i] <- pdown - pup # how many times more often round down than up?
}

resdf <- data.frame(lambda  = lams,
                    netdown = res)

ggplot(resdf, aes(lambda, netdown)) +
  geom_line() +
  geom_hline(yintercept = 0, lty = "dashed", color = "blue") +
  theme_minimal() +
  xlab(TeX("$\\lambda$")) + ylab("rounding-off bias")


# ----- Simulating effect of rounding bias -----
 
R <- 100              # no. of simulation runs
m <- 80               # no. of summands
b <- 5                # rounding base
lambdas <- c(1, 2, 5) # lambdas to test

res_sim <- expand.grid(lams     = lambdas, 
                       run      = 1:R,
                       sum_true = NA, 
                       sum_rd   = NA)

set.seed(2026)
for(l in 1:length(lambdas)) {
  
  for(r in 1:R) {
    
    x <- rpois(m, lambda = lambdas[l]) # draw count from Poisson distr.
    
    x_r <- round(x / b) * b # round to multiple of b
    
    # sum original and rounded counts respectively
    res_sim[res_sim$lams == lambdas[l] & res_sim$run == r, 
            c("sum_true", "sum_rd")] <- c(sum(x), sum(x_r))
  }
}

res_sim$rbias  <- (res_sim$sum_rd - res_sim$sum_true) / res_sim$sum_true
res_sim$labels <- paste("lambda =", res_sim$lams)

ggplot(res_sim, aes(sum_true, sum_rd)) +
  geom_point(color = "orange", cex = .2) +
  geom_abline(intercept = 0, slope = 1, lty = "dashed") +
  facet_wrap(~labels) +
  xlim(0, 460) + ylim(0, 460) +
  theme_minimal() +
  xlab("sum of true counts") + ylab("sum of rounded counts")

# relative biases
res_sim |>
  group_by(lams) |>
  summarise(mrb = mean(rbias))

