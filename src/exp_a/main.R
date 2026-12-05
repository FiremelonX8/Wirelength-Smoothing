# 1 - FUNCTIONS ---
library(ggplot2)
# The HPWL function basically turns into max(x) - min(x) being x the set of
# x-coordinates of the pins in the net analysed in this unidimensional case.
hpwl <- function(x) max(x) - min(x)

# Stable versions: subtract max/min before exponentiating
lse_wl <- function(x, g) {
    m <- max(x); l <- min(x)
    (m + g * log(sum(exp((x - m) / g)))) +
        (-l + g * log(sum(exp(-(x - l) / g))))
}

wa_wl <- function(x, g) {
    m <- max(x); l <- min(x)
    wp <- exp((x - m) / g)      # weights for the max side
    wn <- exp(-(x - l) / g)     # weights for the min side
    sum(x * wp) / sum(wp) - sum(x * wn) / sum(wn)
}

# Naive versions: no stability trick (used in step 4)
lse_naive <- function(x, g) g * (log(sum(exp(x / g))) + log(sum(exp(-x / g))))
wa_naive  <- function(x, g) {
    sum(x * exp(x / g)) / sum(exp(x / g)) - sum(x * exp(-x / g)) / sum(exp(-x / g))
}

# 2 - SANITY CHECKS ---
set.seed(42)
x <- runif(10)
for (g in c(1, 0.1, 0.01)) {
    cat(g, hpwl(x), lse_wl(x, g), wa_wl(x, g), "\n")
}

# 3 - ERROR VS GAMMA AND PIN COUNT ---
ns     <- c(2, 5, 10, 50, 200)
gammas <- 10^seq(-3, 0, length.out = 30)
reps   <- 500

run <- function(n, g, reps) {
    e <- replicate(reps, {
                       x <- runif(n); h <- hpwl(x)
                       c(lse_wl(x, g) - h, wa_wl(x, g) - h)
})
    # tolerance guards against rounding error
    stopifnot(all(e[1, ] >= -1e-12), all(e[1, ] <= 2 * g * log(n) + 1e-12),  # LSE bound
              all(e[2, ] <= 1e-12))                                          # WA never above HPWL
    data.frame(n = n, gamma = g,
               lse_err = mean(abs(e[1, ])), wa_err = mean(abs(e[2, ])),
               bound = 2 * g * log(n))
}

res <- do.call(rbind, lapply(ns, function(n)
                             do.call(rbind, lapply(gammas, function(g) run(n, g, reps)))))

library(ggplot2)
long <- rbind(
              data.frame(res[, c("n", "gamma")], model = "LSE", err = res$lse_err),
              data.frame(res[, c("n", "gamma")], model = "WA",  err = res$wa_err))

ggplot(long, aes(gamma, err, colour = model)) +
    geom_line() +
    geom_line(data = res, aes(gamma, bound), colour = "grey40",
              linetype = "dashed", inherit.aes = FALSE) +
    scale_x_log10() + scale_y_log10() +
    facet_wrap(~ n, labeller = label_both) +
    labs(x = expression(gamma), y = "mean absolute error vs HPWL")

# NAIVE VERSION MUST BREAK
x <- runif(10)
sapply(gammas, function(g) c(naive_lse = lse_naive(x, g), naive_wa = wa_naive(x, g)))
