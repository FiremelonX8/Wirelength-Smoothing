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
