# =====================================================================
# Experiment B: toy analytical placer, LSE vs WA wirelength smoothing
# Base R only (no extra packages needed).
#
# Usage:   Rscript experiment_B_toy_placer.R
#          (or open in RStudio and source() it)
# Output:  folder "expB_out" with results.csv and expB_summary.png
# Tiny smoke test:  EXPB_QUICK=1 Rscript experiment_B_toy_placer.R
# =====================================================================

QUICK <- Sys.getenv("EXPB_QUICK") == "1"

cfg <- list(
  seed        = 1,
  n_cells     = if (QUICK) 60  else 200,
  n_pads      = if (QUICK) 12  else 24,
  n_nets      = if (QUICK) 90  else 300,
  max_deg     = 5,
  util        = 0.30,   # fraction of the unit square covered by cells
  mu          = 20,     # overlap-penalty weight, identical in every run
  gammas      = if (QUICK) c(0.1, 0.03) else c(0.3, 0.1, 0.03, 0.01, 0.003),
  n_init      = if (QUICK) 1 else 3,       # random initial placements
  init_sd     = 0.15,   # std. dev. of the initial cloud around the centre
  max_iter    = if (QUICK) 500 else 5000,
  gtol        = 1e-2,   # converged when ||grad mapping|| < gtol * its first value
  safety      = 0.5,    # step used = safety * largest stable step
  probe_iter  = 150,    # iterations used to test whether a step is stable
  do_hessian  = TRUE,   # lambda_max of the Hessian for the first init only
  out_dir     = "expB_out"
)

# ---------------------------------------------------------------------
# 1. Random netlist: n_cells movable cells, n_pads fixed pads on the
#    boundary of the unit square, nets with 2..max_deg pins.
# ---------------------------------------------------------------------
make_netlist <- function(n_cells, n_pads, n_nets, max_deg, seed) {
  set.seed(seed)
  n_nodes <- n_cells + n_pads
  tt   <- 4 * (seq_len(n_pads) - 1) / n_pads
  side <- floor(tt); s <- tt - side
  pad_xy <- cbind(
    x = ifelse(side == 0, s, ifelse(side == 1, 1, ifelse(side == 2, 1 - s, 0))),
    y = ifelse(side == 0, 0, ifelse(side == 1, s, ifelse(side == 2, 1, 1 - s))))

  p <- 1 / seq_len(max_deg - 1)^2             # small nets are more common
  nets <- vector("list", n_nets)
  for (m in seq_len(n_nets)) {
    deg   <- sample(2:max_deg, 1, prob = p / sum(p))
    first <- sample.int(n_cells, 1)           # every net has >= 1 movable cell
    nets[[m]] <- c(first, sample(setdiff(seq_len(n_nodes), first), deg - 1))
  }
  for (v in setdiff(seq_len(n_nodes), unlist(nets))) {   # connect orphans
    nets[[length(nets) + 1]] <- c(v, sample(setdiff(seq_len(n_cells), v), 1))
  }
  K   <- max(lengths(nets))
  idx <- matrix(NA_integer_, length(nets), K)
  for (m in seq_along(nets)) idx[m, seq_along(nets[[m]])] <- nets[[m]]
  valid <- !is.na(idx)
  list(idx = idx, valid = valid, pin_node = idx[valid], pad_xy = pad_xy,
       n_cells = n_cells, n_pads = n_pads, n_nodes = n_nodes)
}

# row-wise max / min of a matrix that has NA padding
row_ext <- function(C, fun)
  do.call(fun, c(lapply(seq_len(ncol(C)), function(k) C[, k]), na.rm = TRUE))

# true HPWL of a placement (pos: n_nodes x 2)
hpwl_true <- function(pos, nl) {
  s <- 0
  for (d in 1:2) {
    C <- matrix(pos[, d][nl$idx], nrow = nrow(nl$idx))
    s <- s + sum(row_ext(C, pmax) - row_ext(C, pmin))
  }
  s
}

# ---------------------------------------------------------------------
# 2. Smoothed wirelength in ONE dimension, with analytic gradient.
#    Stable form: every exponent is <= 0, so nothing overflows.
# ---------------------------------------------------------------------
wl_dim <- function(c_all, nl, model, g) {
  C     <- matrix(c_all[nl$idx], nrow = nrow(nl$idx))
  valid <- nl$valid
  Cmax  <- row_ext(C, pmax); Cmin <- row_ext(C, pmin)
  Ep <- exp((C - Cmax) / g);  Ep[!valid] <- 0
  En <- exp(-(C - Cmin) / g); En[!valid] <- 0
  Sp <- rowSums(Ep); Sn <- rowSums(En)

  if (model == "LSE") {
    val <- sum((Cmax + g * log(Sp)) + (-Cmin + g * log(Sn)))
    G   <- Ep / Sp - En / Sn
  } else {  # WA
    C0 <- C; C0[!valid] <- 0
    Wp <- rowSums(C0 * Ep) / Sp         # weighted average biased to the max
    Wn <- rowSums(C0 * En) / Sn         # weighted average biased to the min
    val <- sum(Wp - Wn)
    G   <- (Ep / Sp) * (1 + (C0 - Wp) / g) - (En / Sn) * (1 - (C0 - Wn) / g)
  }
  G[!valid] <- 0
  gnode <- numeric(nl$n_nodes)
  rs <- rowsum(G[valid], nl$pin_node)
  gnode[as.integer(rownames(rs))] <- rs[, 1]
  list(val = val, gnode = gnode)
}

# ---------------------------------------------------------------------
# 3. Spreading penalty (same in every run): cells are discs of radius r,
#    penalty = sum over pairs of max(0, 2r - dist)^2.
# ---------------------------------------------------------------------
overlap <- function(P, d0) {
  dx <- outer(P[, 1], P[, 1], "-"); dy <- outer(P[, 2], P[, 2], "-")
  D <- sqrt(dx^2 + dy^2); D[D < 1e-12] <- 1e-12
  V <- pmax(d0 - D, 0); diag(V) <- 0
  W <- V / D
  list(val  = 0.5 * sum(V^2),
       grad = -2 * cbind(rowSums(W * dx), rowSums(W * dy)))
}

# ---------------------------------------------------------------------
# 4. Full objective  f(P) = WL_smooth(P) + mu * overlap(P)
#    P is an n_cells x 2 matrix of cell centres.
# ---------------------------------------------------------------------
make_fg <- function(nl, mu, d0) {
  N <- nl$n_cells
  function(P, model, g, hp = FALSE) {
    pos <- rbind(P, nl$pad_xy)
    grad <- matrix(0, N, 2); wl <- 0
    for (d in 1:2) {
      r <- wl_dim(pos[, d], nl, model, g)
      wl <- wl + r$val
      grad[, d] <- r$gnode[1:N]
    }
    ov <- overlap(P, d0)
    list(f = wl + mu * ov$val, grad = grad + mu * ov$grad,
         ov = ov$val, hp = if (hp) hpwl_true(pos, nl) else NA_real_)
  }
}

# ---------------------------------------------------------------------
# 5. Projected gradient descent (fixed step, clipped to the unit square)
#    "stable" = objective never increased.
# ---------------------------------------------------------------------
run_gd <- function(fg, P0, model, g, alpha, max_iter, gtol, mu, track = FALSE) {
  P <- P0
  r <- fg(P, model, g, hp = track)
  hist_F <- if (track) numeric(max_iter + 1) else NULL   # true objective
  if (track) hist_F[1] <- r$hp + mu * r$ov
  pg0 <- NA_real_; stable <- TRUE; conv <- FALSE; k <- 0
  while (k < max_iter) {
    Pn <- pmin(pmax(P - alpha * r$grad, 0), 1)
    rn <- fg(Pn, model, g, hp = track)
    if (!is.finite(rn$f) || rn$f > r$f + 1e-9 * abs(r$f)) { stable <- FALSE; break }
    pg <- sqrt(sum((P - Pn)^2)) / alpha
    if (is.na(pg0)) pg0 <- pg
    P <- Pn; r <- rn; k <- k + 1
    if (track) hist_F[k + 1] <- r$hp + mu * r$ov
    if (pg < gtol * pg0) { conv <- TRUE; break }
  }
  fin <- fg(P, model, g, hp = TRUE)
  list(P = P, f = fin$f, hp = fin$hp, ov = fin$ov, iters = k,
       stable = stable, converged = conv,
       hist_F = if (track) hist_F[1:(k + 1)] else NULL)
}

# largest step that keeps the objective decreasing (bisection in log scale)
find_alpha_max <- function(fg, P0, model, g, probe_iter) {
  ok <- function(a) run_gd(fg, P0, model, g, a, probe_iter, 0, 0)$stable
  lo <- 1e-6; hi <- 4
  if (ok(hi)) return(hi)
  for (i in 1:10) { mid <- sqrt(lo * hi); if (ok(mid)) lo <- mid else hi <- mid }
  lo
}

# finite-difference Hessian of f (built from the analytic gradient)
hess_fd <- function(fg, P, model, g, eps = 1e-5) {
  N <- nrow(P); n <- 2 * N
  H <- matrix(0, n, n)
  for (i in seq_len(n)) {
    e <- matrix(0, N, 2); e[i] <- eps
    H[, i] <- (as.vector(fg(P + e, model, g)$grad) -
               as.vector(fg(P - e, model, g)$grad)) / (2 * eps)
  }
  (H + t(H)) / 2
}
lambda_max <- function(H) max(eigen(H, symmetric = TRUE, only.values = TRUE)$values)

# ---------------------------------------------------------------------
# 6. Test the gradient before trusting anything else
# ---------------------------------------------------------------------
check_gradient <- function(fg, N) {
  set.seed(99)
  P <- cbind(runif(N, .3, .7), runif(N, .3, .7))
  for (model in c("LSE", "WA")) {
    r  <- fg(P, model, 0.05)
    ii <- sample(2 * N, 20)
    num <- sapply(ii, function(i) {
      e <- matrix(0, N, 2); e[i] <- 1e-5
      (fg(P + e, model, 0.05)$f - fg(P - e, model, 0.05)$f) / 2e-5
    })
    ana <- as.vector(r$grad)[ii]
    err <- max(abs(num - ana) / (1 + abs(ana)))
    cat(sprintf("gradient check %-3s: max relative error = %.2e\n", model, err))
    stopifnot(err < 1e-5)
  }
}

# =====================================================================
# MAIN
# =====================================================================
dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
nl <- make_netlist(cfg$n_cells, cfg$n_pads, cfg$n_nets, cfg$max_deg, cfg$seed)
N  <- nl$n_cells
r_cell <- sqrt(cfg$util / (N * pi))       # disc radius for the chosen utilisation
d0 <- 2 * r_cell                          # minimum centre distance
fg <- make_fg(nl, cfg$mu, d0)

cat(sprintf("Netlist: %d cells, %d pads, %d nets (max %d pins). d0 = %.4f\n",
            N, nl$n_pads, nrow(nl$idx), ncol(nl$idx), d0))
check_gradient(fg, N)

rows <- list(); hist_store <- list()
t_start <- Sys.time()
for (init in seq_len(cfg$n_init)) {
  set.seed(1000 + init)
  # all cells start in a cloud around the centre, as in real placers
  P0 <- cbind(pmin(pmax(rnorm(N, .5, cfg$init_sd), 0), 1),
              pmin(pmax(rnorm(N, .5, cfg$init_sd), 0), 1))
  for (model in c("LSE", "WA")) for (g in cfg$gammas) {
    amax  <- find_alpha_max(fg, P0, model, g, cfg$probe_iter)
    alpha <- cfg$safety * amax
    repeat {
      run <- run_gd(fg, P0, model, g, alpha, cfg$max_iter, cfg$gtol, cfg$mu, track = TRUE)
      if (run$stable || alpha < 1e-8) break
      alpha <- alpha / 2                    # step was too optimistic: retry
    }
    lam0 <- lam1 <- NA_real_
    if (cfg$do_hessian && init == 1) {
      lam0 <- lambda_max(hess_fd(fg, P0, model, g))
      lam1 <- lambda_max(hess_fd(fg, run$P, model, g))
    }
    rows[[length(rows) + 1]] <- data.frame(
      init = init, model = model, gamma = g, alpha_max = amax, alpha_used = alpha,
      iters = run$iters, converged = run$converged, hpwl = run$hp,
      overlap = run$ov, F_true = run$hp + cfg$mu * run$ov,
      lambda_max_start = lam0, lambda_max_end = lam1)
    hist_store[[paste(init, model, g)]] <- run$hist_F
    cat(sprintf("init %d | %-3s | gamma %-6g | alpha_max %.2e | iters %4d%s | F_true %.3f (HPWL %.3f, overlap %.2e)\n",
                init, model, g, amax, run$iters,
                if (run$converged) " " else "*", run$hp + cfg$mu * run$ov, run$hp, run$ov))
  }
}
cat(sprintf("Total time: %.1f s   (* = did not reach gtol within max_iter)\n",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))

res <- do.call(rbind, rows)
write.csv(res, file.path(cfg$out_dir, "results.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# 7. Plots (base R)
# ---------------------------------------------------------------------
cols <- c(LSE = "#0072B2", WA = "#D55E00")
agg  <- aggregate(cbind(F_true, iters, alpha_max) ~ model + gamma, data = res, FUN = mean)
png(file.path(cfg$out_dir, "expB_summary.png"), width = 1500, height = 1100, res = 130)
par(mfrow = c(2, 2), mar = c(4.4, 4.6, 2.6, 1))

draw_panel <- function(ycol, ylab, main, logy = FALSE, hollow_nonconv = FALSE,
                       lpos = "topright") {
  lg <- paste0("x", if (logy) "y" else "")
  plot(res$gamma, res[[ycol]], log = lg, type = "n",
       xlab = expression(gamma), ylab = ylab, main = main)
  for (m in names(cols)) {
    a <- agg[agg$model == m, ]; a <- a[order(a$gamma), ]
    lines(a$gamma, a[[ycol]], col = cols[m], lwd = 2)
    s <- res[res$model == m, ]
    pch <- if (hollow_nonconv) ifelse(s$converged, 16, 1) else 16
    points(s$gamma, s[[ycol]], col = adjustcolor(cols[m], 0.6), pch = pch)
  }
  legend(lpos, legend = names(cols), col = cols, lwd = 2, bty = "n")
}
draw_panel("F_true", "HPWL + mu * overlap (exact HPWL)", "True objective reached",
           lpos = "topleft")
draw_panel("iters", "iterations",       "Iterations to converge (hollow = not converged)",
           logy = TRUE, hollow_nonconv = TRUE)
draw_panel("alpha_max", "largest stable step", "Stability limit of gradient descent",
           logy = TRUE, lpos = "topleft")
if (cfg$do_hessian) {
  s <- res[!is.na(res$lambda_max_start), ]
  for (m in names(cols)) {
    a <- s[s$model == m, ]; a <- a[order(a$gamma), ]
    lines(a$gamma, 2 / a$lambda_max_start, col = cols[m], lty = 2)
  }
  legend("bottomright", legend = "dashed: 2 / lambda_max (start)", bty = "n", cex = 0.8)
}

g_demo <- sort(cfg$gammas)[ceiling(length(cfg$gammas) / 2)]
hs <- lapply(names(cols), function(m) hist_store[[paste(1, m, g_demo)]])
plot(NA, xlim = c(1, max(lengths(hs))), ylim = range(unlist(hs)), log = "x",
     xlab = "iteration", ylab = "true objective (HPWL + mu * overlap)",
     main = bquote("Convergence, " * gamma == .(g_demo) * ", init 1"))
for (i in seq_along(hs)) lines(seq_along(hs[[i]]), hs[[i]], col = cols[i], lwd = 2)
legend("topright", legend = names(cols), col = cols, lwd = 2, bty = "n")
dev.off()

cat("Saved:", file.path(cfg$out_dir, c("results.csv", "expB_summary.png")), "\n")
