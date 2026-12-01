###############################################################################
##  model_distance.R  --  Chapter 5, the three models with distance (M0-M2)
##
##  Shared by every script of cap5/ through source(). Same economy as Chapter 3
##  (cap3/baseline/R/baseline.R): same parameters, same seed, same draws of
##  A_i(0), H_i(0), K_i(0), L_i(0). Distance d_ij from the grid of grid.R.
##
##  Models (Table tab:d5-models):
##    M0  no distance                          (Chapter 2)
##    M1  friction: flow scaled by d^-mu       (eq:kdotf, eq:ldotf)
##    M2  loss: only d^-mu of a flow arrives   (eq:kdotl, eq:ldotl), births n L^eff
##  The exponent mu is the same for labour and capital, mu_L = mu_K = mu.
##
##  State: log K_i, log L^eff_i, log L_i (in M0 and M1 L^eff = L).
##  Human capital grows at the growth rate of the number of workers, n^H = g^L
##  (ass:Hgrowth), and mobility does not change the number of workers, so
##  H_i(t) = H_i(0) L(t)/L(0).
##
##  Copy of cap5/model_distance.R for Chapter 6: simulate() also takes s and n by year
##  and the levels A_i, H_i of the years of data (Ap, Hp), see "one run" below.
###############################################################################
## Solver: Runge-Kutta 4 with the exact corner of the loss, in every model and for every
## g_A. The loss has a corner where two prices are equal (eq:ldotlplus), and adaptive
## solvers shrink their step without end near the equilibrium. The step is 0.05, shorter
## when the flows are fast: with g_A > 0 wages grow, and so does the speed of the flows.

## ---- parameters of Chapter 3 (Table tab:param) ------------------------------------
N <- 225; alpha <- 0.33; beta <- 0.33; gamma <- 1 - alpha - beta
s0 <- 0.20; delta <- 0.025; n0 <- 0.01; gA0 <- 0.02
phiK <- 0.02; phiL <- 0.20
sd0 <- 0.40; sdA <- 0.20
Tmax <- 600; times <- 0:Tmax; TT <- length(times)

## ---- same draws as cap3/baseline/R/baseline.R -----------------------------------------
set.seed(42)
A0 <- exp(rnorm(N, 0, sdA)); H0 <- exp(rnorm(N, 0, sd0))
K0 <- exp(rnorm(N, 0, sd0)); L0 <- exp(rnorm(N, 0, sd0))

## ---- geography: Euclidean distance between the cells of grid.R -------------------------
D <- as.matrix(dist(xy))                          # xy comes from grid.R, sourced by the caller
fac <- function(mu) { f <- D^(-mu); diag(f) <- 1; f }   # factor d_ij^-mu, one on the diagonal

pos <- function(z) pmax(z, 0)                     # positive part

## ---- one run ------------------------------------------------------------------------
## model: "M0", "M1", "M2". s, n: scalars, vectors of length N, or matrices with one column
## per year: column j + 1 holds during [j, j + 1), the last column holds after the last year.
## Ap, Hp: NULL (A_i(0) e^(g_A t) and H_i(0) L(t)/L(0), as in Chapter 5) or matrices N x J
## with the levels of the J years of data: column j + 1 holds during [j, j + 1) up to
## t = J - 1; from t = J - 1 on, A_i(t) = A_i(J - 1) e^(g_A (t - J + 1)) and
## H_i(t) = H_i(J - 1) L(t)/L(J - 1) (ass:Hgrowth).
## Ap may have more columns than Hp (A_i forecast after the years of data, runs.R): A_i
## follows Ap up to its last column, H_i follows Hp up to its last column and then ass:Hgrowth.
simulate <- function(model, mu = 2, s = s0, n = n0, gA = gA0, K0. = K0, L0. = L0, m_min = 20,
                     Ap = NULL, Hp = NULL) {
  S <- matrix(s, N, NCOL(s)); Nr <- matrix(n, N, NCOL(n))
  W <- if (model == "M0") matrix(1, N, N) else fac(mu)   # factor of distance
  Lt0 <- sum(L0.)
  Jl <- if (is.null(Hp)) 0 else ncol(Hp); JA <- if (is.null(Ap)) 0 else ncol(Ap)
  Lt_last <- NA                                           # L(t) at t = J - 1, set on the way
  j <- 0                                                  # the current year, t in [j, j + 1)
  lev <- function(t, j, Lsum) {                           # A_i(t) and H_i(t)
    if (is.null(Ap)) return(list(A = A0 * exp(gA * t), H = H0 * Lsum / Lt0))
    A <- if (j < JA - 1) Ap[, j + 1] else Ap[, JA] * exp(gA * (t - JA + 1))
    list(A = A, H = if (j < Jl - 1) Hp[, j + 1] else Hp[, Jl] * Lsum / Lt_last)
  }
  rhs <- function(t, x) {
    K <- exp(x[1:N]); Le <- exp(x[N + 1:N]); L <- exp(x[2 * N + 1:N])
    s <- S[, min(j + 1, ncol(S))]; n <- Nr[, min(j + 1, ncol(Nr))]
    lv <- lev(t, j, sum(L)); H <- lv$H
    Y <- lv$A * K^alpha * Le^beta * H^gamma
    r <- alpha * Y / K; w <- beta * Y / Le
    Kt <- sum(K); Let <- sum(Le)
    Gr <- outer(r, r, "-"); Gw <- outer(w, w, "-")              # r_i - r_j, w_i - w_j
    if (model %in% c("M0", "M1")) {                             # what moves arrives whole
      fK <- phiK * K * drop((W * Gr) %*% K) / Kt
      fL <- phiL * Le * drop((W * Gw) %*% Le) / Let
      dK <- s * Y - delta * K + fK
      dLe <- n * L + fL; dL <- dLe                              # L^eff = L
    } else {                                                    # loss on arrival
      Pr <- pos(Gr); Nr. <- pos(-Gr); Pw <- pos(Gw); Nw <- pos(-Gw)
      fK <- phiK * K * drop((W * Pr - Nr.) %*% K) / Kt
      fL <- phiL * Le * drop((W * Pw - Nw) %*% Le) / Let
      fP <- phiL * (Le * drop(Pw %*% L) - L * drop(Nw %*% Le)) / Let   # eq:pdot
      dK <- s * Y - delta * K + fK
      dLe <- n * Le + fL
      dL <- n * L + fP
    }
    c(dK / K, dLe / Le, dL / L)
  }
  ## Runge-Kutta 4. Each unit of time is split into m equal steps, at least m_min = 20 (step
  ## 0.05), and more when the flows are fast: the speed of the flows is about phi_L times the
  ## highest wage, and the step is kept below 0.5 over that speed. A larger m_min checks the step.
  speed <- function(t, x) {
    K <- exp(x[1:N]); Le <- exp(x[N + 1:N]); L <- exp(x[2 * N + 1:N])
    lv <- lev(t, j, sum(L))
    Y <- lv$A * K^alpha * Le^beta * lv$H^gamma
    phiL * max(beta * Y / Le) + phiK * max(alpha * Y / K)
  }
  x <- c(log(K0.), log(L0.), log(L0.)); X <- matrix(NA, TT, 3 * N); X[1, ] <- x; t <- 0
  for (k in 2:TT) {
    j <- times[k - 1]                                           # the year of this step
    if (j == Jl - 1) Lt_last <- sum(exp(x[2 * N + 1:N]))
    m <- max(m_min, ceiling(speed(t, x) / 0.5)); dt <- 1 / m
    for (i in 1:m) {
      k1 <- rhs(t, x); k2 <- rhs(t + dt / 2, x + dt / 2 * k1)
      k3 <- rhs(t + dt / 2, x + dt / 2 * k2); k4 <- rhs(t + dt, x + dt * k3)
      x <- x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t <- t + dt
    }
    t <- times[k]; X[k, ] <- x
  }
  stopifnot(all(is.finite(X)))
  K <- t(exp(X[, 1:N])); Le <- t(exp(X[, N + 1:N])); L <- t(exp(X[, 2 * N + 1:N]))
  Kt <- colSums(K); Let <- colSums(Le); Lt <- colSums(L)
  if (Jl > 0 && is.na(Lt_last) && TT >= Jl) Lt_last <- Lt[Jl]       # a run that ends at t = J - 1
  lvs <- lapply(seq_len(TT), function(k) lev(times[k], times[k], Lt[k]))
  H <- sapply(lvs, `[[`, "H"); A <- sapply(lvs, `[[`, "A")
  Y <- A * K^alpha * Le^beta * H^gamma; Yt <- colSums(Y)
  r <- alpha * Y / K; w <- beta * Y / Le
  piK <- sweep(K, 2, Kt, "/"); piL <- sweep(Le, 2, Let, "/")
  ## capital and labour lost on the way at each date: phi_K chi^K K, phi_L chi^L L^eff
  lossK <- lossL <- rep(0, TT); VL <- WL <- rep(NA, TT)
  if (model == "M2") for (k in 1:TT) {
    Gr <- outer(r[, k], r[, k], "-"); Gw <- outer(w[, k], w[, k], "-")
    lossK[k] <- phiK * sum(K[, k] * drop(((1 - W) * pos(Gr)) %*% K[, k])) / Kt[k]
    chiL_i <- drop(((1 - W) * pos(Gw)) %*% piL[, k])           # eq:chiL
    lossL[k] <- phiL * Let[k] * sum(piL[, k] * chiL_i)
    wbar <- beta * Yt[k] / Let[k]
    VL[k] <- sum(piL[, k] * (w[, k] - wbar)^2)                  # gain of moving labour, eq:gain
    WL[k] <- sum(piL[, k] * w[, k] * chiL_i)                    # value of the labour lost
  }
  trap <- function(v) c(0, cumsum((v[-1] + v[-TT]) / 2))      # integral from 0 to t
  list(model = model, mu = mu, gA = gA, K = K, Le = Le, L = L, H = H, Y = Y,
       Kt = Kt, Let = Let, Lt = Lt, Yt = Yt, r = r, w = w, piK = piK, piL = piL,
       e = Le / L, HLe = colSums(H) / Let, HL = colSums(H) / Lt, y = Y / (L + H),
       lossK = trap(lossK), lossL = trap(lossL), VL = VL, WL = WL,
       YK = Yt / Kt, psi = A * H^gamma)
}

## ---- e_i at the last date against the formula of Chapter 4 (different birth rates n) ----
## arrivals: P_ij = (w_i - w_j)^+, pi^L_j, rho_ij = d_ij^-mu; regions taken from the lowest wage up.
## eq:edot = 0 fixes e_i/e_j, the lowest wage keeps its simulated e_i (the level is free).
e_formula <- function(x, n, mu = 2) {
  k <- ncol(x$w); w <- x$w[, k]; p <- x$piL[, k]; rho <- fac(mu)
  P <- pos(outer(w, w, "-")); e <- rep(NA, N)
  for (i in order(w)) {
    a <- phiL * sum(P[i, ] * p * rho[i, ])
    b <- phiL * sum(P[i, ] * p / ifelse(is.na(e), 1, e))
    e[i] <- if (b == 0) x$e[i, k] else a / b
  }
  e
}

## ---- output per head y_i = Y_i/(L_i + H_i), as in Chapter 3 (eq:base-y) ------------------
## ends: one run per model, each taken at its last date. Returns one row per model and
## draws the map of y_i relative to the mean (share_map of grid.R, N y_i / sum y).
## y_i = (w_i / beta) (L_i^eff / P_i): Moran's I of the wage and of workers per head
## shows whether the two parts are clustered on the grid.
output_per_head <- function(ends, map_file) {
  last <- function(x) ncol(x$y)
  y0 <- ends$M0$y[, last(ends$M0)]; Y0 <- function(x, k) sum(x$Y[, k]) / sum(x$L[, k] + x$H[, k])
  tab <- data.frame(model = names(ends), t(sapply(ends, function(x) { k <- last(x); y <- x$y[, k]
    P <- x$L[, k] + x$H[, k]
    c(T_end = k - 1, sd_log_y_0 = sd(log(x$y[, 1])), sd_log_y_T = sd(log(y)), moran_y = moran(y),
      moran_w = moran(x$w[, k]), moran_LP = moran(x$Le[, k] / P), cor_w_LP = cor(log(x$w[, k]), log(x$Le[, k] / P)),
      y_agg_rel_M0 = Y0(x, k) / Y0(ends$M0, last(ends$M0)),
      max_gap_y = max(abs(log(y / y0))), median_gap_y = median(abs(log(y / y0))),
      cor_gap_y_e = if (sd(x$e[, k]) > 0) cor(log(y / y0), log(x$e[, k])) else NA) })), row.names = NULL)
  share_map(map_file, setNames(lapply(ends, function(x) { y <- x$y[, last(x)]; y / sum(y) }),
                               paste0("y_i, ", names(ends))), w = 1800, h = 520)
  tab
}

## ---- closed form with common rates (eq:fclosed, eq:dclosedK, eq:dclosedL) -------------
pi_eq <- function(psi) { v <- psi^(1 / gamma); v / sum(v) }
dist_eq <- function(pi_sim, pi_star) apply(abs(log(sweep(pi_sim, 1, pi_star, "/"))), 2, max)
half_life <- function(d) times[which(d <= d[1] / 2)[1]]
sdl <- function(M) apply(log(M), 2, sd)

## ---- figure helpers: three panels in a row, M0, M1, M2 -------------------------------
models <- c("M0", "M1", "M2")
mod_lab <- c(M0 = "M0, no distance", M1 = "M1, friction", M2 = "M2, loss")
mod_col <- c(M0 = "black", M1 = "#1b6ca8", M2 = "#d1495b")
col0 <- "#d1495b"; col1 <- "#1b6ca8"                                       # g_A = 0 red, g_A > 0 blue

## ---- runs with a shorter horizon ------------------------------------------------------
## With g_A > 0 the flows get faster and faster, and the number of steps grows with the
## wages. The runs with g_A > 0 stop at T = 250, when the shares have arrived.
T_gA <- 250
run_T <- function(Tend, ...) {
  old <- list(times, TT); times <<- 0:Tend; TT <<- Tend + 1
  on.exit({ times <<- old[[1]]; TT <<- old[[2]] })
  simulate(...)
}
