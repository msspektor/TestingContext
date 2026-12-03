#!/usr/bin/env Rscript

ARGS    <- commandArgs(trailingOnly = TRUE)
STAGE   <- if (length(ARGS) && !startsWith(ARGS[1], "--")) ARGS[1] else "all"
FORCE   <- "--force" %in% ARGS
ROOT    <- normalizePath(if ("--root" %in% ARGS) ARGS[match("--root", ARGS) + 1] else ".", mustWork = TRUE)
WORKERS <- if ("--workers" %in% ARGS) as.integer(ARGS[match("--workers", ARGS) + 1]) else NA_integer_

S <- list(
  seed            = 20261201,
  n_cores         = 6,
  alpha           = 0.05,
  participants    = NULL,
  run_bf          = TRUE,

  B_rpm           = 50000,
  dirichlet_prior = 1,

  B_sh            = 1000,
  n_starts_obs    = 200,
  n_starts_boot   = 30,
  sh_proj_scale   = "n",
  sh_boot_min_g2  = 0,
  ic_middle       = "C",

  cap_step        = 0.01,
  cap_tol         = 0.5,
  n_starts_cap    = 30,

  zero_tol        = 1e-7,
  zero_tol_sh     = 1e-6,
  tie_tol         = 1e-6
)

if (!is.na(WORKERS)) S$n_cores <- WORKERS

stopifnot(S$sh_proj_scale %in% c("n", "equal"), S$ic_middle %in% c("A", "B", "C"), S$cap_tol > 0, S$cap_step > 0, S$B_rpm >= 1, S$B_sh >= 1)

tab <- read.csv(file.path(ROOT, "results", "choice_counts.csv"), check.names = FALSE)

idx_part <- if (is.null(S$participants)) seq_len(nrow(tab)) else as.integer(S$participants)
stopifnot(all(idx_part >= 1), all(idx_part <= nrow(tab)))

all_perms <- function(v) {
  if (length(v) <= 1) return(list(v))
  out <- list()
  for (i in seq_along(v)) {
    for (p in all_perms(v[-i])) out[[length(out) + 1]] <- c(v[i], p)
  }
  out
}

first_choice <- function(perm, avail) avail[which.min(match(avail, perm))]

build_model <- function(opts, sets, odd = NULL) {
  perms <- all_perms(opts)
  R     <- length(perms)
  sizes <- vapply(sets, length, integer(1))
  first <- cumsum(c(0, sizes[-length(sizes)]))
  ncell <- sum(sizes)
  M0    <- matrix(0, ncell, R)
  tern  <- list()
  for (si in seq_along(sets)) {
    s <- sets[[si]]
    stopifnot(all(s %in% opts))
    for (r in seq_len(R)) {
      M0[first[si] + match(first_choice(perms[[r]], s), s), r] <- 1
    }
    if (!is.null(odd) && !is.na(odd[si])) {
      stopifnot(length(s) == 3, odd[si] %in% s)
      o    <- odd[si]
      pair <- setdiff(s, o)
      Mx   <- matrix(0, 3, R)
      Mr   <- matrix(0, 3, R)
      for (r in seq_len(R)) {
        for (keep in pair) {
          i <- match(first_choice(perms[[r]], c(keep, o)), s)
          Mx[i, r] <- Mx[i, r] + 0.5
        }
        Mr[match(first_choice(perms[[r]], pair), s), r] <- 1
      }
      rows <- first[si] + 1:3
      tern[[length(tern) + 1]] <- list(rows = rows, M0t = M0[rows, , drop = FALSE],
                                        Mx = Mx, Mr = Mr, set = si, odd = o, pair = pair)
    }
  }
  set_rows <- lapply(seq_along(sets), function(si) first[si] + seq_len(sizes[si]))
  is_tern  <- rep(FALSE, ncell)
  for (tn in tern) is_tern[tn$rows] <- TRUE
  bin_rows <- which(!is_tern)
  list(M0 = M0, M0b = M0[bin_rows, , drop = FALSE], tern = tern, n_tern = length(tern),
       set_rows = set_rows, bin_rows = bin_rows, R = R, ncell = ncell, perms = perms,
       sets = sets, sizes = sizes)
}

rowmul <- function(M, v) M * rep(v, each = nrow(M))

col_max <- function(M) {
  m <- M[1, ]
  if (nrow(M) > 1) for (i in 2:nrow(M)) m <- pmax(m, M[i, ])
  m
}

em_data <- function(Y, mod) {
  if (!is.matrix(Y)) Y <- matrix(as.numeric(Y), ncol = 1)
  storage.mode(Y) <- "double"
  stopifnot(nrow(Y) == mod$ncell)
  Nset <- Y
  for (rows in mod$set_rows) {
    Nset[rows, ] <- rep(colSums(Y[rows, , drop = FALSE]), each = length(rows))
  }
  if (any(!(Nset > 0))) stop("every choice set needs at least one observation")
  pos   <- Y > 0
  ylogy <- matrix(0, nrow(Y), ncol(Y))
  ylogy[pos] <- Y[pos] * log(Y[pos] / Nset[pos])
  list(Y = Y, Ntot = colSums(Y), const = colSums(ylogy),
       nt = lapply(mod$tern, function(tn) colSums(Y[tn$rows, , drop = FALSE])))
}

sub_data <- function(D, keep) {
  list(Y = D$Y[, keep, drop = FALSE], Ntot = D$Ntot[keep], const = D$const[keep],
       nt = lapply(D$nt, function(v) v[keep]))
}

sub_state <- function(st, keep) {
  list(PI = st$PI[, keep, drop = FALSE],
       W  = lapply(st$W, function(w) w[, keep, drop = FALSE]))
}

apply_cap <- function(Wt, cap) {
  if (cap >= 1) return(Wt)
  low <- Wt[1, ] < 1 - cap
  low[is.na(low)] <- FALSE
  if (any(low)) {
    rest  <- Wt[2, low] + Wt[3, low]
    scale <- ifelse(rest > 0, cap / rest, 0)
    Wt[2, low] <- Wt[2, low] * scale
    Wt[3, low] <- Wt[3, low] * scale
    Wt[1, low] <- 1 - cap
  }
  Wt
}

em_step <- function(st, D, mod, cap, want_viol = TRUE) {
  PI <- st$PI
  P  <- mod$M0 %*% PI
  nT <- mod$n_tern
  Q  <- vector("list", nT)
  for (j in seq_len(nT)) {
    tn <- mod$tern[[j]]
    w  <- st$W[[j]]
    q1 <- P[tn$rows, , drop = FALSE]
    q2 <- tn$Mx %*% PI
    q3 <- tn$Mr %*% PI
    P[tn$rows, ] <- rowmul(q1, w[1, ]) + rowmul(q2, w[2, ]) + rowmul(q3, w[3, ])
    Q[[j]] <- list(q1, q2, q3)
  }
  Ps <- pmax(P, 1e-300)
  g2 <- 2 * (D$const - colSums(D$Y * log(Ps)))
  Rm <- D$Y / Ps
  G  <- crossprod(mod$M0b, Rm[mod$bin_rows, , drop = FALSE])
  Wn <- vector("list", nT)
  viol <- if (want_viol) rep(-Inf, ncol(P)) else NULL
  for (j in seq_len(nT)) {
    tn <- mod$tern[[j]]
    w  <- st$W[[j]]
    q  <- Q[[j]]
    Rt <- Rm[tn$rows, , drop = FALSE]
    G  <- G + rowmul(crossprod(tn$M0t, Rt), w[1, ]) +
              rowmul(crossprod(tn$Mx,  Rt), w[2, ]) +
              rowmul(crossprod(tn$Mr,  Rt), w[3, ])
    wn <- rbind(w[1, ] * colSums(q[[1]] * Rt),
                w[2, ] * colSums(q[[2]] * Rt),
                w[3, ] * colSums(q[[3]] * Rt))
    wn <- apply_cap(rowmul(wn, 1 / D$nt[[j]]), cap)
    Wn[[j]] <- wn
    if (want_viol) {
      eff  <- ifelse(w > 0, wn / w, 0)
      viol <- pmax(viol, col_max(eff) - 1)
    }
  }
  mult <- rowmul(G, 1 / D$Ntot)
  if (want_viol) viol <- pmax(viol, col_max(mult) - 1)
  list(st = list(PI = PI * mult, W = Wn), P = P, g2 = g2, viol = viol)
}

sq_cycle <- function(st, s1, D, mod, cap, guard = 0.1) {
  nT <- mod$n_tern
  e2 <- em_step(s1, D, mod, cap, want_viol = FALSE)
  s2 <- e2$st
  g1 <- e2$g2
  rP <- s1$PI - st$PI
  vP <- (s2$PI - s1$PI) - rP
  sr2 <- colSums(rP^2)
  sv2 <- colSums(vP^2)
  rW <- vector("list", nT)
  vW <- vector("list", nT)
  for (j in seq_len(nT)) {
    rW[[j]] <- s1$W[[j]] - st$W[[j]]
    vW[[j]] <- (s2$W[[j]] - s1$W[[j]]) - rW[[j]]
    sr2 <- sr2 + colSums(rW[[j]]^2)
    sv2 <- sv2 + colSums(vW[[j]]^2)
  }
  alpha <- -sqrt(sr2 / pmax(sv2, 1e-300))
  alpha <- pmin(alpha, -1)
  alpha[!(sv2 > 0) | is.na(alpha)] <- -1
  bad <- rep(TRUE, length(alpha))
  PIe <- s2$PI
  We  <- s2$W
  for (k in 1:60) {
    PIe <- st$PI - 2 * rowmul(rP, alpha) + rowmul(vP, alpha^2)
    bad <- colSums(PIe < guard * s2$PI) > 0
    for (j in seq_len(nT)) {
      We[[j]] <- st$W[[j]] - 2 * rowmul(rW[[j]], alpha) + rowmul(vW[[j]], alpha^2)
      bad <- bad | (colSums(We[[j]] < guard * s2$W[[j]]) > 0) | (We[[j]][1, ] < 1 - cap - 1e-12)
    }
    bad[is.na(bad)] <- TRUE
    if (!any(bad)) break
    alpha[bad] <- (alpha[bad] - 1) / 2
    alpha[bad & alpha > -1.0001] <- -1
  }
  if (any(bad)) {
    PIe[, bad] <- s2$PI[, bad]
    for (j in seq_len(nT)) We[[j]][, bad] <- s2$W[[j]][, bad]
  }
  ee <- em_step(list(PI = PIe, W = We), D, mod, cap, want_viol = FALSE)
  sn <- ee$st
  worse <- is.na(ee$g2) | (ee$g2 > g1)
  worse[is.na(worse)] <- TRUE
  if (any(worse)) {
    ef <- em_step(sub_state(s2, worse), sub_data(D, worse), mod, cap, want_viol = FALSE)
    sn$PI[, worse] <- ef$st$PI
    for (j in seq_len(nT)) sn$W[[j]][, worse] <- ef$st$W[[j]]
  }
  sn
}

rpm_fit <- function(Y, mod, gap_tol = 1e-6, max_cycles = 3000, check = 5, thr_hi = NULL, thr_lo = NULL, n_retry = 3) {
  stopifnot(mod$n_tern == 0)
  D0 <- em_data(Y, mod)
  K  <- ncol(D0$Y)
  R  <- mod$R
  out_g   <- rep(NA_real_, K)
  out_gap <- rep(NA_real_, K)
  out_P   <- matrix(NA_real_, mod$ncell, K)
  status  <- rep(3, K)
  last_PI <- matrix(1 / R, R, K)
  todo    <- seq_len(K)
  eps_mix <- 0
  for (attempt in 0:n_retry) {
    if (length(todo) == 0) break
    act <- todo
    D   <- sub_data(D0, act)
    st  <- list(PI = (1 - eps_mix) * last_PI[, act, drop = FALSE] + eps_mix / R, W = list())
    for (cyc in seq_len(max_cycles)) {
      do_check <- (cyc %% check == 0 || cyc == 1 || cyc == max_cycles)
      e1 <- em_step(st, D, mod, 1, want_viol = do_check)
      if (do_check) {
        g    <- e1$g2
        gap  <- 2 * D$Ntot * pmax(e1$viol, 0)
        fin  <- is.finite(g) & is.finite(gap)
        code <- rep(3, length(act))
        code[fin & gap <= gap_tol] <- 0
        if (!is.null(thr_hi)) code[fin & code == 3 & (g - gap >= thr_hi)] <- 1
        if (!is.null(thr_lo)) code[fin & code == 3 & (g < thr_lo)] <- 2
        done   <- code != 3
        better <- fin & (is.na(out_g[act]) | (g < out_g[act]) | done)
        better[is.na(better)] <- FALSE
        if (any(better)) {
          ib <- act[better]
          out_g[ib]    <- g[better]
          out_gap[ib]  <- gap[better]
          out_P[, ib]  <- e1$P[, better]
          status[ib]   <- code[better]
        }
        last_PI[, act] <- st$PI
        if (all(done)) break
        if (any(done)) {
          keep  <- !done
          act   <- act[keep]
          D     <- sub_data(D, keep)
          st    <- sub_state(st, keep)
          e1$st <- sub_state(e1$st, keep)
        }
      }
      st <- sq_cycle(st, e1$st, D, mod, 1)
    }
    todo    <- which(status == 3)
    eps_mix <- 0.02
  }
  list(g2 = out_g, gap = out_gap, P = out_P, status = status)
}

init_random <- function(mod, K, cap) {
  R  <- mod$R
  PI <- matrix(rexp(R * K), R, K)
  PI <- rowmul(PI, 1 / colSums(PI))
  W  <- vector("list", mod$n_tern)
  for (j in seq_len(mod$n_tern)) {
    w <- matrix(rexp(3 * K), 3, K)
    W[[j]] <- apply_cap(rowmul(w, 1 / colSums(w)), cap)
  }
  list(PI = PI, W = W)
}

sh_run <- function(st, D, mod, cap, max_cycles, tol, check, target) {
  tol_abs <- tol * D$Ntot
  last <- rep(Inf, length(tol_abs))
  cyc  <- 0
  for (cyc in seq_len(max_cycles)) {
    e1 <- em_step(st, D, mod, cap, want_viol = FALSE)
    g  <- e1$g2
    g[is.na(g)] <- Inf
    if (!is.null(target) && min(g) < target) break
    if (cyc %% check == 0) {
      if (isTRUE(all(last - g < tol_abs))) break
      last <- g
    }
    st <- sq_cycle(st, e1$st, D, mod, cap)
  }
  e1 <- em_step(st, D, mod, cap)
  g  <- e1$g2
  g[is.na(g)] <- Inf
  list(st = st, P = e1$P, g2 = g, viol = e1$viol, cycles = cyc)
}

sh_fit <- function(y, mod, n_starts = 30, cap = 1, max_cycles = 500, tol = 1e-10,
                   check = 5, target = NULL, warm = NULL, stat_tol = 1e-4, n_retry = 3) {
  y  <- as.numeric(y)
  D  <- em_data(matrix(y, nrow = length(y), ncol = n_starts), mod)
  st <- init_random(mod, n_starts, cap)
  if (!is.null(warm)) {
    st$PI[, 1] <- warm$pi
    for (j in seq_len(mod$n_tern)) {
      st$W[[j]][, 1] <- warm$W[[j]]
      st$W[[j]] <- apply_cap(st$W[[j]], cap)
    }
  }
  run  <- sh_run(st, D, mod, cap, max_cycles, tol, check, target)
  jb   <- which.min(run$g2)
  best <- list(g2 = run$g2[jb], pred = run$P[, jb], pi = run$st$PI[, jb],
               W = lapply(run$st$W, function(w) w[, jb]), viol = run$viol[jb],
               all_g2 = run$g2, cycles = run$cycles, retries = 0)
  if (!is.null(target) && best$g2 < target) return(best)
  D1 <- em_data(y, mod)
  for (k in seq_len(n_retry)) {
    if (!is.finite(best$viol) || best$viol <= stat_tol) break
    st1 <- list(PI = matrix(0.98 * best$pi + 0.02 / mod$R, ncol = 1),
                W  = lapply(best$W, function(w) apply_cap(matrix(0.98 * w + 0.02 / 3, ncol = 1), cap)))
    r1 <- sh_run(st1, D1, mod, cap, max_cycles, tol, check, target)
    best$retries <- best$retries + 1
    if (r1$g2[1] < best$g2) {
      best$g2   <- r1$g2[1]
      best$pred <- r1$P[, 1]
      best$pi   <- r1$st$PI[, 1]
      best$W    <- lapply(r1$st$W, function(w) w[, 1])
      best$viol <- r1$viol[1]
    } else break
  }
  best
}

posterior_counts <- function(y, mod, n_rep, prior, scale) {
  ncell <- length(y)
  G <- matrix(rgamma(ncell * n_rep, shape = rep(y + prior, times = n_rep)), ncell, n_rep)
  n_equal <- sum(y) / length(mod$set_rows)
  for (rows in mod$set_rows) {
    tot <- if (scale == "n") sum(y[rows]) else n_equal
    G[rows, ] <- rowmul(G[rows, , drop = FALSE], tot / colSums(G[rows, , drop = FALSE]))
  }
  G
}

simulate_counts <- function(P, y, mod) {
  K <- ncol(P)
  Y <- matrix(0, nrow(P), K)
  for (rows in mod$set_rows) {
    n <- sum(y[rows])
    for (k in seq_len(K)) Y[rows, k] <- rmultinom(1, n, pmax(P[rows, k], 0))
  }
  Y
}

rpm_test <- function(y, des, B, seed) {
  set.seed(seed)
  y    <- as.numeric(y)
  mod  <- des$mod_rpm
  phat <- unlist(lapply(mod$set_rows, function(r) y[r] / sum(y[r])))
  obs  <- rpm_fit(matrix(y, ncol = 1), mod, gap_tol = 1e-9, max_cycles = 20000)
  inside <- all(des$A %*% phat[des$free] <= des$b + 1e-12)
  out <- list(g2 = obs$g2[1], gap = obs$gap[1], fit_status = obs$status[1], inside = inside,
              pred_con = obs$P[, 1], pred_unc = phat, p = 1, B = 0,
              n_ties = 0, n_uncertified = 0, n_proj_uncertified = 0, boot_gap = 0)
  if (inside || obs$g2[1] <= S$zero_tol) {
    out$g2 <- 0
    return(out)
  }
  g_obs <- obs$g2[1]
  K1    <- posterior_counts(y, mod, B, S$dirichlet_prior, "n")
  proj  <- rpm_fit(K1, mod, gap_tol = 1e-6)
  Ys    <- simulate_counts(proj$P, y, mod)
  boot  <- rpm_fit(Ys, mod, gap_tol = 2.5e-7,
                   thr_hi = g_obs - S$tie_tol,
                   thr_lo = g_obs - obs$gap[1] - S$tie_tol)
  exceed <- boot$g2 >= g_obs - S$tie_tol
  out$p  <- mean(exceed)
  out$B  <- B
  out$n_ties             <- sum(boot$status == 0 & abs(boot$g2 - g_obs) <= S$tie_tol)
  out$n_uncertified      <- sum(boot$status == 3)
  out$n_proj_uncertified <- sum(proj$status == 3)
  undecided    <- boot$status == 0 | boot$status == 3
  out$boot_gap <- max(proj$gap, boot$gap[undecided], 0)
  out
}

sh_fit_obs <- function(y, des, seed) {
  set.seed(seed)
  sh_fit(y, des$mod_sh, n_starts = S$n_starts_obs, max_cycles = 3000, tol = 1e-12)
}

sh_test <- function(y, des, g_obs, B, seed) {
  set.seed(seed)
  y   <- as.numeric(y)
  mod <- des$mod_sh
  out <- list(p = 1, B = 0)
  if (g_obs <= S$zero_tol_sh) return(out)
  if (g_obs <= S$sh_boot_min_g2) {
    out$p <- NA_real_
    return(out)
  }
  exceed <- logical(B)
  for (bb in seq_len(B)) {
    k    <- posterior_counts(y, mod, 1, S$dirichlet_prior, S$sh_proj_scale)[, 1]
    proj <- sh_fit(k, mod, n_starts = S$n_starts_boot, max_cycles = 500, tol = 1e-9)
    ys   <- simulate_counts(matrix(proj$pred, ncol = 1), y, mod)[, 1]
    fb   <- sh_fit(ys, mod, n_starts = S$n_starts_boot, max_cycles = 500, tol = 1e-10,
                   target = g_obs - S$tie_tol)
    exceed[bb] <- fb$g2 >= g_obs - S$tie_tol
  }
  out$p <- mean(exceed)
  out$B <- B
  out
}

min_theta1 <- function(y, des, fit, g_rpm, seed) {
  set.seed(seed)
  y    <- as.numeric(y)
  mod  <- des$mod_sh
  step <- S$cap_step
  theta_best <- max(vapply(fit$W, function(w) 1 - w[1], numeric(1)))
  k0  <- min(ceiling(theta_best / step - 1e-9), round(1 / step))
  out <- list(theta1_best_fit = theta_best, min_cap = k0 * step, g2_at_min_cap = fit$g2, n_fits = 0)
  if (g_rpm - fit$g2 < S$cap_tol) {
    out$min_cap <- 0
    out$g2_at_min_cap <- g_rpm
    return(out)
  }
  warm <- list(pi = fit$pi, W = fit$W)
  if (k0 >= 1) {
    for (k in seq(k0 - 1, 0)) {
      f <- sh_fit(y, mod, n_starts = S$n_starts_cap, cap = k * step, max_cycles = 1000,
                  tol = 1e-10, warm = warm)
      out$n_fits <- out$n_fits + 1
      if (f$g2 - fit$g2 >= S$cap_tol) break
      out$min_cap <- k * step
      out$g2_at_min_cap <- f$g2
      warm <- list(pi = f$pi, W = f$W)
    }
  }
  out
}

sets_from_cols <- function(cols) {
  parts  <- strsplit(cols, "_", fixed = TRUE)
  id     <- vapply(parts, function(p) p[1], character(1))
  member <- vapply(parts, function(p) p[2], character(1))
  chosen <- vapply(parts, function(p) p[3], character(1))
  ids    <- unique(id)
  sets   <- lapply(ids, function(k) chosen[id == k])
  stopifnot(identical(id, rep(ids, times = vapply(sets, length, integer(1)))))
  for (k in seq_along(ids)) {
    stopifnot(setequal(strsplit(member[id == ids[k]][1], "", fixed = TRUE)[[1]], sets[[k]]))
  }
  sets
}

make_design <- function(label, cols, odd, A, b) {
  sets <- sets_from_cols(cols)
  opts <- unique(unlist(sets))
  mod_rpm <- build_model(opts, sets, NULL)
  mod_sh  <- if (is.null(odd)) NULL else build_model(opts, sets, odd)
  free <- unlist(lapply(mod_rpm$set_rows, function(r) r[-length(r)]))
  Y <- as.matrix(tab[idx_part, cols, drop = FALSE])
  storage.mode(Y) <- "double"
  stopifnot(ncol(Y) == mod_rpm$ncell, ncol(A) == length(free), nrow(A) == length(b))
  list(label = label, cols = cols, opts = opts, sets = sets, odd = odd, A = A, b = b,
       mod_rpm = mod_rpm, mod_sh = mod_sh, free = free, Y = Y, sizes = mod_rpm$sizes)
}

cols_eic <- c("B1_AB_A", "B1_AB_B", "B4_AD_A", "B4_AD_D", "B5_BE_B", "B5_BE_E", "C1_ABD_A", "C1_ABD_B", "C1_ABD_D", "C2_ABE_A", "C2_ABE_B", "C2_ABE_E")
A_eic <- rbind(
  c( 0,  0,  0, -1,  0,  0,  0),
  c( 0,  0,  0,  0,  0,  0, -1),
  c(-1,  0,  0,  0,  0,  1,  0),
  c(-1,  0,  0,  1,  0,  0,  0),
  c( 0, -1,  0,  1,  0,  0,  0),
  c( 0,  0, -1,  0,  0,  0,  1),
  c( 0,  0,  1,  0,  0, -1, -1),
  c( 0,  1,  0, -1, -1,  0,  0),
  c( 1,  0,  0,  0,  0,  0,  1),
  c( 1,  0,  0,  0,  1,  0,  0)
)
b_eic <- c(0, 0, 0, 0, 0, 0, 0, 0, 1, 1)

cols_ec <- c("B1_AB_A", "B1_AB_B", "C3_ABF_A", "C3_ABF_B", "C3_ABF_F", "C4_ABG_A", "C4_ABG_B", "C4_ABG_G")
A_ec <- rbind(
  c( 0, -1,  0,  0,  0),
  c( 0,  0, -1,  0,  0),
  c( 0,  0,  0, -1,  0),
  c( 0,  0,  0,  0, -1),
  c(-1,  0,  0,  1,  0),
  c(-1,  1,  0,  0,  0),
  c( 1,  0,  0,  0,  1),
  c( 1,  0,  1,  0,  0)
)
b_ec <- c(0, 0, 0, 0, 0, 0, 1, 1)

cols_ic <- c("B1_AB_A", "B1_AB_B", "B2_AC_A", "B2_AC_C", "B3_BC_B", "B3_BC_C", "C5_ABC_A", "C5_ABC_B", "C5_ABC_C")
A_ic <- rbind(
  c(-1,  0,  0,  1,  0),
  c( 0, -1,  0,  1,  0),
  c( 0,  0, -1,  0,  1),
  c( 0,  0,  1, -1, -1),
  c( 0,  1,  0, -1, -1),
  c( 1,  0,  0,  0,  1)
)
b_ic <- c(0, 0, 0, 0, 0, 1)

A_ic_tri <- rbind(colSums(A_ic[c(2, 4, 6), ]), colSums(A_ic[c(1, 3, 5), ]))[, 1:3]
b_ic_tri <- c(sum(b_ic[c(2, 4, 6)]), sum(b_ic[c(1, 3, 5)]))

designs <- list(
  eic = make_design("Attraction (EIC)", cols_eic, c(NA, NA, NA, "B", "A"), A_eic, b_eic),
  ec  = make_design("Similarity (EC)",  cols_ec,  c(NA, "B", "A"),         A_ec,  b_ec),
  ic  = make_design("Compromise (IC)",  cols_ic,  c(NA, NA, NA, S$ic_middle), A_ic, b_ic)
)
design_tri <- make_design("IC triangle inequalities", cols_ic[1:6], NULL, A_ic_tri, b_ic_tri)

n_part  <- length(idx_part)
subject <- tab$Subject[idx_part]

run_over <- function(index, fun) {
  if (S$n_cores > 1 && .Platform$OS.type != "windows") {
    res <- parallel::mclapply(index, fun, mc.cores = S$n_cores, mc.preschedule = FALSE)
  } else {
    res <- lapply(index, fun)
  }
  failed <- vapply(res, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(failed)) stop("a worker failed for participant index: ", paste(index[failed], collapse = ", "))
  res
}

seed_for <- function(d, a, i) S$seed + 100000 * d + 10000 * a + idx_part[i]

get_num <- function(lst, name) vapply(lst, function(x) as.numeric(x[[name]]), numeric(1))

luce_fit <- function(y, des, tol = 1e-12, max_iter = 1e5) {
  y   <- as.numeric(y)
  set <- rep(seq_along(des$sets), des$sizes)
  opt <- match(unlist(des$sets), des$opts)
  n   <- as.vector(rowsum(y, set))
  w   <- as.vector(rowsum(y, opt))
  v   <- rep(1 / length(w), length(w))
  g_old <- Inf
  for (it in seq_len(max_iter)) {
    den <- as.vector(rowsum(v[opt], set))
    v   <- w / as.vector(rowsum((n / den)[set], opt))
    v   <- v / sum(v)
    P   <- v[opt] / as.vector(rowsum(v[opt], set))[set]
    k   <- y > 0
    g   <- 2 * sum(y[k] * log(y[k] / (n[set][k] * P[k])))
    if (g_old - g < tol * max(1, g)) break
    g_old <- g
  }
  g  <- max(g, 0)
  df <- (length(y) - length(n)) - (length(w) - 1)
  list(g2 = g, df = df, p = pchisq(g, df, lower.tail = FALSE),
       v = setNames(v, des$opts), pred = P, iterations = it)
}

cd_kinds  <- c("cardinality", "decoy_id")
cd_decoys <- list(eic = c("D", "E"),
                  ec  = c("F", "G"),
                  ic  = setdiff(designs$ic$opts, S$ic_middle))

cd_contexts <- function(des, decoys, kind) {
  stopifnot(kind %in% c(cd_kinds, "single"))
  vapply(des$sets, function(s) switch(kind,
    cardinality = paste(length(s), "options"),
    decoy_id    = paste(c("decoys:", sort(intersect(s, decoys))), collapse = " "),
    single      = "all sets"), character(1))
}

cd_model <- function(des, decoys, kind) {
  key   <- cd_contexts(des, decoys, kind)
  parts <- lapply(unique(key), function(u) {
    idx  <- which(key == u)
    sets <- des$sets[idx]
    list(label = u, sets = idx, rows = unlist(des$mod_rpm$set_rows[idx]),
         mod = build_model(unique(unlist(sets)), sets, NULL), single = length(idx) == 1)
  })
  list(kind = kind, key = key, parts = parts)
}

cd_fit <- function(Y, cd, gap_tol, max_cycles = 3000) {
  if (!is.matrix(Y)) Y <- matrix(as.numeric(Y), ncol = 1)
  g <- numeric(ncol(Y)); gap <- numeric(ncol(Y)); missed <- 0
  P <- matrix(0, nrow(Y), ncol(Y))
  for (p in cd$parts) {
    Yk <- Y[p$rows, , drop = FALSE]
    if (p$single) {
      P[p$rows, ] <- rowmul(Yk, 1 / colSums(Yk))
    } else {
      f   <- rpm_fit(Yk, p$mod, gap_tol = gap_tol, max_cycles = max_cycles)
      g   <- g + f$g2
      gap <- gap + f$gap
      P[p$rows, ] <- f$P
      missed <- missed + sum(f$status == 3)
    }
  }
  list(g2 = g, gap = gap, P = P, missed = missed)
}

cd_test <- function(y, des, cd, B = S$B_rpm, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  y   <- as.numeric(y)
  obs <- cd_fit(y, cd, gap_tol = 1e-9, max_cycles = 20000)
  out <- list(g2 = obs$g2[1], gap = obs$gap[1], p = 1, pred = obs$P[, 1], missed = 0)
  if (out$g2 <= S$zero_tol) {
    out$g2 <- 0
    return(out)
  }
  K1   <- posterior_counts(y, des$mod_rpm, B, S$dirichlet_prior, "n")
  proj <- cd_fit(K1, cd, gap_tol = 1e-6)
  Ys   <- simulate_counts(proj$P, y, des$mod_rpm)
  boot <- cd_fit(Ys, cd, gap_tol = 2.5e-7)
  out$p      <- mean(boot$g2 >= out$g2 - S$tie_tol)
  out$missed <- proj$missed + boot$missed
  out
}

OUT   <- file.path(ROOT, "results")
CACHE <- file.path(OUT, "cache")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

out_name <- c(eic = "attraction", ec = "similarity", ic = "compromise")

run_jobs <- function(stage, key, fun) {
  dir <- file.path(CACHE, stage, key)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  one <- function(i) {
    path <- file.path(dir, sprintf("%03d.rds", idx_part[i]))
    if (file.exists(path)) return(readRDS(path))
    r <- fun(i)
    tmp <- paste0(path, ".tmp", Sys.getpid())
    saveRDS(r, tmp)
    file.rename(tmp, path)
    cat(sprintf("[%s] %s %s participant %d done\n", format(Sys.time(), "%H:%M:%S"), stage, key, idx_part[i]))
    r
  }
  run_over(seq_len(n_part), one)
}

cached <- function(stage, key) {
  paths <- file.path(CACHE, stage, key, sprintf("%03d.rds", idx_part))
  if (!all(file.exists(paths))) stop("results/cache/", stage, "/", key, " is incomplete; run the ", stage, " stage first")
  lapply(paths, readRDS)
}

outputs_exist <- function(files) {
  done <- all(file.exists(file.path(OUT, files))) && !FORCE
  if (done) cat("skipping: results exist (", paste(files, collapse = ", "), "); --force rewrites them\n")
  done
}

write_out <- function(df, file) {
  write.csv(df, file.path(OUT, file), row.names = FALSE)
  cat("wrote", file.path(OUT, file), "\n")
}

stage_rpm <- function() {
  files <- c(paste0(out_name, ".csv"), "rpm_triangle.csv", "rpm_diagnostics.csv")
  if (outputs_exist(files)) return(invisible())
  diag <- list()
  for (d in seq_along(designs)) {
    nm  <- names(designs)[d]
    des <- designs[[nm]]
    cat(sprintf("%s: RPM tests (B = %d) ...\n", des$label, S$B_rpm))
    rpm <- run_jobs("rpm", nm, function(i) rpm_test(des$Y[i, ], des, S$B_rpm, seed_for(d, 1, i)))
    o <- t(vapply(rpm, function(x) x$pred_unc[des$free], numeric(length(des$free))))
    p <- t(vapply(rpm, function(x) x$pred_con[des$free], numeric(length(des$free))))
    colnames(o) <- paste0("o_", des$cols[des$free])
    colnames(p) <- paste0("p_", des$cols[des$free])
    write_out(data.frame(Subject = subject, Gsq = get_num(rpm, "g2"), pv = get_num(rpm, "p"), o, p,
                         check.names = FALSE), paste0(out_name[[nm]], ".csv"))
    diag[[nm]] <- rpm
  }
  cat("IC: triangle inequalities ...\n")
  tri <- run_jobs("rpm", "triangle", function(i) rpm_test(design_tri$Y[i, ], design_tri, S$B_rpm, seed_for(4, 1, i)))
  write_out(data.frame(Subject = subject, Gsq = get_num(tri, "g2"), pv = get_num(tri, "p")), "rpm_triangle.csv")
  diag$triangle <- tri
  write_out(do.call(rbind, lapply(names(diag), function(nm) {
    r <- diag[[nm]]
    data.frame(design = nm, Subject = subject, gap = get_num(r, "gap"), fit_status = get_num(r, "fit_status"),
               inside = get_num(r, "inside"), B = get_num(r, "B"), n_ties = get_num(r, "n_ties"),
               n_uncertified = get_num(r, "n_uncertified") + get_num(r, "n_proj_uncertified"),
               boot_gap = get_num(r, "boot_gap"))
  })), "rpm_diagnostics.csv")
}

stage_cr <- function() {
  if (outputs_exist("constant_ratio.csv")) return(invisible())
  cr <- lapply(names(designs), function(nm) {
    r <- lapply(seq_len(n_part), function(i) luce_fit(designs[[nm]]$Y[i, ], designs[[nm]]))
    data.frame(design = out_name[[nm]], Subject = subject, G2 = get_num(r, "g2"), df = get_num(r, "df"),
               p = get_num(r, "p"))
  })
  write_out(do.call(rbind, cr), "constant_ratio.csv")
}

stage_rpmsh <- function() {
  for (d in seq_along(designs)) {
    nm   <- names(designs)[d]
    file <- paste0("rpmsh_", out_name[[nm]], ".csv")
    if (outputs_exist(file)) next
    des <- designs[[nm]]
    cat(sprintf("%s: RPM_SH fits (%d starts) and tests (B = %d) ...\n", des$label, S$n_starts_obs, S$B_sh))
    r <- run_jobs("rpmsh", nm, function(i) {
      fit <- sh_fit_obs(des$Y[i, ], des, seed_for(d, 2, i))
      list(fit = fit, test = sh_test(des$Y[i, ], des, fit$g2, S$B_sh, seed_for(d, 3, i)))
    })
    write_out(data.frame(Subject = subject,
                         Gsq = vapply(r, function(x) x$fit$g2, numeric(1)),
                         pv  = vapply(r, function(x) x$test$p, numeric(1)),
                         theta1_best_fit = vapply(r, function(x) max(vapply(x$fit$W, function(w) 1 - w[1], numeric(1))), numeric(1))),
              file)
  }
}

stage_theta1 <- function() {
  if (outputs_exist("rpmsh_theta1.csv")) return(invisible())
  rpm <- cached("rpm", "eic")
  sh  <- cached("rpmsh", "eic")
  cat("Attraction (EIC): smallest theta1 ...\n")
  r <- run_jobs("theta1", "eic", function(i) {
    min_theta1(designs$eic$Y[i, ], designs$eic, sh[[i]]$fit, rpm[[i]]$g2, seed_for(1, 4, i))
  })
  write_out(data.frame(Subject = subject, theta1_best = get_num(r, "theta1_best_fit"),
                       theta1_min = get_num(r, "min_cap"), g2_at_min_cap = get_num(r, "g2_at_min_cap"),
                       n_fits = get_num(r, "n_fits")), "rpmsh_theta1.csv")
}

stage_cd <- function() {
  if (outputs_exist("context_rpm.csv")) return(invisible())
  cd_res <- list()
  for (nm in names(designs)) {
    cd_res[[nm]] <- list()
    for (kind in cd_kinds) {
      cd  <- cd_model(designs[[nm]], cd_decoys[[nm]], kind)
      lab <- vapply(designs[[nm]]$sets, paste, character(1), collapse = "")
      cat(sprintf("%-4s %-12s contexts: %s\n", toupper(nm), kind,
                  paste(vapply(cd$parts, function(p) paste(lab[p$sets], collapse = ", "), character(1)),
                        collapse = "  |  ")))
      d <- match(nm, names(designs)); a <- 5 + match(kind, cd_kinds)
      cd_res[[nm]][[kind]] <- run_jobs("cd", paste(nm, kind, sep = "_"), function(i)
        cd_test(designs[[nm]]$Y[i, ], designs[[nm]], cd, S$B_rpm, seed_for(d, a, i)))
    }
  }
  g_single <- cd_fit(t(designs$ic$Y), cd_model(designs$ic, cd_decoys$ic, "single"), gap_tol = 1e-9, max_cycles = 20000)$g2
  g_rpm    <- rpm_fit(t(designs$ic$Y), designs$ic$mod_rpm, gap_tol = 1e-9, max_cycles = 20000)$g2
  cat(sprintf("check: IC with a single context vs classical RPM, max |G2 difference| = %.1e (should be about 0)\n",
              max(abs(g_single - g_rpm))))
  cat(sprintf("check: EC 'decoy_id', largest G2 = %.1e (should be 0)\n", max(get_num(cd_res$ec$decoy_id, "g2"))))
  cat(sprintf("fits that missed their gap tolerance: %d\n",
              as.integer(sum(unlist(lapply(cd_res, function(r) lapply(r, function(x) get_num(x, "missed"))))))))
  write_out(do.call(rbind, lapply(names(designs), function(nm)
    do.call(rbind, lapply(cd_kinds, function(kind)
      data.frame(design = out_name[[nm]], model = kind, Subject = subject,
                 G2 = get_num(cd_res[[nm]][[kind]], "g2"), p = get_num(cd_res[[nm]][[kind]], "p"),
                 stringsAsFactors = FALSE))))), "context_rpm.csv")
}

stage_bf <- function() {
  if (!S$run_bf) { cat("skipping: S$run_bf is FALSE\n"); return(invisible()) }
  if (outputs_exist("rpm_bayes_factors.csv")) return(invisible())
  if (!requireNamespace("multinomineq", quietly = TRUE)) {
    stop("the bf stage needs the package multinomineq: install.packages(\"multinomineq\")")
  }
  set.seed(S$seed + 7)
  bf <- lapply(designs, function(des) {
    vapply(seq_len(n_part), function(i) {
      multinomineq::bf_multinom(k = des$Y[i, ], options = des$sizes, A = des$A, b = des$b)[1, 1]
    }, numeric(1))
  })
  names(bf) <- out_name[names(bf)]
  write_out(data.frame(Subject = subject, bf, check.names = FALSE), "rpm_bayes_factors.csv")
}

stages <- list(rpm = stage_rpm, cr = stage_cr, rpmsh = stage_rpmsh, theta1 = stage_theta1, cd = stage_cd, bf = stage_bf)
todo <- if (STAGE == "all") names(stages) else STAGE
if (!all(todo %in% names(stages))) {
  stop("unknown stage '", STAGE, "'; use one of: ", paste(c(names(stages), "all"), collapse = ", "))
}
for (s in todo) {
  cat(sprintf("== %s (%s, %d worker%s) ==\n", s, "full", S$n_cores,
              if (S$n_cores == 1) "" else "s"))
  stages[[s]]()
}

