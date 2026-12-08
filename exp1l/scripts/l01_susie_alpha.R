# SuSiE-RSS with a uniform prior (inputs and settings of scripts/s15_susie.R); stores alpha and, for each region,
# convergence, number of iterations, number of credible sets, lambda and the difference from the stored PIP.
# Writes: <data>/exp1l/susie_P0/<locus>_alpha.bin (L x p, column-major, double), <locus>_cs_alpha.csv, l01_fits.csv
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages(library(susieR))
OUTD <- "D:/AD_GWAS_Atlas_data/exp1l/susie_P0"; dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
SETS <- list(c("D:/AD_GWAS_Atlas_data/work/s2", "genome-wide 50"), c("D:/AD_GWAS_Atlas_data/work/s2_rep25", "additional 25"))
cat("susieR", as.character(packageVersion("susieR")), "\n")
fits <- list()
for (S in SETS) {
  W <- S[1]
  loci <- sub("_z.csv$", "", list.files(W, pattern = "_z.csv$"))
  for (lc in loci) {
    zz <- read.csv(file.path(W, paste0(lc, "_z.csv"))); p <- nrow(zz); n <- zz$n[1]
    R <- matrix(readBin(file.path(W, paste0(lc, "_R.bin")), "numeric", size = 4, n = p * p), p, p); R <- (R + t(R)) / 2; diag(R) <- 1
    run <- function(Rm, lam) {
      Rm2 <- if (lam > 0) (1 - lam) * Rm + lam * diag(nrow(Rm)) else Rm
      susie_rss(zz$z, Rm2, n = n, L = 10, coverage = 0.95, min_abs_corr = 0.5, estimate_residual_variance = FALSE, max_iter = 500)
    }
    t0 <- Sys.time(); err0 <- ""
    fit0 <- tryCatch(suppressWarnings(run(R, 0)), error = function(e) { err0 <<- conditionMessage(e); NULL })
    conv0 <- if (is.null(fit0)) NA else isTRUE(fit0$converged); niter0 <- if (is.null(fit0)) NA else fit0$niter; ncs0 <- if (is.null(fit0)) NA else length(fit0$sets$cs)
    fit <- fit0; lam <- 0
    if (is.null(fit) || !isTRUE(fit$converged)) { lam <- 0.001; fit <- suppressWarnings(run(R, lam)) }
    old <- read.csv(file.path(W, "out_P0", paste0(lc, "_pip.csv")))
    stopifnot(all(old$atlas_variant == zz$atlas_variant))
    cs <- fit$sets$cs; csv <- rep(NA_integer_, p); rows <- list()
    if (length(cs)) for (i in seq_along(cs)) {
      l <- as.integer(sub("L", "", names(cs)[i])); idx <- cs[[i]]; csv[idx] <- l
      rows[[i]] <- data.frame(locus = lc, cs = l, atlas_variant = zz$atlas_variant[idx], alpha = fit$alpha[l, idx], pip = fit$pip[idx], stored_pip = old$pip[idx], stored_cs = old$cs[idx],
                              cs_sum_alpha = sum(fit$alpha[l, idx]), cs_size = length(idx), purity = fit$sets$purity[i, "min.abs.corr"], prior_var = fit$V[l])
    }
    memb <- if (length(cs)) table(unlist(cs)) else integer(0)
    writeBin(as.vector(fit$alpha), file.path(OUTD, paste0(lc, "_alpha.bin")), size = 8)
    write.csv(data.frame(atlas_variant = zz$atlas_variant, pip = fit$pip, cs = csv), file.path(OUTD, paste0(lc, "_pip.csv")), row.names = FALSE)
    if (length(rows)) write.csv(do.call(rbind, rows), file.path(OUTD, paste0(lc, "_cs_alpha.csv")), row.names = FALSE)
    fits[[length(fits) + 1]] <- data.frame(locus = lc, set = S[2], p = p, n = n, first_error = err0, first_converged = conv0, first_niter = niter0, first_n_cs = ncs0,
      lambda = lam, converged = isTRUE(fit$converged), niter = fit$niter, n_cs = length(cs), n_effects_nonzero = sum(fit$V > 1e-9),
      max_abs_pip_diff = max(abs(fit$pip - old$pip)), cs_identical = identical(csv, as.integer(old$cs)), n_variants_in_two_cs = sum(memb > 1),
      minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2))
    cat(sprintf("%s: p=%d, first fit converged %s (iter %s, CS %s) | final lambda %.3f converged %s (iter %d, CS %d) | max|dPIP| %.2g, CS identical %s, in two CS %d\n",
                lc, p, conv0, niter0, ncs0, lam, isTRUE(fit$converged), fit$niter, length(cs), max(abs(fit$pip - old$pip)), identical(csv, as.integer(old$cs)), sum(memb > 1)))
    flush.console()
    write.csv(do.call(rbind, fits), file.path(OUTD, "l01_fits.csv"), row.names = FALSE)
  }
}
cat("done:", length(fits), "loci\n")
