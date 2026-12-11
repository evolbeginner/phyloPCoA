#!/usr/bin/env Rscript

# ============================================================
# CLR ordination with original-style output
#
# pcoa_1   : Bray-Curtis PCoA of proportions
# pcoa_2   : Ordinary PCA of CLR values
# pcoa_3   : Revell (2009) phyloPCA of CLR values
# pcoa_3.5 : PCA of GLS-centered phylogenetically whitened CLR
# pcoa_3.6 : Centered PCA of GLS-centered phylogenetically whitened CLR
# pcoa_4   : Bray-Curtis PCoA of back-transformed whitening
#
# Original output structure retained:
#
#   cmd
#   sim.tree                         [simulation]
#   prop.tbl
#   log_prop.tbl
#   log_prop_geomean.tbl
#   P.tbl
#   prop2.tbl
#   Sigma.tbl                        [simulation]
#   Rho.tbl                          [simulation]
#   pagel_lam_estimates.tbl
#   pagel_lam_model_selection.tbl     [auto mode]
#   pcoa.pdf
#
#   compare/
#       explained.tbl
#       determined_by_trait.tbl
#       determined_by_phylo.tbl
#       compared_to_R_matrix.tbl     [simulation]
#       compared_to_GRG_matrix.tbl   [simulation]
#
#   adonis/
#       grp_list_by_phylo.tbl
#       grp_list_by_trait.tbl
#       by_phylo_all_axes.tbl
#       by_trait_all_axes.tbl
#       by_phylo_pc1_pc2.tbl
#       by_trait_all_pc1_pc2.tbl
#
# Additional flat files:
#
#   phyloPCA_scores.tbl
#   whitening_scores.tbl
#   phyloPCA_eigenvectors.tbl
#   phyloPCA_loadings.tbl
#
# Mathematical definitions:
#
# X   : species x CLR features
# C   : shared species covariance matrix
#
# mu  = (1' C^-1 X) / (1' C^-1 1)
# Xc  = X - 1 mu
# R   = Xc' C^-1 Xc / (n - 1)
# R V = V Lambda
#
# Revell species scores:
# S = Xc V
#
# Whitening scores:
# Z = W Xc, where W' W = C^-1
# T = Z V
# pcoa_3.6 applies ordinary column centering to Z before PCA.
#
# Z is NOT ordinarily re-centered before its SVD.
#
# With shared C and identical feature scales:
# pcoa_3 and pcoa_3.5 have identical eigenvalues/eigenvectors,
# but different scores: T = W S.
#
# Notes:
# - "none" means use the original BM covariance, lambda = 1.
# - Hierarchical/per-feature whitening does not define a single
#   shared C. In these modes Revell phyloPCA uses a separately
#   estimated shared lambda unless --phylo_pca_lambda is supplied.
# - P.tbl retains whitened values with GLS means added back.
# - prop2.tbl is the closure of exp(P.tbl).
# - PERMANOVA output is retained for compatibility. Unrestricted
#   permutation p-values are not phylogenetically calibrated.
# ============================================================

suppressWarnings(
    suppressPackageStartupMessages({
        library(getopt)
        library(dplyr)
        library(tidyr)

        library(TreeSim)
        library(mvMORPH)
        library(phytools)
        library(phangorn)

        library(vegan)
        library(Matrix)
        library(MASS)
    })
)

# ============================================================
# General utilities
# ============================================================

value_or <- function(x, default) {
    if (is.null(x)) default else x
}

write_matrix_original <- function(X, filename, digits = 3) {
    write.table(
        round(as.matrix(X), digits),
        file = filename,
        sep = "\t",
        quote = FALSE,
        row.names = TRUE
    )
}

ensure_spd <- function(C) {
    C <- as.matrix(C)
    dn <- dimnames(C)
    C <- (C + t(C)) / 2

    success <- tryCatch({
        chol(C)
        TRUE
    }, error = function(e) FALSE)

    if (!success) {
        warning(
            "Covariance matrix is not positive definite; applying nearPD."
        )
        C <- as.matrix(Matrix::nearPD(C)$mat)
    }

    dimnames(C) <- dn
    C
}

align_covariance <- function(C, X) {
    C <- as.matrix(C)
    X <- as.matrix(X)

    if (is.null(rownames(X)) ||
        is.null(rownames(C)) ||
        is.null(colnames(C))) {
        stop("Species names are required for X and C.")
    }

    if (anyDuplicated(rownames(X))) {
        stop("Duplicated species names in X.")
    }

    if (!all(rownames(X) %in% rownames(C)) ||
        !all(rownames(X) %in% colnames(C))) {
        stop("Some species in X are missing from C.")
    }

    ensure_spd(
        C[rownames(X), rownames(X), drop = FALSE]
    )
}

close_rows <- function(X) {
    X <- as.matrix(X)

    if (!is.numeric(X) ||
        any(!is.finite(X)) ||
        any(X < 0)) {
        stop("Abundances must be finite nonnegative numbers.")
    }

    totals <- rowSums(X)

    if (any(totals <= 0)) {
        stop("Every sample must have positive total abundance.")
    }

    sweep(X, 1, totals, "/")
}

calculate_clr <- function(prop, pseudocount = 1e-6) {
    prop <- close_rows(prop)

    if (any(prop == 0)) {
        if (!is.finite(pseudocount) || pseudocount <= 0) {
            stop("A positive pseudocount is required for zero values.")
        }

        prop[prop == 0] <- pseudocount
        prop <- close_rows(prop)
    }

    log_prop <- log(prop)

    log_prop_geomean <- sweep(
        log_prop, 1, rowMeans(log_prop), "-"
    )

    list(
        prop = prop,
        log_prop = log_prop,
        log_prop_geomean = log_prop_geomean
    )
}

back_transform_clr_to_prop <- function(X) {
    X <- as.matrix(X)

    # Stable softmax / inverse CLR closure.
    X <- sweep(X, 1, apply(X, 1, max), "-")
    P_back <- exp(X)
    P_back <- sweep(P_back, 1, rowSums(P_back), "/")

    dimnames(P_back) <- dimnames(X)
    P_back
}

positive_axes <- function(eigenvalues, relative_tol = 1e-10) {
    if (!length(eigenvalues) ||
        any(!is.finite(eigenvalues))) {
        stop("Invalid ordination eigenvalues.")
    }

    maximum <- max(eigenvalues)

    if (maximum <= 0) {
        stop("No positive-variance ordination axes.")
    }

    which(eigenvalues > maximum * relative_tol)
}

safe_cor <- function(x, y) {
    if (length(x) < 2 ||
        length(y) < 2 ||
        any(!is.finite(x)) ||
        any(!is.finite(y)) ||
        sd(x) == 0 ||
        sd(y) == 0) {
        return(NA_real_)
    }

    cor(x, y)
}

get_first_two <- function(points) {
    points <- as.matrix(points)

    if (ncol(points) >= 2) {
        coords <- points[, 1:2, drop = FALSE]
    } else {
        coords <- cbind(points[, 1], 0)
        rownames(coords) <- rownames(points)
    }

    colnames(coords) <- c("PC1", "PC2")
    coords
}

# Original comparison-table normalization retained.
# For non-Euclidean distances this can include negative eigenvalues.
normalize_eigenvalues <- function(values) {
    total <- sum(values)

    if (!is.finite(total) || total <= 0) {
        return(rep(NA_real_, length(values)))
    }

    values / total
}

# ============================================================
# Ordinary PCA and classical PCoA
# ============================================================

ordinary_pca <- function(
    X,
    center = TRUE,
    label = "Ordinary PCA",
    variance_type = "Observed variance"
) {
    X <- as.matrix(X)

    if (nrow(X) < 3) {
        stop("At least three species are required.")
    }

    means <- if (center) {
        colMeans(X)
    } else {
        rep(0, ncol(X))
    }

    names(means) <- colnames(X)
    X_centered <- sweep(X, 2, means, "-")

    ss <- svd(
        X_centered,
        nu = 0,
        nv = min(dim(X_centered))
    )

    eig <- ss$d^2 / (nrow(X) - 1)
    keep <- positive_axes(eig)

    rotation <- ss$v[, keep, drop = FALSE]
    points <- X_centered %*% rotation

    rownames(rotation) <- colnames(X)
    colnames(rotation) <- paste0("PC", seq_len(ncol(rotation)))

    dimnames(points) <- list(
        rownames(X), colnames(rotation)
    )

    list(
        points = points,
        eig = eig,
        rotation = rotation,
        center = means,
        label = label,
        variance_type = variance_type,
        method = "PCA"
    )
}

classical_pcoa <- function(
    X,
    method = "bray",
    label = "PCoA"
) {
    X <- as.matrix(X)

    if (identical(method, "bray") &&
        any(X < 0, na.rm = TRUE)) {
        method <- "euclidean"
    }

    distance <- vegan::vegdist(X, method = method)
    D <- as.matrix(distance)

    n <- nrow(D)
    H <- diag(n) - matrix(1 / n, n, n)

    G <- -0.5 * H %*% (D^2) %*% H
    G <- (G + t(G)) / 2

    ee <- eigen(G, symmetric = TRUE)
    eig <- ee$values
    keep <- positive_axes(eig)

    points <- sweep(
        ee$vectors[, keep, drop = FALSE],
        2,
        sqrt(eig[keep]),
        "*"
    )

    dimnames(points) <- list(
        rownames(X),
        paste0("PC", seq_len(ncol(points)))
    )

    list(
        points = points,
        eig = eig,
        distance = distance,
        label = label,
        variance_type = "PCoA inertia",
        method = paste0("PCoA_", method)
    )
}

# Compatibility wrapper with the original function name.
calculate_pcoa <- function(
    X,
    method = "bray",
    scaled = FALSE,
    grp_list = NULL
) {
    X <- as.matrix(X)

    if (scaled) {
        scales <- apply(X, 2, sd)
        scales[!is.finite(scales) | scales <= 1e-12] <- 1
        X <- sweep(X, 2, colMeans(X), "-")
        X <- sweep(X, 2, scales, "/")
    }

    if (identical(method, "bray") &&
        any(X < 0, na.rm = TRUE)) {
        method <- "euclidean"
    }

    if (method == "euclidean") {
        ordinary_pca(X, center = TRUE)
    } else {
        classical_pcoa(X, method = method)
    }
}

# ============================================================
# Revell phyloPCA and whitening
# ============================================================

gls_center <- function(X, C) {
    X <- as.matrix(X)
    C <- align_covariance(C, X)

    ones <- rep(1, nrow(X))
    invC_ones <- solve(C, ones)

    root <- as.numeric(
        crossprod(invC_ones, X) / sum(invC_ones)
    )
    names(root) <- colnames(X)

    X_centered <- sweep(X, 2, root, "-")

    list(
        root = root,
        X_centered = X_centered,
        C = C
    )
}

whitening_matrix <- function(C, transform = "garland") {
    C <- ensure_spd(C)
    n <- nrow(C)

    if (grepl("chol", transform, ignore.case = TRUE)) {
        L <- t(chol(C))
        W <- forwardsolve(L, diag(n))
    } else if (
        grepl("garland|symmetric", transform, ignore.case = TRUE)
    ) {
        ee <- eigen(C, symmetric = TRUE)

        if (any(ee$values <= 0)) {
            stop("Nonpositive eigenvalue in species covariance.")
        }

        W <- sweep(
            ee$vectors, 2, sqrt(ee$values), "/"
        ) %*% t(ee$vectors)
    } else {
        stop("Unknown transform: use 'chol' or 'garland'.")
    }

    dimnames(W) <- dimnames(C)
    W
}

revell_phylo_pca <- function(X, C) {
    X <- as.matrix(X)
    n <- nrow(X)

    if (n < 3) {
        stop("At least three species are required for phyloPCA.")
    }

    centered <- gls_center(X, C)
    X_centered <- centered$X_centered
    C <- centered$C

    # Evolutionary trait covariance.
    R <- crossprod(
        X_centered,
        solve(C, X_centered)
    ) / (n - 1)

    R <- (R + t(R)) / 2
    dimnames(R) <- list(colnames(X), colnames(X))

    ee <- eigen(R, symmetric = TRUE)
    eig <- ee$values

    tolerance <- max(abs(eig)) * 1e-10
    eig[abs(eig) <= tolerance] <- 0

    if (any(eig < -tolerance)) {
        warning("Unexpected negative phyloPCA eigenvalues.")
    }

    keep <- positive_axes(eig)

    rotation <- ee$vectors[, keep, drop = FALSE]
    rownames(rotation) <- colnames(X)
    colnames(rotation) <- paste0("PC", seq_len(ncol(rotation)))

    # Revell species-space scores, NOT whitened scores.
    points <- X_centered %*% rotation

    dimnames(points) <- list(
        rownames(X), colnames(rotation)
    )

    # Trait-score evolutionary cross-covariance.
    K <- crossprod(
        X_centered,
        solve(C, points)
    ) / (n - 1)

    denominator <- sqrt(
        outer(
            pmax(diag(R), 0),
            eig[keep],
            "*"
        )
    )

    loadings <- K / denominator
    loadings[denominator == 0] <- NA_real_

    dimnames(K) <- dimnames(rotation)
    dimnames(loadings) <- dimnames(rotation)

    list(
        points = points,
        eig = eig,
        rotation = rotation,
        root = centered$root,
        X_centered = X_centered,
        R = R,
        C = C,
        K = K,
        loadings = loadings,
        label = "CLR, Revell phyloPCA",
        variance_type = "Evolutionary variance",
        method = "Revell_phyloPCA"
    )
}

# ============================================================
# Pagel lambda estimation
# ============================================================

make_C_pagel_lam <- function(C, pagel_lam) {
    if (length(pagel_lam) != 1 ||
        !is.finite(pagel_lam) ||
        pagel_lam < 0 ||
        pagel_lam > 1) {
        stop("Pagel lambda must be between 0 and 1.")
    }

    C_lam <- as.matrix(C) * pagel_lam
    diag(C_lam) <- diag(C)
    dimnames(C_lam) <- dimnames(C)

    ensure_spd(C_lam)
}

logLik_pagel_lam_one_trait <- function(y, C, pagel_lam) {
    if (any(!is.finite(y)) || sd(y) < 1e-12) {
        return(-Inf)
    }

    C_lam <- make_C_pagel_lam(C, pagel_lam)

    invC <- tryCatch(
        solve(C_lam),
        error = function(e) NULL
    )

    if (is.null(invC)) return(-Inf)

    n <- length(y)
    ones <- rep(1, n)

    mu_hat <- as.numeric(
        crossprod(ones, invC %*% y) /
            crossprod(ones, invC %*% ones)
    )

    residual <- y - mu_hat

    quad <- as.numeric(
        crossprod(residual, invC %*% residual)
    )

    if (!is.finite(quad) || quad <= 0) {
        return(-Inf)
    }

    sigma2_hat <- quad / n

    logdet <- as.numeric(
        determinant(C_lam, logarithm = TRUE)$modulus
    )

    -0.5 * (
        n * log(2 * pi) +
        n * log(sigma2_hat) +
        logdet +
        n
    )
}

sum_logLik_pagel_lam <- function(Y, C, pagel_lam) {
    if (is.vector(Y)) Y <- matrix(Y, ncol = 1)
    Y <- as.matrix(Y)

    valid <- apply(
        Y, 2,
        function(y) all(is.finite(y)) && sd(y) >= 1e-12
    )

    if (!any(valid)) {
        return(list(logLik = -Inf, n_valid = 0L))
    }

    values <- vapply(
        which(valid),
        function(j) {
            logLik_pagel_lam_one_trait(
                Y[, j], C, pagel_lam
            )
        },
        numeric(1)
    )

    list(
        logLik = sum(values),
        n_valid = sum(valid)
    )
}

estimate_pagel_lam_mle <- function(
    Y,
    C,
    lower = 1e-6,
    upper = 1
) {
    if (is.vector(Y)) Y <- matrix(Y, ncol = 1)
    Y <- as.matrix(Y)

    valid <- apply(
        Y, 2,
        function(y) all(is.finite(y)) && sd(y) >= 1e-12
    )

    if (!any(valid)) return(1)

    Y <- Y[, valid, drop = FALSE]

    objective <- function(pagel_lam) {
        result <- sum_logLik_pagel_lam(
            Y, C, pagel_lam
        )$logLik

        if (!is.finite(result)) return(1e100)
        -result
    }

    fit <- optimize(
        objective,
        interval = c(lower, upper)
    )

    candidates <- c(lower, fit$minimum, upper)

    values <- vapply(
        candidates, objective, numeric(1)
    )

    candidates[which.min(values)]
}

logsumexp <- function(x) {
    if (!any(is.finite(x))) return(-Inf)
    m <- max(x)
    m + log(sum(exp(x - m)))
}

build_beta_discrete_grid <- function(
    a,
    b,
    K = 8,
    min_weight = 1e-12
) {
    if (length(a) != 1 ||
        length(b) != 1 ||
        !is.finite(a) ||
        !is.finite(b) ||
        a <= 0 ||
        b <= 0) {
        stop("Beta shape parameters must be positive.")
    }

    if (length(K) != 1 ||
        !is.finite(K) ||
        K < 2 ||
        K != as.integer(K)) {
        stop("K must be an integer >= 2.")
    }

    edges <- seq(0, 1, length.out = K + 1)

    raw_weights <- diff(
        pbeta(edges, shape1 = a, shape2 = b)
    )

    lam_grid <- (
        edges[-1] + edges[-length(edges)]
    ) / 2

    weights <- pmax(raw_weights, min_weight)
    weights <- weights / sum(weights)

    list(
        edges = edges,
        lam_grid = lam_grid,
        weights = weights
    )
}

precompute_loglik_matrix <- function(Y, C, lam_grid) {
    if (is.vector(Y)) Y <- matrix(Y, ncol = 1)
    Y <- as.matrix(Y)

    LL <- matrix(
        -Inf,
        nrow = ncol(Y),
        ncol = length(lam_grid)
    )

    rownames(LL) <- colnames(Y)
    colnames(LL) <- paste0(
        "class_", seq_along(lam_grid)
    )

    for (j in seq_len(ncol(Y))) {
        y <- Y[, j]

        if (any(!is.finite(y)) || sd(y) < 1e-12) {
            next
        }

        for (k in seq_along(lam_grid)) {
            LL[j, k] <- logLik_pagel_lam_one_trait(
                y, C, lam_grid[k]
            )
        }
    }

    LL
}

beta_shapes_from_moments <- function(
    x,
    min_shape = 1e-6,
    max_shape = 200
) {
    x <- x[is.finite(x)]
    x <- pmin(pmax(x, 1e-4), 1 - 1e-4)

    if (length(x) < 2) {
        return(c(a = 2, b = 2))
    }

    m <- mean(x)
    v <- var(x)
    max_v <- m * (1 - m)

    concentration <- if (
        !is.finite(v) || v <= 0 || v >= max_v
    ) {
        4
    } else {
        max_v / v - 1
    }

    c(
        a = pmin(
            pmax(m * concentration, min_shape),
            max_shape
        ),
        b = pmin(
            pmax((1 - m) * concentration, min_shape),
            max_shape
        )
    )
}

estimate_pagel_lam_hierarchical <- function(
    Y,
    C,
    K = 8,
    verbose = TRUE,
    beta_shape_lower = 1e-6,
    beta_shape_upper = 200
) {
    if (is.vector(Y)) Y <- matrix(Y, ncol = 1)
    Y <- as.matrix(Y)

    valid_traits <- apply(
        Y, 2,
        function(y) all(is.finite(y)) && sd(y) >= 1e-12
    )

    if (!any(valid_traits)) {
        stop("No valid traits for hierarchical lambda fitting.")
    }

    Y_use <- Y[, valid_traits, drop = FALSE]

    lam_start <- vapply(
        seq_len(ncol(Y_use)),
        function(j) {
            estimate_pagel_lam_mle(Y_use[, j], C)
        },
        numeric(1)
    )

    shape_start <- beta_shapes_from_moments(
        lam_start,
        min_shape = beta_shape_lower,
        max_shape = beta_shape_upper
    )

    base_grid <- build_beta_discrete_grid(1, 1, K)

    LL_use <- precompute_loglik_matrix(
        Y_use, C, base_grid$lam_grid
    )

    nll <- function(theta) {
        a <- exp(theta[1])
        b <- exp(theta[2])

        grid <- build_beta_discrete_grid(a, b, K)
        logw <- log(grid$weights)

        -sum(apply(
            LL_use,
            1,
            function(z) logsumexp(z + logw)
        ))
    }

    fit <- optim(
        par = log(shape_start),
        fn = nll,
        method = "L-BFGS-B",
        lower = rep(log(beta_shape_lower), 2),
        upper = rep(log(beta_shape_upper), 2)
    )

    a_hat <- exp(fit$par[1])
    b_hat <- exp(fit$par[2])

    grid <- build_beta_discrete_grid(a_hat, b_hat, K)

    LL <- precompute_loglik_matrix(
        Y, C, grid$lam_grid
    )

    posterior <- matrix(
        NA_real_,
        nrow = nrow(LL),
        ncol = ncol(LL),
        dimnames = dimnames(LL)
    )

    post_mean <- rep(NA_real_, nrow(LL))
    post_map <- rep(NA_real_, nrow(LL))

    names(post_mean) <- rownames(LL)
    names(post_map) <- rownames(LL)

    for (j in seq_len(nrow(LL))) {
        z <- LL[j, ] + log(grid$weights)

        if (!any(is.finite(z))) next

        pj <- exp(z - logsumexp(z))

        posterior[j, ] <- pj
        post_mean[j] <- sum(pj * grid$lam_grid)
        post_map[j] <- grid$lam_grid[which.max(pj)]
    }

    if (verbose) {
        cat(
            "Hierarchical pagel_lam fit (K=", K,
            "): a=", round(a_hat, 6),
            ", b=", round(b_hat, 6),
            "\n",
            sep = ""
        )
    }

    list(
        a = a_hat,
        b = b_hat,
        lam_grid = grid$lam_grid,
        bin_weights = grid$weights,
        loglik_matrix = LL,
        posterior = posterior,
        pagel_lam_post_mean = post_mean,
        pagel_lam_post_map = post_map,
        converged = fit$convergence == 0,
        optim = fit
    )
}

select_pagel_lam_mode_by_aic <- function(
    Y,
    C,
    lower = 1e-6,
    upper = 1,
    hierarchical_K = 8,
    verbose = TRUE,
    include_hierarchical = FALSE
) {
    if (is.vector(Y)) Y <- matrix(Y, ncol = 1)
    Y <- as.matrix(Y)

    scores <- list()

    none_ll <- sum_logLik_pagel_lam(Y, C, 1)

    scores[["none"]] <- data.frame(
        pagel_lam_mode = "none",
        logLik = none_ll$logLik,
        lambda_params = 0,
        n_valid_features = none_ll$n_valid,
        AIC = -2 * none_ll$logLik
    )

    global_lam <- estimate_pagel_lam_mle(
        Y, C, lower, upper
    )

    global_ll <- sum_logLik_pagel_lam(
        Y, C, global_lam
    )

    scores[["global"]] <- data.frame(
        pagel_lam_mode = "global",
        logLik = global_ll$logLik,
        lambda_params = 1,
        n_valid_features = global_ll$n_valid,
        AIC = -2 * global_ll$logLik + 2
    )

    per_feature_ll <- 0
    per_feature_n <- 0

    for (j in seq_len(ncol(Y))) {
        y <- Y[, j]

        if (any(!is.finite(y)) || sd(y) < 1e-12) next

        lam_j <- estimate_pagel_lam_mle(
            y, C, lower, upper
        )

        ll_j <- logLik_pagel_lam_one_trait(
            y, C, lam_j
        )

        if (!is.finite(ll_j)) {
            per_feature_ll <- -Inf
            break
        }

        per_feature_ll <- per_feature_ll + ll_j
        per_feature_n <- per_feature_n + 1
    }

    scores[["per_feature"]] <- data.frame(
        pagel_lam_mode = "per_feature",
        logLik = per_feature_ll,
        lambda_params = per_feature_n,
        n_valid_features = per_feature_n,
        AIC = -2 * per_feature_ll + 2 * per_feature_n
    )

    if (isTRUE(include_hierarchical)) {
        hfit <- estimate_pagel_lam_hierarchical(
            Y, C,
            K = hierarchical_K,
            verbose = verbose
        )

        hierarchical_ll <- -hfit$optim$value

        scores[["hierarchical"]] <- data.frame(
            pagel_lam_mode = "hierarchical",
            logLik = hierarchical_ll,
            lambda_params = 2,
            n_valid_features = sum(apply(
                hfit$loglik_matrix,
                1,
                function(z) any(is.finite(z))
            )),
            AIC = -2 * hierarchical_ll + 4
        )
    }

    aic_tbl <- do.call(rbind, scores)
    rownames(aic_tbl) <- NULL

    aic_tbl$delta_AIC <- (
        aic_tbl$AIC - min(aic_tbl$AIC, na.rm = TRUE)
    )

    aic_tbl <- aic_tbl[
        order(aic_tbl$AIC),
        ,
        drop = FALSE
    ]

    selected_mode <- aic_tbl$pagel_lam_mode[1]

    if (verbose) {
        cat(
            "Auto pagel_lam mode selected by AIC: ",
            selected_mode,
            " (AIC=", round(aic_tbl$AIC[1], 6), ")\n",
            sep = ""
        )
    }

    # As in the original script, this sums univariate profile
    # likelihoods. For correlated CLR features, this is a
    # composite-likelihood ranking rather than ordinary full AIC.
    list(
        selected_mode = selected_mode,
        aic = aic_tbl
    )
}

do_transformation <- function(
    transform,
    C,
    log_prop_geomean,
    use_pagel_lam = TRUE,
    pagel_lam_mode = "hierarchical",
    pagel_lam_lower = 1e-6,
    pagel_lam_upper = 1,
    hierarchical_K = 8,
    verbose = TRUE
) {
    Y <- as.matrix(log_prop_geomean)
    C <- align_covariance(C, Y)

    if (pagel_lam_mode == "beta") {
        pagel_lam_mode <- "hierarchical"
    }

    if (!use_pagel_lam) {
        pagel_lam_mode <- "none"
    }

    auto_res <- NULL

    if (pagel_lam_mode == "auto") {
        auto_res <- select_pagel_lam_mode_by_aic(
            Y = Y,
            C = C,
            lower = pagel_lam_lower,
            upper = pagel_lam_upper,
            hierarchical_K = hierarchical_K,
            include_hierarchical = FALSE,
            verbose = verbose
        )

        pagel_lam_mode <- auto_res$selected_mode
    }

    p <- ncol(Y)
    pagel_lam_est <- rep(NA_real_, p)
    names(pagel_lam_est) <- colnames(Y)

    hfit <- NULL

    if (pagel_lam_mode == "none") {
        pagel_lam_est[] <- 1
    } else if (pagel_lam_mode == "global") {
        lam <- estimate_pagel_lam_mle(
            Y, C,
            pagel_lam_lower,
            pagel_lam_upper
        )

        pagel_lam_est[] <- lam

        if (verbose) {
            cat("Global pagel_lam MLE:", round(lam, 6), "\n")
        }
    } else if (pagel_lam_mode == "per_feature") {
        pagel_lam_est <- vapply(
            seq_len(p),
            function(j) {
                estimate_pagel_lam_mle(
                    Y[, j],
                    C,
                    pagel_lam_lower,
                    pagel_lam_upper
                )
            },
            numeric(1)
        )

        names(pagel_lam_est) <- colnames(Y)

        if (verbose) {
            cat("Per-feature pagel_lam estimated.\n")
            cat(
                "pagel_lam summary: min=",
                round(min(pagel_lam_est), 6),
                " median=",
                round(median(pagel_lam_est), 6),
                " max=",
                round(max(pagel_lam_est), 6),
                "\n",
                sep = ""
            )
        }
    } else if (pagel_lam_mode == "hierarchical") {
        hfit <- estimate_pagel_lam_hierarchical(
            Y, C,
            K = hierarchical_K,
            verbose = verbose
        )

        pagel_lam_est <- hfit$pagel_lam_post_mean
    } else {
        stop("Unknown pagel_lam_mode.")
    }

    # Preserve reported posterior NA values if a feature is invalid,
    # while using lambda=1 for its numerical transformation.
    lambda_used <- pagel_lam_est
    lambda_used[!is.finite(lambda_used)] <- 1

    shared <- length(unique(lambda_used)) == 1

    Z <- matrix(
        NA_real_,
        nrow = nrow(Y),
        ncol = p,
        dimnames = dimnames(Y)
    )

    roots <- setNames(rep(NA_real_, p), colnames(Y))
    C_shared <- NULL
    W_shared <- NULL

    if (shared) {
        C_shared <- make_C_pagel_lam(
            C, lambda_used[1]
        )

        centered <- gls_center(Y, C_shared)
        W_shared <- whitening_matrix(C_shared, transform)

        Z <- W_shared %*% centered$X_centered
        dimnames(Z) <- dimnames(Y)
        roots <- centered$root
    } else {
        for (j in seq_len(p)) {
            C_j <- make_C_pagel_lam(C, lambda_used[j])

            centered <- gls_center(
                Y[, j, drop = FALSE],
                C_j
            )

            W_j <- whitening_matrix(C_j, transform)

            Z[, j] <- as.numeric(
                W_j %*% centered$X_centered
            )

            roots[j] <- centered$root[1]
        }
    }

    # Original P.tbl convention: add GLS roots back.
    X <- sweep(Z, 2, roots, "+")

    result <- list(
        X = X,
        Z = Z,
        roots = roots,
        pagel_lam = pagel_lam_est,
        lambda_used = lambda_used,
        shared = shared,
        C_shared = C_shared,
        W_shared = W_shared,
        pagel_lam_mode_selected = pagel_lam_mode,
        pagel_lam_model_selection = if (is.null(auto_res)) {
            NULL
        } else {
            auto_res$aic
        }
    )

    if (!is.null(hfit)) {
        result$pagel_lam_map <- hfit$pagel_lam_post_map
        result$pagel_lam_hyper_a <- hfit$a
        result$pagel_lam_hyper_b <- hfit$b
        result$pagel_lam_grid <- hfit$lam_grid
        result$pagel_lam_bin_weights <- hfit$bin_weights
        result$pagel_lam_posterior <- hfit$posterior
        result$hierarchical_converged <- hfit$converged
    }

    result
}

# ============================================================
# Metadata and empirical data
# ============================================================

generate_metadata <- function(metadata_file) {
    metadata <- read.table(
        metadata_file,
        header = TRUE,
        comment.char = "",
        stringsAsFactors = FALSE
    )

    if (!all(c("species", "sample_id") %in% colnames(metadata))) {
        stop("Metadata needs species and sample_id columns.")
    }

    metadata %>%
        group_by(species) %>%
        slice(1) %>%
        ungroup()
}

generate_metadata2 <- function(metadata_file, abundance) {
    metadata <- read.table(
        metadata_file,
        header = TRUE,
        comment.char = "",
        stringsAsFactors = FALSE
    )

    if (!all(c("species", "sample_id") %in% colnames(metadata))) {
        stop("Metadata needs species and sample_id columns.")
    }

    if (anyDuplicated(metadata$sample_id)) {
        stop("Duplicated sample_id values in metadata.")
    }

    abundance <- as.data.frame(abundance)
    abundance$taxon <- rownames(abundance)
    rownames(abundance) <- NULL

    abundance_long <- abundance %>%
        pivot_longer(
            cols = -taxon,
            names_to = "sample_id",
            values_to = "abundance"
        )

    merged_data <- inner_join(
        abundance_long,
        metadata,
        by = "sample_id"
    )

    if (nrow(merged_data) == 0) {
        stop("No sample IDs overlap between abundance and metadata.")
    }

    totals <- merged_data %>%
        group_by(sample_id) %>%
        summarize(total = sum(abundance), .groups = "drop")

    if (any(!is.finite(totals$total)) ||
        any(totals$total <= 0)) {
        stop("Invalid or zero-total metadata samples.")
    }

    merged_data <- merged_data %>%
        group_by(sample_id) %>%
        mutate(abundance = abundance / sum(abundance)) %>%
        ungroup()

    average_abundance <- merged_data %>%
        group_by(species, taxon) %>%
        summarize(
            average_abundance = mean(abundance),
            .groups = "drop"
        )

    average_abundance_wide <- average_abundance %>%
        pivot_wider(
            names_from = species,
            values_from = average_abundance
        )

    average_abundance_wide <- as.data.frame(
        average_abundance_wide
    )

    rownames(average_abundance_wide) <-
        average_abundance_wide$taxon

    average_abundance_wide$taxon <- NULL
    average_abundance_wide
}

read_data <- function(C, abundance) {
    abundance <- as.matrix(abundance)

    abundance <- abundance[
        match(colnames(C), rownames(abundance)),
        ,
        drop = FALSE
    ]

    if (anyNA(abundance)) {
        stop("Missing abundance values or unmatched species.")
    }

    if (!is.numeric(abundance) || any(abundance < 0)) {
        stop("Abundance data must be numeric and nonnegative.")
    }

    abundance <- abundance[
        ,
        apply(abundance, 2, function(x) any(x != 0)),
        drop = FALSE
    ]

    # Original empirical-data pseudocount retained.
    abundance <- abundance + 1e-5

    list(
        C = C,
        abundance = abundance,
        prop = abundance
    )
}

get_grp_info <- function(grp_infile, species_exclude) {
    grp_info <- read.table(
        grp_infile,
        header = TRUE,
        row.names = 1,
        fill = TRUE,
        stringsAsFactors = FALSE,
        comment.char = "",
        check.names = FALSE
    )

    grp_info[
        !rownames(grp_info) %in% species_exclude,
        ,
        drop = FALSE
    ]
}

make_grp_list <- function(df, trait_col, colors = NULL) {
    if (!is.data.frame(df)) {
        stop("df must be a data.frame.")
    }

    if (!trait_col %in% colnames(df)) {
        stop("Trait column not found: ", trait_col)
    }

    if (anyNA(df[[trait_col]])) {
        stop("Missing trait-group labels.")
    }

    split_groups <- split(
        rownames(df),
        df[[trait_col]],
        drop = TRUE
    )

    if (is.null(colors)) {
        colors <- grDevices::rainbow(length(split_groups))
    }

    Map(
        function(labels, color) {
            list(labels = labels, col = color)
        },
        split_groups,
        colors
    )
}

# ============================================================
# Simulations
# ============================================================

simulate_covariance3 <- function(
    n = 5,
    rate = 1,
    exponent = 0
) {
    Q <- qr.Q(qr(matrix(rnorm(n^2), n)))

    base_eigs <- rexp(n, rate = 1)
    base_eigs <- base_eigs / max(base_eigs)

    eigs <- base_eigs^exponent
    eigs <- eigs / mean(eigs)

    Rho <- cov2cor(
        Q %*% diag(eigs, nrow = n) %*% t(Q)
    )

    standard_deviations <- sqrt(rexp(n, rate = rate))

    D <- diag(standard_deviations, nrow = n)
    Sigma <- D %*% Rho %*% D

    list(Rho = Rho, Sigma = Sigma)
}

get_binary <- function(abundance, rs) {
    root_value <- rs[length(rs)]
    n_trait <- ncol(abundance)

    liability <- log(abundance[, n_trait]) - root_value

    rownames(abundance)[liability > 0]
}

do_sim <- function(
    tnum,
    bnum,
    lambda,
    mu,
    rho,
    age,
    exponent,
    outdir
) {
    trees <- TreeSim::sim.bd.taxa.age(
        tnum, 1, lambda, mu, rho, age
    )

    tree <- trees[[1]]

    ape::write.tree(
        tree,
        file = file.path(outdir, "sim.tree")
    )

    C <- ape::vcv.phylo(tree)
    tree_height <- max(diag(C))

    nsim <- bnum + 1
    mean_a <- 0
    sd_a <- 1

    sim_cov_res <- simulate_covariance3(
        n = nsim,
        rate = tree_height,
        exponent = exponent
    )

    Sigma <- sim_cov_res$Sigma
    Rho <- sim_cov_res$Rho

    max_trait_attempts <- 100L
    min_state_size <- ceiling(0.2 * tnum)

    for (trait_attempt in seq_len(max_trait_attempts)) {
        rs <- rnorm(nsim, mean_a, sd_a)

        latent <- as.matrix(
            mvMORPH::mvSIM(
                tree,
                model = "BM1",
                nsim = 1,
                param = list(
                    sigma = Sigma,
                    theta = rs
                )
            )
        )

        if (is.null(rownames(latent))) {
            rownames(latent) <- tree$tip.label
        }

        latent <- latent[rownames(C), , drop = FALSE]

        above_names <- rownames(latent)[
            latent[, nsim] > rs[nsim]
        ]

        state_sizes <- c(
            length(above_names),
            tnum - length(above_names)
        )

        if (all(state_sizes >= min_state_size)) break
    }

    if (!all(state_sizes >= min_state_size)) {
        stop(
            "Could not simulate trait states with at least 20% ",
            "of samples per state after ",
            max_trait_attempts,
            " attempts."
        )
    }

    microbial_latent <- latent[
        , seq_len(bnum), drop = FALSE
    ]

    colnames(microbial_latent) <- paste0(
        "feature_", seq_len(bnum)
    )

    abundance <- exp(microbial_latent)
    prop <- back_transform_clr_to_prop(microbial_latent)

    # Retain the original unused root draw so ordinary simulations
    # consume the same extra random draws as the supplied script.
    invisible(rnorm(nsim, mean = mean_a, sd = sd_a))

    all_names <- c(
        colnames(microbial_latent),
        "phenotype_liability"
    )

    dimnames(Sigma) <- list(all_names, all_names)
    dimnames(Rho) <- list(all_names, all_names)

    list(
        abundance = abundance,
        prop = prop,
        C = C,
        above_names = above_names,
        tree = tree,
        Sigma = Sigma,
        Rho = Rho
    )
}

parse_sim_pagel_lam_spec <- function(spec, n_features) {
    spec <- trimws(spec)

    if (grepl(
        "^beta([(:=,])",
        spec,
        ignore.case = TRUE
    )) {
        payload <- sub(
            "^beta\\s*[:(=,]\\s*",
            "",
            spec,
            ignore.case = TRUE
        )

        payload <- sub("\\)$", "", payload)

        parts <- strsplit(
            payload, "[,[:space:]]+"
        )[[1]]

        parts <- parts[nzchar(parts)]

        if (length(parts) != 2) {
            stop("Beta lambda specification must look like beta:2,5")
        }

        alpha <- as.numeric(parts[1])
        beta <- as.numeric(parts[2])

        if (!is.finite(alpha) ||
            !is.finite(beta) ||
            alpha <= 0 ||
            beta <= 0) {
            stop("Beta shape parameters must be positive.")
        }

        return(list(
            values = rbeta(n_features, alpha, beta),
            source = "beta",
            spec = spec,
            alpha = alpha,
            beta = beta
        ))
    }

    value <- as.numeric(spec)

    if (!is.finite(value) || value < 0 || value > 1) {
        stop(
            "Simulation lambda must be a number in [0,1] ",
            "or a specification such as beta:2,5."
        )
    }

    list(
        values = rep(value, n_features),
        source = "fixed",
        spec = spec,
        alpha = NA_real_,
        beta = NA_real_
    )
}

align_feature_covariance <- function(
    Sigma,
    Rho,
    feature_names
) {
    n_features <- length(feature_names)

    if (n_features == 0 ||
        nrow(Sigma) < n_features ||
        ncol(Sigma) < n_features) {
        stop("Invalid simulated feature covariance dimensions.")
    }

    Sigma <- Sigma[
        seq_len(n_features),
        seq_len(n_features),
        drop = FALSE
    ]

    Rho <- Rho[
        seq_len(n_features),
        seq_len(n_features),
        drop = FALSE
    ]

    dimnames(Sigma) <- list(feature_names, feature_names)
    dimnames(Rho) <- list(feature_names, feature_names)

    list(Sigma = Sigma, Rho = Rho)
}

simulate_pagel_lam_clr_data <- function(
    C,
    sim_pagel_lam_res,
    Sigma,
    feature_names = NULL
) {
    lam_values <- sim_pagel_lam_res$values
    n_features <- length(lam_values)
    n_tips <- nrow(C)

    Sigma <- as.matrix(Sigma)

    has_trait <- (
        nrow(Sigma) == n_features + 1 &&
        ncol(Sigma) == n_features + 1
    )

    if (!has_trait &&
        !(nrow(Sigma) == n_features &&
          ncol(Sigma) == n_features)) {
        stop("Sigma dimensions do not match simulated features.")
    }

    if (has_trait) {
        lam_values <- c(lam_values, mean(lam_values))
    }

    n_variables <- length(lam_values)

    C_lams <- lapply(
        lam_values,
        function(lam) make_C_pagel_lam(C, lam)
    )

    if (length(unique(round(lam_values, 12))) == 1) {
        L_C <- t(chol(C_lams[[1]]))
        U_Sigma <- chol(Sigma)

        X <- L_C %*%
            matrix(
                rnorm(n_tips * n_variables),
                n_tips,
                n_variables
            ) %*%
            U_Sigma
    } else {
        # Original heterogeneous-lambda joint covariance
        # construction retained.
        joint_cov <- matrix(
            NA_real_,
            n_tips * n_variables,
            n_tips * n_variables
        )

        for (j in seq_len(n_variables)) {
            row_idx <- (
                (j - 1) * n_tips + 1
            ):(j * n_tips)

            for (k in seq_len(n_variables)) {
                col_idx <- (
                    (k - 1) * n_tips + 1
                ):(k * n_tips)

                joint_cov[row_idx, col_idx] <- (
                    Sigma[j, k] *
                    sqrt(pmax(
                        C_lams[[j]] * C_lams[[k]],
                        0
                    ))
                )
            }
        }

        joint_cov <- ensure_spd(joint_cov)

        x_vec <- as.numeric(
            MASS::mvrnorm(
                1,
                mu = rep(0, n_tips * n_variables),
                Sigma = joint_cov
            )
        )

        X <- matrix(
            x_vec,
            nrow = n_tips,
            ncol = n_variables
        )
    }

    rownames(X) <- rownames(C)

    trait_group_names <- NULL

    if (has_trait) {
        liability <- X[, n_features + 1]

        trait_group_names <- rownames(X)[liability > 0]

        X <- X[
            , seq_len(n_features), drop = FALSE
        ]
    }

    X <- sweep(X, 1, rowMeans(X), "-")

    if (!is.null(feature_names)) {
        colnames(X) <- feature_names
    }

    prop <- back_transform_clr_to_prop(X)
    log_prop <- log(prop)

    log_prop_geomean <- sweep(
        log_prop, 1, rowMeans(log_prop), "-"
    )

    list(
        prop = prop,
        log_prop = log_prop,
        log_prop_geomean = log_prop_geomean,
        trait_group_names = trait_group_names
    )
}

simulate_discrete_trait <- function(
    C,
    pagel_lam,
    max_attempts = 100L,
    min_proportion = 0.04
) {
    C_lam <- make_C_pagel_lam(C, pagel_lam)
    n_samples <- nrow(C_lam)
    min_state_size <- ceiling(min_proportion * n_samples)

    for (attempt in seq_len(max_attempts)) {
        liability <- as.numeric(
            MASS::mvrnorm(
                1,
                mu = rep(0, n_samples),
                Sigma = C_lam
            )
        )

        liability <- liability - mean(liability)
        trait_states <- ifelse(liability > 0, "1", "0")

        state_sizes <- table(
            factor(trait_states, levels = c("0", "1"))
        )

        if (all(state_sizes >= min_state_size)) {
            names(trait_states) <- rownames(C_lam)
            return(names(trait_states[trait_states == "1"]))
        }
    }

    stop(
        "Could not simulate trait states with at least ",
        min_proportion * 100,
        "% of samples per state."
    )
}

# ============================================================
# Optional original-style phylogenetic feature filter
# ============================================================

check_BM <- function(
    abundance,
    tree,
    filter_P,
    mode
) {
    abundance <- as.matrix(abundance)
    n_features <- ncol(abundance)

    phylo_sig <- data.frame(
        P = rep(1, n_features),
        K = rep(1, n_features)
    )

    C <- ape::vcv.phylo(tree)

    for (i in seq_len(n_features)) {
        trait <- log(abundance[, i])

        names(trait) <- rownames(abundance)
        trait <- trait[rownames(C)]

        if (any(!is.finite(trait)) ||
            sd(trait) < 1e-12) {
            next
        }

        if (mode == "lambda") {
            result <- phytools::phylosig(
                tree,
                trait,
                method = "lambda",
                test = TRUE
            )

            phylo_sig$P[i] <- result$P
        } else if (mode == "BM") {
            fitted_lambda <- estimate_pagel_lam_mle(
                trait, C
            )

            ll_fit <- logLik_pagel_lam_one_trait(
                trait, C, fitted_lambda
            )

            ll_BM <- logLik_pagel_lam_one_trait(
                trait, C, 1
            )

            statistic <- max(
                0, 2 * (ll_fit - ll_BM)
            )

            # Approximate legacy LRT calibration retained.
            phylo_sig$P[i] <- pchisq(
                statistic,
                df = 1,
                lower.tail = FALSE
            )
        } else {
            stop("Unknown feature-filter mode.")
        }
    }

    phylo_sig
}

# ============================================================
# Groups and clustering statistics
# ============================================================

get_phylo_groups <- function(tree) {
    root_node <- setdiff(
        tree$edge[, 1],
        tree$edge[, 2]
    )

    if (length(root_node) != 1) {
        stop("Could not identify one tree root.")
    }

    children <- tree$edge[
        tree$edge[, 1] == root_node,
        2
    ]

    if (length(children) < 2) {
        stop("The root must have at least two descendants.")
    }

    colors <- if (length(children) == 2) {
        c("green", "purple")
    } else {
        grDevices::rainbow(length(children))
    }

    groups <- lapply(seq_along(children), function(i) {
        child <- children[i]

        tips <- if (child <= ape::Ntip(tree)) {
            child
        } else {
            unlist(
                phangorn::Descendants(
                    tree, child, type = "tips"
                )
            )
        }

        list(
            labels = sort(tree$tip.label[tips]),
            col = colors[i]
        )
    })

    names(groups) <- paste0(
        "group", seq_along(groups)
    )

    groups
}

get_group_factor <- function(sample_names, grp_list) {
    if (is.null(grp_list)) return(NULL)

    group_map <- unlist(lapply(
        names(grp_list),
        function(g) {
            setNames(
                rep(g, length(grp_list[[g]]$labels)),
                grp_list[[g]]$labels
            )
        }
    ))

    if (anyDuplicated(names(group_map))) {
        stop("A sample occurs in more than one group.")
    }

    grp_factor <- droplevels(
        factor(group_map[sample_names])
    )

    if (anyNA(grp_factor)) {
        stop("Group labels are missing for some ordination samples.")
    }

    grp_factor
}

fisher_ratio <- function(coords, group) {
    coords <- as.matrix(coords)
    grand_center <- colMeans(coords)

    SB <- sum(vapply(
        levels(group),
        function(g) {
            Xg <- coords[group == g, , drop = FALSE]
            difference <- colMeans(Xg) - grand_center

            nrow(Xg) * sum(difference^2)
        },
        numeric(1)
    ))

    SW <- sum(vapply(
        levels(group),
        function(g) {
            Xg <- coords[group == g, , drop = FALSE]
            residuals <- sweep(
                Xg, 2, colMeans(Xg), "-"
            )

            sum(residuals^2)
        },
        numeric(1)
    ))

    if (SW == 0) {
        return(if (SB > 0) Inf else NA_real_)
    }

    SB / SW
}

davies_bouldin <- function(coords, group) {
    coords <- as.matrix(coords)
    groups <- levels(group)

    if (length(groups) < 2) return(NA_real_)

    centroids <- do.call(rbind, lapply(
        groups,
        function(g) {
            colMeans(coords[group == g, , drop = FALSE])
        }
    ))
    colnames(centroids) <- colnames(coords)

    rownames(centroids) <- groups

    scatter <- vapply(
        groups,
        function(g) {
            Xg <- coords[group == g, , drop = FALSE]

            residuals <- sweep(
                Xg, 2, centroids[g, ], "-"
            )

            mean(sqrt(rowSums(residuals^2)))
        },
        numeric(1)
    )

    centroid_distance <- as.matrix(dist(centroids))

    ratios <- outer(scatter, scatter, "+") /
        centroid_distance

    diag(ratios) <- NA_real_

    mean(apply(
        ratios, 1, max, na.rm = TRUE
    ))
}

check_clustering <- function(
    pcoa_res,
    pcoa_name,
    grp_list,
    outfile,
    pc = 2L
) {
    if (is.null(grp_list)) {
        values <- c(NA_real_, NA_real_)
    } else {
        grp_factor <- get_group_factor(
            rownames(pcoa_res$points),
            grp_list
        )

        if (nlevels(grp_factor) < 2) {
            values <- c(NA_real_, NA_real_)
        } else {
            points <- as.matrix(pcoa_res$points)
            if (ncol(points) >= pc) {
                coords <- points[, seq_len(pc), drop = FALSE]
            } else {
                coords <- cbind(points, matrix(
                    0, nrow(points), pc - ncol(points)
                ))
                rownames(coords) <- rownames(points)
            }

            values <- c(
                fisher_ratio(coords, grp_factor),
                davies_bouldin(coords, grp_factor)
            )
        }
    }

    cat(
        pcoa_name,
        values[1],
        values[2],
        "\n",
        file = outfile,
        append = TRUE,
        sep = "\t"
    )
}

# ============================================================
# Original-style PERMANOVA output
# ============================================================

write_adonis_results <- function(
    pcoa_res,
    grp_list,
    outdir,
    outfile,
    pcoa_name,
    permutations = 999
) {
    adonis_dir <- file.path(outdir, "adonis")

    dir.create(
        adonis_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    sample_names <- rownames(pcoa_res$points)

    grp_factor <- get_group_factor(
        sample_names, grp_list
    )

    coords_all <- as.matrix(pcoa_res$points)
    coords_2 <- get_first_two(coords_all)

    run_adonis <- function(coords) {
        if (is.null(grp_factor) ||
            nlevels(grp_factor) < 2 ||
            nlevels(grp_factor) >= length(grp_factor)) {
            return(data.frame(
                term = "grp_factor",
                R2 = NA_real_,
                P_value = NA_real_
            ))
        }

        fit <- vegan::adonis2(
            coords ~ grp_factor,
            data = data.frame(grp_factor = grp_factor),
            method = "euclidean",
            permutations = permutations
        )

        fit_df <- as.data.frame(fit)
        fit_df$term <- rownames(fit_df)

        keep <- !fit_df$term %in% c("Total", "Residual")
        fit_df <- fit_df[keep, , drop = FALSE]

        p_value <- if ("Pr(>F)" %in% colnames(fit_df)) {
            fit_df[["Pr(>F)"]]
        } else {
            rep(NA_real_, nrow(fit_df))
        }

        data.frame(
            term = fit_df$term,
            R2 = fit_df$R2,
            P_value = p_value
        )
    }

    all_axes <- run_adonis(coords_all)
    first_two <- run_adonis(coords_2)

    all_axes$pcoa <- pcoa_name
    first_two$pcoa <- pcoa_name

    all_axes <- all_axes[
        , c("pcoa", "term", "R2", "P_value")
    ]

    first_two <- first_two[
        , c("pcoa", "term", "R2", "P_value")
    ]

    write_one <- function(x, path) {
        write.table(
            x,
            file = path,
            sep = "\t",
            quote = FALSE,
            row.names = FALSE,
            col.names = !file.exists(path),
            append = file.exists(path)
        )
    }

    write_one(
        all_axes,
        file.path(
            adonis_dir,
            paste0(outfile, "_all_axes.tbl")
        )
    )

    pc1_pc2_suffix <- if (outfile == "by_trait") {
        "_all_pc1_pc2.tbl"
    } else {
        "_pc1_pc2.tbl"
    }

    write_one(
        first_two,
        file.path(
            adonis_dir,
            paste0(outfile, pc1_pc2_suffix)
        )
    )
}

write_adonis_results_for_groups <- function(
    pcoa_res,
    outdir,
    pcoa_name,
    grp_list_phylo = NULL,
    grp_list_trait = NULL,
    permutations = 999
) {
    write_adonis_results(
        pcoa_res,
        grp_list_trait,
        outdir,
        "by_trait",
        pcoa_name,
        permutations
    )

    write_adonis_results(
        pcoa_res,
        grp_list_phylo,
        outdir,
        "by_phylo",
        pcoa_name,
        permutations
    )
}

write_group_list <- function(
    grp_list,
    outdir,
    filename = "grp_list_by_phylo.tbl"
) {
    adonis_dir <- file.path(outdir, "adonis")

    dir.create(
        adonis_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    if (is.null(grp_list)) {
        group_df <- data.frame(
            group = character(),
            sample = character(),
            color = character()
        )
    } else {
        group_df <- do.call(
            rbind,
            lapply(names(grp_list), function(g) {
                labels <- as.character(
                    grp_list[[g]]$labels
                )

                data.frame(
                    group = rep(g, length(labels)),
                    sample = labels,
                    color = rep(
                        grp_list[[g]]$col,
                        length(labels)
                    ),
                    stringsAsFactors = FALSE
                )
            })
        )
    }

    write.table(
        group_df,
        file = file.path(adonis_dir, filename),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

# ============================================================
# Original-style plots, using actual ordination coordinates
# ============================================================

create_single_plot <- function(
    pcoa_res,
    color = "black",
    title = "PCoA Plot",
    group_samples = NULL,
    outlier_k = 100
) {
    coords <- as.data.frame(
        get_first_two(pcoa_res$points)
    )

    coords$Sample <- rownames(pcoa_res$points)
    coords$Color <- color

    if (!is.null(group_samples)) {
        for (grp in group_samples) {
            coords$Color[
                coords$Sample %in% grp$labels
            ] <- grp$col
        }
    }

    # Retain original sum-of-eigenvalues percentage convention.
    prop_explained <- normalize_eigenvalues(pcoa_res$eig)

    pc1_fraction <- prop_explained[1]

    pc2_fraction <- if (ncol(pcoa_res$points) >= 2) {
        prop_explained[2]
    } else {
        0
    }

    pc1_lab <- paste0(
        "PC1 (", round(pc1_fraction * 100, 1), "%)"
    )

    pc2_lab <- paste0(
        "PC2 (", round(pc2_fraction * 100, 1), "%)"
    )

    centroid <- colMeans(coords[, c("PC1", "PC2")])

    coords$dist <- sqrt(
        (coords$PC1 - centroid["PC1"])^2 +
        (coords$PC2 - centroid["PC2"])^2
    )

    threshold <- if (is.infinite(outlier_k)) {
        Inf
    } else {
        as.numeric(quantile(coords$dist, 0.75)) +
            outlier_k * IQR(coords$dist)
    }

    coords$outlier <- coords$dist > threshold

    if (sum(!coords$outlier) < 2) {
        coords$outlier[] <- FALSE
    }

    cat(
        "Proportion of outliers:\t",
        mean(coords$outlier),
        "\n"
    )

    expand_range <- function(x) {
        limits <- range(x)
        width <- diff(limits)

        if (!is.finite(width) || width == 0) {
            width <- max(abs(limits), 1)
        }

        limits + c(-0.1, 0.1) * width
    }

    keep <- !coords$outlier

    plot(
        coords$PC1[keep],
        coords$PC2[keep],
        pch = 1,
        col = coords$Color[keep],
        xlab = pc1_lab,
        ylab = pc2_lab,
        main = title,
        asp = 1,
        xlim = expand_range(coords$PC1[keep]),
        ylim = expand_range(coords$PC2[keep])
    )

    cex_of_host <- min(
        0.8, 0.8 * 10 / nrow(coords)
    )

    text(
        coords$PC1[keep],
        coords$PC2[keep],
        labels = coords$Sample[keep],
        pos = 4,
        cex = cex_of_host
    )

    if (any(coords$outlier)) {
        points(
            coords$PC1[coords$outlier],
            coords$PC2[coords$outlier],
            pch = 4,
            col = "red",
            lwd = 2
        )
    }

    if (!is.null(group_samples)) {
        for (grp in group_samples) {
            sel <- (
                coords$Sample %in% grp$labels &
                !coords$outlier
            )

            if (sum(sel) >= 3) {
                try(
                    vegan::ordiellipse(
                        coords[sel, c("PC1", "PC2")],
                        groups = rep(1, sum(sel)),
                        kind = "sd",
                        conf = 0.95,
                        draw = "lines",
                        lwd = 1.2,
                        col = grp$col
                    ),
                    silent = TRUE
                )
            }
        }
    }

    invisible(coords)
}

plot_graphs <- function(
    pcoas,
    tree,
    grp_list,
    outlier_k
) {
    if (length(pcoas) == 6) {
        # Six ordination panels plus one full-width tree panel.
        layout(matrix(
            c(1, 2, 3, 4, 5, 6, 7, 7),
            nrow = 4,
            byrow = TRUE
        ))
    } else {
        # --inter: two ordinations and a full-width tree.
        layout(matrix(
            c(1, 2, 3, 3),
            nrow = 2,
            byrow = TRUE
        ))
    }

    par(mar = c(4.5, 4.5, 4, 1))

    titles <- c(
        pcoa_1 = "pcoa_1: PCoA BC-distance",
        pcoa_2 = "pcoa_2: PCA\n(CLR, standard)",
        pcoa_3 = "pcoa_3: Revell phyloPCA\n(CLR, species scores)",
        "pcoa_3.5" = "pcoa_3.5: PCA\n(CLR, phylo whitened)",
        "pcoa_3.6" = "pcoa_3.6: Centered PCA\n(CLR, phylo whitened)",
        pcoa_4 = "pcoa_4: PCoA BC-distance\n(back-transformed prop2)"
    )

    default_colors <- c(
        pcoa_1 = "green",
        pcoa_2 = "cyan",
        pcoa_3 = "red",
        "pcoa_3.5" = "orange",
        "pcoa_3.6" = "darkgoldenrod",
        pcoa_4 = "purple"
    )

    for (name in names(pcoas)) {
        create_single_plot(
            pcoa_res = pcoas[[name]],
            color = default_colors[[name]],
            title = titles[[name]],
            group_samples = grp_list,
            outlier_k = outlier_k
        )
    }

    tip_colors <- rep("black", length(tree$tip.label))

    if (!is.null(grp_list)) {
        for (g in grp_list) {
            tip_colors[
                tree$tip.label %in% g$labels
            ] <- g$col
        }
    }

    plot(
        tree,
        tip.color = tip_colors,
        cex = 0.6,
        label.offset = 0.01
    )
}

# ============================================================
# Covariance-comparison file format
# ============================================================

covariance_variance_explained <- function(covariance) {
    eigvals <- eigen(
        (covariance + t(covariance)) / 2,
        symmetric = TRUE,
        only.values = TRUE
    )$values

    # CLR centering creates a structural zero eigenvalue.
    eigvals[eigvals < 0 &
        abs(eigvals) < max(eigvals) * 1e-10] <- 0

    normalize_eigenvalues(sort(eigvals, decreasing = TRUE))
}

calculate_correl_with_covariance <- function(
    reference_variance,
    pcoas,
    outfile
) {
    len <- length(reference_variance)
    len2 <- min(3, len)
    len3 <- min(3, len)

    title <- paste(
        "pcoa_name",
        "Correlation_coefficient",
        paste0("RMSD_top", len2),
        paste0("MRB_top", len3),
        sep = "\t"
    )

    writeLines(title, outfile)

    for (name in names(pcoas)) {
        pcoa <- pcoas[[name]]
        pcoa_norm <- normalize_eigenvalues(pcoa$eig)

        compare_len <- min(
            length(reference_variance),
            length(pcoa_norm)
        )

        top_len <- min(3, compare_len)

        comparison <- seq_len(compare_len)
        top <- seq_len(top_len)

        correl_eigval <- safe_cor(
            reference_variance[comparison],
            pcoa_norm[comparison]
        )

        rmsd <- sqrt(mean(
            (
                reference_variance[top] -
                pcoa_norm[top]
            )^2
        ))

        denominator <- reference_variance[top]

        mrb <- if (
            any(!is.finite(denominator)) ||
            any(denominator == 0)
        ) {
            NA_real_
        } else {
            mean(
                (pcoa_norm[top] - denominator) /
                    denominator
            )
        }

        cat(
            name,
            correl_eigval,
            rmsd,
            mrb,
            "\n",
            file = outfile,
            append = TRUE,
            sep = "\t"
        )
    }
}

# ============================================================
# Defaults, retained where possible from the original script
# ============================================================

lambda <- 5
mu <- 5
rho <- 0.001
age <- 7.5

is_one <- FALSE
is_sim <- FALSE
is_inter <- FALSE

filter_mode <- "BM"
filter_P <- 1
is_check <- FALSE

exponent <- 0
tnum <- 10
bnum <- 8

transform <- "garland"
dist_method <- "euclidean"
is_standardize <- FALSE
outlier_k <- 100

species_exclude <- character()
pagel_lam_mode <- "hierarchical"

# "auto":
# - shared whitening lambda -> reuse it for Revell phyloPCA;
# - feature-specific whitening -> estimate one global lambda.
phylo_pca_lambda_spec <- 1

hierarchical_K <- 8
pseudocount <- 1e-6
permutations <- 999L

outdir <- NULL
is_force <- FALSE
grp_info <- NULL

# ============================================================
# Command-line options
# ============================================================

spec <- matrix(c(
    "tree",               "t", 2, "character",
    "abundance",          "a", 2, "character",
    "metadata",           "m", 2, "character",
    "one",                "O", 0, "logical",
    "all",                "A", 0, "logical",
    "transform",          NA,  2, "character",

    "sim",                "s", 0, "logical",
    "check",              "c", 2, "character",
    "filter_P",           "p", 2, "double",

    "grp",                "g", 2, "character",
    "feature",            "f", 2, "character",

    "exponent",           "e", 2, "double",
    "tnum",               "T", 2, "integer",
    "bnum",               "B", 2, "integer",
    "bd",                 "b", 2, "character",
    "dist",               "d", 2, "character",
    "inter",              "i", 0, "logical",
    "standardize",        "S", 0, "logical",

    "pagel_lam_mode",      "P", 2, "character",
    "pagel_lam_sim",       NA,  2, "character",
    "sim_pagel_lam",       NA,  2, "character",
    "phylo_pca_lambda",    NA,  2, "character",
    "hierarchical_K",      NA,  2, "integer",

    "outlier",            NA,  2, "double",
    "species_exclude",    "_", 2, "character",
    "sim_discrete_trait", "D", 0, "logical",
    "binary_rate",        "r", 2, "double",
    "seed",               NA,  2, "integer",
    "pseudocount",        NA,  2, "double",
    "permutations",       NA,  2, "integer",

    "help",               "h", 0, "logical",
    "outdir",             "o", 1, "character",
    "force",              NA,  0, "logical"
), byrow = TRUE, ncol = 4)

opt <- getopt(spec)

if (!is.null(opt$help)) {
    cat(getopt(spec, usage = TRUE))

    cat(
        "\nNotes:\n",
        "  pcoa_3 is Revell phyloPCA.\n",
        "  pcoa_3.5 is PCA of GLS-centered whitened CLR values.\n",
        "  pcoa_3.6 centers those whitened values before PCA.\n",
        "  --pagel_lam_mode none means BM covariance, lambda=1.\n",
        "  --phylo_pca_lambda accepts auto, global, or a number in [0,1].\n",
        "  --permutations 0 outputs descriptive R2 without permutation p-values.\n",
        "  --inter outputs only pcoa_1 and pcoa_2.\n",
        sep = ""
    )

    quit(status = 0)
}

if (!is.null(opt$seed)) {
    set.seed(opt$seed)
}

is_one <- isTRUE(opt$one)
if (isTRUE(opt$all)) is_one <- FALSE

is_sim <- isTRUE(opt$sim)
is_inter <- isTRUE(opt$inter)
is_standardize <- isTRUE(opt$standardize)
is_force <- isTRUE(opt$force)

transform <- value_or(opt$transform, transform)
exponent <- value_or(opt$exponent, exponent)
tnum <- value_or(opt$tnum, tnum)
bnum <- value_or(opt$bnum, bnum)
dist_method <- value_or(opt$dist, dist_method)
outlier_k <- value_or(opt$outlier, outlier_k)

pagel_lam_mode <- value_or(
    opt$pagel_lam_mode,
    pagel_lam_mode
)

phylo_pca_lambda_spec <- value_or(
    opt$phylo_pca_lambda,
    phylo_pca_lambda_spec
)

hierarchical_K <- value_or(
    opt$hierarchical_K,
    hierarchical_K
)

pseudocount <- value_or(opt$pseudocount, pseudocount)
permutations <- value_or(opt$permutations, permutations)

if (tnum < 3 || bnum < 2) {
    stop("Use tnum >= 3 and bnum >= 2.")
}

if (!is.finite(permutations) || permutations < 0) {
    stop("permutations must be nonnegative.")
}

if (dist_method != "euclidean") {
    warning(
        "--dist is ignored for pcoa_2, pcoa_3, pcoa_3.5, and pcoa_3.6: ",
        "these are PCA analyses of CLR values."
    )
}

if (pagel_lam_mode == "hierchical") {
    pagel_lam_mode <- "hierarchical"
}

allowed_pagel_lam_modes <- c(
    "global",
    "per_feature",
    "hierarchical",
    "beta",
    "none",
    "auto"
)

if (!pagel_lam_mode %in% allowed_pagel_lam_modes) {
    stop(
        "pagel_lam_mode must be one of: ",
        paste(allowed_pagel_lam_modes, collapse = ", ")
    )
}

if (!is.null(opt$check)) {
    checks <- strsplit(opt$check, ",")[[1]]
    filter_mode <- checks[1]

    if (length(checks) >= 2) {
        filter_P <- as.numeric(checks[2])
    }

    is_check <- TRUE
}

if (!is.null(opt$filter_P)) {
    filter_P <- opt$filter_P
}

if (is_check &&
    (!filter_mode %in% c("BM", "lambda") ||
     !is.finite(filter_P))) {
    stop("Invalid --check specification.")
}

if (!is.null(opt$bd)) {
    params <- as.numeric(
        strsplit(opt$bd, ",")[[1]]
    )

    if (length(params) != 4 ||
        any(!is.finite(params))) {
        stop("--bd must be lambda,mu,rho,age")
    }

    lambda <- params[1]
    mu <- params[2]
    rho <- params[3]
    age <- params[4]
}

sim_pagel_lam_spec <- NULL

if (!is.null(opt$pagel_lam_sim)) {
    sim_pagel_lam_spec <- opt$pagel_lam_sim
}

if (!is.null(opt$sim_pagel_lam)) {
    if (!is.null(sim_pagel_lam_spec) &&
        !identical(sim_pagel_lam_spec, opt$sim_pagel_lam)) {
        stop("Conflicting simulation lambda specifications.")
    }

    sim_pagel_lam_spec <- opt$sim_pagel_lam
}

if (!is.null(opt$species_exclude)) {
    species_exclude <- as.character(
        read.table(
            opt$species_exclude,
            header = FALSE,
            stringsAsFactors = FALSE
        )[, 1]
    )
}

if (!is.null(opt$grp)) {
    grp_info <- get_grp_info(
        opt$grp,
        species_exclude
    )
}

feature <- opt$feature
sim_discrete_trait <- isTRUE(opt$sim_discrete_trait)

if (!is.null(opt$binary_rate)) {
    warning(
        "--binary_rate is retained for compatibility but is not ",
        "used by the liability-threshold simulator."
    )
}

if (is.null(opt$outdir)) {
    stop("--outdir is required.")
}

outdir <- opt$outdir

if (dir.exists(outdir)) {
    if (!is_force) {
        stop(
            "outdir ", outdir,
            " already exists. Use --force. Exiting ..."
        )
    }

    normalized_outdir <- normalizePath(outdir)

    protected <- unique(c(
        normalizePath("."),
        normalizePath("~"),
        "/"
    ))

    if (normalized_outdir %in% protected) {
        stop("Refusing to remove a protected directory.")
    }

    message("removing outdir ", outdir, " ......")
    unlink(outdir, recursive = TRUE, force = TRUE)
}

dir.create(outdir, recursive = TRUE)

writeLines(
    commandArgs(trailingOnly = FALSE),
    con = file.path(outdir, "cmd")
)

# ============================================================
# Load empirical data or simulate
# ============================================================

trait_group_names <- character()
Sigma <- NULL
Rho <- NULL
Sigma_joint <- NULL
sim_pagel_lam_res <- NULL

if (!is_sim) {
    if (is.null(opt$tree) ||
        is.null(opt$abundance)) {
        stop("Empirical analysis requires --tree and --abundance.")
    }

    tree <- ape::read.tree(opt$tree)

    abundance <- read.table(
        opt$abundance,
        header = TRUE,
        row.names = 1,
        comment.char = "",
        check.names = FALSE
    )

    if (!is.null(opt$metadata)) {
        # With metadata, abundance input is features x samples.
        if (is_one) {
            selected_samples <- generate_metadata(opt$metadata)

            overlapping_items <- intersect(
                colnames(abundance),
                selected_samples$sample_id
            )

            if (!length(overlapping_items)) {
                stop("No matching sample IDs in metadata.")
            }

            new_df <- abundance[
                , overlapping_items, drop = FALSE
            ]

            name_mapping <- setNames(
                selected_samples$species,
                selected_samples$sample_id
            )

            colnames(new_df) <- name_mapping[
                colnames(new_df)
            ]

            abundance <- t(as.matrix(new_df))
        } else {
            abundance <- t(as.matrix(
                generate_metadata2(
                    opt$metadata,
                    abundance
                )
            ))
        }
    } else {
        # Without metadata, abundance input is species x features.
        abundance <- as.matrix(abundance)
    }

    common <- intersect(
        tree$tip.label,
        rownames(abundance)
    )

    common <- setdiff(common, species_exclude)

    if (length(common) < 3) {
        stop("Fewer than three retained overlapping species.")
    }

    to_drop <- setdiff(tree$tip.label, common)

    if (length(to_drop)) {
        tree <- ape::drop.tip(tree, to_drop)
    }

    C <- ape::vcv.phylo(tree)

    data_res <- read_data(C, abundance)
    abundance <- data_res$abundance
    prop <- data_res$prop

    # Original empirical mean-abundance cutoff retained.
    keep_features <- colMeans(prop) > 0.01

    prop <- prop[
        , keep_features, drop = FALSE
    ]

    abundance <- abundance[
        , keep_features, drop = FALSE
    ]

    if (ncol(prop) < 2) {
        stop("Fewer than two features remain after abundance filtering.")
    }

    # Ensure Bray-Curtis input represents compositions.
    prop <- close_rows(prop)
} else {
    sim_res <- do_sim(
        tnum,
        bnum,
        lambda,
        mu,
        rho,
        age,
        exponent,
        outdir
    )

    C <- sim_res$C
    tree <- sim_res$tree
    prop <- sim_res$prop
    abundance <- sim_res$abundance

    trait_group_names <- sim_res$above_names

    Sigma <- sim_res$Sigma
    Rho <- sim_res$Rho

    if (length(species_exclude)) {
        retained <- setdiff(
            tree$tip.label,
            species_exclude
        )

        if (length(retained) < 3) {
            stop("Fewer than three retained simulated species.")
        }

        to_drop <- setdiff(
            tree$tip.label,
            retained
        )

        if (length(to_drop)) {
            tree <- ape::drop.tip(tree, to_drop)
        }

        C <- ape::vcv.phylo(tree)

        prop <- prop[
            rownames(C), , drop = FALSE
        ]

        abundance <- abundance[
            rownames(C), , drop = FALSE
        ]

        trait_group_names <- intersect(
            trait_group_names,
            rownames(C)
        )
    }
}

C <- ensure_spd(C)

prop <- as.matrix(
    prop[rownames(C), , drop = FALSE]
)

abundance <- as.matrix(
    abundance[rownames(C), , drop = FALSE]
)

if (is.null(colnames(prop))) {
    colnames(prop) <- paste0(
        "feature_", seq_len(ncol(prop))
    )
}

if (is.null(colnames(abundance))) {
    colnames(abundance) <- colnames(prop)
}

# ============================================================
# Optional original-position feature filtering
# ============================================================

if (is_check) {
    phylo_sig <- check_BM(
        prop,
        tree,
        filter_P,
        filter_mode
    )

    selected_cols <- if (filter_mode == "lambda") {
        which(phylo_sig$P < filter_P)
    } else {
        which(phylo_sig$P > filter_P)
    }

    if (length(selected_cols) < 3) {
        stop(
            "check BM: passed features < 3; ",
            "try a larger number for --bnum."
        )
    }

    cat("checking BM with the mode", filter_mode, "\n")
    cat(
        length(selected_cols),
        "out of",
        ncol(prop),
        "are kept\n\n"
    )

    old_n_features <- ncol(prop)

    abundance <- abundance[
        , selected_cols, drop = FALSE
    ]

    prop <- prop[
        , selected_cols, drop = FALSE
    ]

    prop <- close_rows(prop)

    if (is_sim) {
        # Keep phenotype in the joint covariance if present.
        has_trait <- nrow(Sigma) == old_n_features + 1

        covariance_indices <- if (has_trait) {
            c(selected_cols, old_n_features + 1)
        } else {
            selected_cols
        }

        Sigma <- Sigma[
            covariance_indices,
            covariance_indices,
            drop = FALSE
        ]

        Rho <- Rho[
            covariance_indices,
            covariance_indices,
            drop = FALSE
        ]
    }

    trait_group_names <- intersect(
        trait_group_names,
        rownames(prop)
    )
}

# ============================================================
# CLR transformation
# ============================================================

clr_res <- calculate_clr(prop, pseudocount)

prop <- clr_res$prop
log_prop <- clr_res$log_prop
log_prop_geomean <- clr_res$log_prop_geomean

if (is_sim) {
    Sigma_joint <- Sigma

    feature_cov <- align_feature_covariance(
        Sigma,
        Rho,
        colnames(log_prop_geomean)
    )

    Sigma <- feature_cov$Sigma
    Rho <- feature_cov$Rho
}

# ============================================================
# Optional lambda-specific simulation
# ============================================================

if (is_sim && !is.null(sim_pagel_lam_spec)) {
    sim_pagel_lam_res <- parse_sim_pagel_lam_spec(
        sim_pagel_lam_spec,
        ncol(log_prop_geomean)
    )

    sim_pagel_lam_data <- simulate_pagel_lam_clr_data(
        C = C,
        sim_pagel_lam_res = sim_pagel_lam_res,
        Sigma = Sigma_joint,
        feature_names = colnames(log_prop_geomean)
    )

    prop <- sim_pagel_lam_data$prop
    log_prop <- sim_pagel_lam_data$log_prop

    log_prop_geomean <-
        sim_pagel_lam_data$log_prop_geomean

    abundance <- prop

    if (!is.null(sim_pagel_lam_data$trait_group_names)) {
        trait_group_names <-
            sim_pagel_lam_data$trait_group_names
    }

    cat(
        "simulated CLR-scale data with pagel_lam_sim spec: ",
        sim_pagel_lam_res$spec,
        "\n",
        sep = ""
    )
}

if (is_sim &&
    isTRUE(sim_discrete_trait) &&
    is.null(sim_pagel_lam_res)) {
    trait_group_names <- simulate_discrete_trait(
        C,
        pagel_lam = 1
    )

    cat(
        "using Pagel-lambda liability-threshold trait with ",
        length(trait_group_names),
        " state-1 tips at lambda 1\n",
        sep = ""
    )
}

# ============================================================
# Original whitening transformation
# ============================================================

trans_res <- do_transformation(
    transform = transform,
    C = C,
    log_prop_geomean = log_prop_geomean,
    use_pagel_lam = TRUE,
    pagel_lam_mode = pagel_lam_mode,
    hierarchical_K = hierarchical_K
)

# Original P.tbl meaning retained.
P <- trans_res$X

# GLS-centered whitened residuals used for pcoa_3.5 and pcoa_3.6.
P_centered <- trans_res$Z

P_back <- back_transform_clr_to_prop(P)

pagel_lam_mode_used <- trans_res$pagel_lam_mode_selected

# ============================================================
# Select shared covariance for Revell phyloPCA
# ============================================================

if (phylo_pca_lambda_spec == "auto") {
    if (trans_res$shared) {
        phylo_pca_lambda <- trans_res$lambda_used[1]
        phylo_pca_lambda_source <- "shared_whitening_lambda"
    } else {
        phylo_pca_lambda <- estimate_pagel_lam_mle(
            log_prop_geomean,
            C
        )

        phylo_pca_lambda_source <- "separate_global_MLE"

        message(
            "pcoa_3 uses a shared global lambda because ",
            "the requested whitening mode is feature-specific. ",
            "pcoa_3.5 retains the requested whitening mode."
        )
    }
} else if (phylo_pca_lambda_spec == "global") {
    phylo_pca_lambda <- estimate_pagel_lam_mle(
        log_prop_geomean,
        C
    )

    phylo_pca_lambda_source <- "explicit_global_MLE"
} else {
    phylo_pca_lambda <- suppressWarnings(
        as.numeric(phylo_pca_lambda_spec)
    )

    if (length(phylo_pca_lambda) != 1 ||
        !is.finite(phylo_pca_lambda) ||
        phylo_pca_lambda < 0 ||
        phylo_pca_lambda > 1) {
        stop(
            "--phylo_pca_lambda must be auto, global, ",
            "or a number in [0,1]."
        )
    }

    phylo_pca_lambda_source <- "fixed"
}

C_phyloPCA <- make_C_pagel_lam(
    C, phylo_pca_lambda
)

cat(
    "Revell phyloPCA shared pagel_lam:",
    round(phylo_pca_lambda, 6),
    "\n"
)

# ============================================================
# Lambda output: original columns retained
# ============================================================

if (pagel_lam_mode_used == "hierarchical") {
    pagel_lam_tbl <- data.frame(
        feature = colnames(P),
        pagel_lam_posterior_mean = trans_res$pagel_lam,
        pagel_lam_map = trans_res$pagel_lam_map,
        beta_alpha_mle = trans_res$pagel_lam_hyper_a,
        beta_beta_mle = trans_res$pagel_lam_hyper_b,
        hierarchical_converged =
            trans_res$hierarchical_converged
    )
} else {
    pagel_lam_tbl <- data.frame(
        feature = colnames(P),
        pagel_lam_mle = trans_res$pagel_lam
    )
}

if (!is.null(sim_pagel_lam_res)) {
    pagel_lam_tbl$pagel_lam_sim <- round(
        sim_pagel_lam_res$values, 3
    )

    pagel_lam_tbl$pagel_lam_sim_source <-
        sim_pagel_lam_res$source

    pagel_lam_tbl$pagel_lam_sim_spec <-
        sim_pagel_lam_res$spec

    pagel_lam_tbl$pagel_lam_sim_alpha <- round(
        sim_pagel_lam_res$alpha, 3
    )

    pagel_lam_tbl$pagel_lam_sim_beta <- round(
        sim_pagel_lam_res$beta, 3
    )
}

pagel_lam_tbl$pagel_lam_mode <- pagel_lam_mode_used
pagel_lam_tbl$pagel_lam_mode_requested <- pagel_lam_mode

# Append, rather than replace, original columns.
pagel_lam_tbl$phyloPCA_pagel_lam <- phylo_pca_lambda
pagel_lam_tbl$phyloPCA_pagel_lam_source <-
    phylo_pca_lambda_source

if (!is.null(trans_res$pagel_lam_model_selection)) {
    write.table(
        trans_res$pagel_lam_model_selection,
        file = file.path(
            outdir,
            "pagel_lam_model_selection.tbl"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

write.table(
    pagel_lam_tbl,
    file = file.path(outdir, "pagel_lam_estimates.tbl"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# Original matrix outputs and rounding
# ============================================================

rounded_to <- 3

write_matrix_original(
    prop,
    file.path(outdir, "prop.tbl"),
    rounded_to
)

write_matrix_original(
    log_prop,
    file.path(outdir, "log_prop.tbl"),
    rounded_to
)

write_matrix_original(
    log_prop_geomean,
    file.path(outdir, "log_prop_geomean.tbl"),
    rounded_to
)

write_matrix_original(
    P,
    file.path(outdir, "P.tbl"),
    rounded_to
)

write_matrix_original(
    P_back,
    file.path(outdir, "prop2.tbl"),
    rounded_to
)

if (is_sim) {
    write_matrix_original(
        Sigma,
        file.path(outdir, "Sigma.tbl"),
        rounded_to
    )

    write_matrix_original(
        Rho,
        file.path(outdir, "Rho.tbl"),
        rounded_to
    )
}

# ============================================================
# Group information
# ============================================================

grp_list <- NULL

if (!is.null(grp_info)) {
    if (is.null(feature)) {
        stop("--feature is required when --grp is supplied.")
    }

    if (!all(rownames(prop) %in% rownames(grp_info))) {
        stop("Group metadata is missing retained species.")
    }

    grp_info <- grp_info[
        rownames(prop),
        ,
        drop = FALSE
    ]

    grp_list <- make_grp_list(
        grp_info,
        feature
    )
} else if (is_sim) {
    grp_list <- list(
        group1 = list(
            labels = trait_group_names,
            col = "orange"
        ),
        group2 = list(
            labels = setdiff(
                rownames(prop),
                trait_group_names
            ),
            col = "blue"
        )
    )
}

grp_list_by_phylo <- get_phylo_groups(tree)

# ============================================================
# Calculate all ordinations
# ============================================================

# One common set of feature scales is used for CLR PCA methods.
# This preserves direct comparability of their trait coordinates.
trait_scales <- rep(1, ncol(log_prop_geomean))
names(trait_scales) <- colnames(log_prop_geomean)

if (is_standardize) {
    trait_scales <- apply(
        log_prop_geomean, 2, sd
    )

    trait_scales[
        !is.finite(trait_scales) |
        trait_scales <= 1e-12
    ] <- 1
}

X_analysis <- sweep(
    log_prop_geomean,
    2,
    trait_scales,
    "/"
)

Z_analysis <- sweep(
    P_centered,
    2,
    trait_scales,
    "/"
)

# Preserve original --standardize behavior for pcoa_1/pcoa_4,
# including automatic fallback to Euclidean if scaling is negative.
pcoa_1 <- calculate_pcoa(
    prop,
    method = "bray",
    scaled = is_standardize,
    grp_list = grp_list
)

pcoa_2 <- ordinary_pca(
    X_analysis,
    center = TRUE,
    label = "CLR, standard",
    variance_type = "Observed variance"
)

pcoas <- list(
    pcoa_1 = pcoa_1,
    pcoa_2 = pcoa_2
)

if (!is_inter) {
    pcoa_3 <- revell_phylo_pca(
        X_analysis,
        C_phyloPCA
    )

    pcoa_3.5 <- ordinary_pca(
        Z_analysis,
        center = FALSE,
        label = "CLR, phylo whitened",
        variance_type = "Whitened sum of squares"
    )

    pcoa_3.6 <- ordinary_pca(
        Z_analysis,
        center = TRUE,
        label = "CLR, phylo whitened and centered",
        variance_type = "Centered whitened variance"
    )

    pcoa_4 <- calculate_pcoa(
        P_back,
        method = "bray",
        scaled = is_standardize,
        grp_list = grp_list
    )

    same_covariance <- (
        trans_res$shared &&
        abs(
            trans_res$lambda_used[1] -
            phylo_pca_lambda
        ) < 1e-10
    )

    if (same_covariance) {
        # Align signs and tied-eigenspace bases.
        # With the same C, Revell eigenvectors are also the
        # right-singular-vector PCA axes of Z_analysis.
        pcoa_3.5$rotation <- pcoa_3$rotation
        pcoa_3.5$eig <- pcoa_3$eig

        pcoa_3.5$points <- (
            Z_analysis %*% pcoa_3$rotation
        )

        dimnames(pcoa_3.5$points) <-
            dimnames(pcoa_3$points)

        score_error <- max(abs(
            pcoa_3.5$points -
            trans_res$W_shared %*% pcoa_3$points
        ))

        cat(
            "Shared-C check: max |whitened scores - W * phyloPCA scores| = ",
            signif(score_error, 6),
            "\n",
            sep = ""
        )
    }

    pcoas <- c(
        pcoas,
        list(
            pcoa_3 = pcoa_3,
            "pcoa_3.5" = pcoa_3.5,
            "pcoa_3.6" = pcoa_3.6,
            pcoa_4 = pcoa_4
        )
    )

    # Four additional flat output files.
    write_matrix_original(
        pcoa_3$points,
        file.path(outdir, "phyloPCA_scores.tbl"),
        rounded_to
    )

    write_matrix_original(
        pcoa_3.5$points,
        file.path(outdir, "whitening_scores.tbl"),
        rounded_to
    )

    write_matrix_original(
        pcoa_3$rotation,
        file.path(outdir, "phyloPCA_eigenvectors.tbl"),
        rounded_to
    )

    write_matrix_original(
        pcoa_3$loadings,
        file.path(outdir, "phyloPCA_loadings.tbl"),
        rounded_to
    )
}

# ============================================================
# Original PDF filename and dimensions
# ============================================================

pdf(
    file.path(outdir, "pcoa.pdf"),
    width = 14,
    height = if (length(pcoas) == 6) 24 else 18
)

plot_graphs(
    pcoas,
    tree,
    grp_list,
    outlier_k
)

plot_graphs(
    pcoas,
    tree,
    grp_list_by_phylo,
    outlier_k
)

dev.off()

# ============================================================
# Original group-list and PERMANOVA files
# ============================================================

write_group_list(
    grp_list_by_phylo,
    outdir
)

write_group_list(
    grp_list,
    outdir,
    "grp_list_by_trait.tbl"
)

adonis_dir <- file.path(outdir, "adonis")

for (filename in c(
    "by_phylo_all_axes.tbl",
    "by_trait_all_axes.tbl",
    "by_phylo_pc1_pc2.tbl",
    "by_trait_all_pc1_pc2.tbl"
)) {
    unlink(file.path(adonis_dir, filename))
}

if (permutations > 0) {
    message(
        "Note: PERMANOVA uses unrestricted permutations, as in ",
        "the original output. These p-values are not ",
        "phylogenetically calibrated; whitened rows also mix ",
        "species. Use --permutations 0 for descriptive R2 only."
    )
}

for (name in names(pcoas)) {
    write_adonis_results_for_groups(
        pcoa_res = pcoas[[name]],
        outdir = outdir,
        pcoa_name = name,
        grp_list_phylo = grp_list_by_phylo,
        grp_list_trait = grp_list,
        permutations = permutations
    )
}

# ============================================================
# Original comparison files
# ============================================================

compare_outdir <- file.path(outdir, "compare")

dir.create(
    compare_outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

explained_file <- file.path(
    compare_outdir, "explained.tbl"
)

unlink(explained_file)

comparison_header <- paste(
    "pcoa_name",
    "fdr_value",
    "DBI",
    sep = "\t"
)

comparison_files <- list()
comparison_axes <- c(1L, 2L, 3L)
comparison_labels <- c(1L, 2L, 3L)
for (i in seq_along(comparison_axes)) {
    pc <- comparison_axes[i]
    label <- comparison_labels[i]
    suffix <- paste0("-pc", label, ".tbl")
    trait_file <- file.path(
        compare_outdir, paste0("determined_by_trait", suffix)
    )
    phylo_file <- file.path(
        compare_outdir, paste0("determined_by_phylo", suffix)
    )
    writeLines(comparison_header, trait_file)
    writeLines(comparison_header, phylo_file)
    comparison_files[[paste0("trait", label)]] <- trait_file
    comparison_files[[paste0("phylo", label)]] <- phylo_file
}

# Preserve the original wide, space-separated explained.tbl:
#
# pcoa_1 0.123 0.234 ...
# pcoa_2 0.123 0.234 ...
# pcoa_3 0.123 0.234 ...
# pcoa_3.5 0.123 0.234 ...
# pcoa_3.6 0.123 0.234 ...
# pcoa_4 0.123 0.234 ...

n_output_axes <- min(
    nrow(log_prop_geomean),
    ncol(log_prop_geomean)
)

for (name in names(pcoas)) {
    pcoa <- pcoas[[name]]

    normalized <- normalize_eigenvalues(pcoa$eig)

    # PCA has at most min(n,p) singular values.
    # Pad only numerically absent trailing dimensions with zeros.
    if (length(normalized) < n_output_axes) {
        normalized <- c(
            normalized,
            rep(0, n_output_axes - length(normalized))
        )
    }

    vals <- round(
        normalized[seq_len(n_output_axes)],
        rounded_to
    )

    write(
        c(name, vals),
        file = explained_file,
        ncolumns = length(vals) + 1,
        append = TRUE,
        sep = " "
    )

    for (i in seq_along(comparison_axes)) {
        pc <- comparison_axes[i]
        label <- comparison_labels[i]
        check_clustering(
            pcoa_res = pcoa,
            pcoa_name = name,
            grp_list = grp_list,
            outfile = comparison_files[[paste0("trait", label)]],
            pc = pc
        )
        check_clustering(
            pcoa_res = pcoa,
            pcoa_name = name,
            grp_list = grp_list_by_phylo,
            outfile = comparison_files[[paste0("phylo", label)]],
            pc = pc
        )
    }
}

# Keep legacy names pointed at the PC2 results.
for (kind in c("trait", "phylo")) {
    legacy <- file.path(compare_outdir, paste0("determined_by_", kind, ".tbl"))
    target <- paste0("determined_by_", kind, "-pc2.tbl")
    if (file.exists(legacy) || nzchar(Sys.readlink(legacy))) unlink(legacy)
    if (!file.symlink(target, legacy)) {
        stop("Could not create comparison symlink: ", legacy)
    }
}

# ============================================================
# Simulation covariance comparisons
# ============================================================

if (is_sim) {
    n_features <- ncol(log_prop_geomean)
    # R is the simulated log-trait covariance before within-species CLR.
    G <- diag(n_features) -
        matrix(1 / n_features, n_features, n_features)
    clr_covariance <- G %*% Sigma %*% G

    reference_variance <- list(
        R = covariance_variance_explained(Sigma),
        GRG = covariance_variance_explained(clr_covariance)
    )

    for (reference_name in names(reference_variance)) {
        variance <- reference_variance[[reference_name]]
        vals <- round(
            variance,
            rounded_to
        )
        write(
            c(reference_name, vals),
            file = explained_file,
            ncolumns = length(vals) + 1,
            append = TRUE,
            sep = " "
        )
    }

    calculate_correl_with_covariance(
        reference_variance$R,
        pcoas,
        file.path(
            compare_outdir,
            "compared_to_R_matrix.tbl"
        )
    )

    calculate_correl_with_covariance(
        reference_variance$GRG,
        pcoas,
        file.path(
            compare_outdir,
            "compared_to_GRG_matrix.tbl"
        )
    )
}

# ============================================================
# Console output, as in the original simulation workflow
# ============================================================

if (is_sim) {
    files <- list.files(
        compare_outdir,
        full.names = TRUE
    )

    for (filename in files) {
        cat(filename, "\n")
        cat(readLines(filename), sep = "\n")
        cat("\n")
    }
}
