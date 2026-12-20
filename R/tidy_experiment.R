# Reduced from tidybulk 1.19.2, 2026-12-18. See inst/NOTICE.
.need <- function(pkg) {
    if (!requireNamespace(pkg, quietly = TRUE))
        stop("Install or repair the required package: ", pkg, call. = FALSE)
}

# EMP passes both injected symbols and injected character strings.
.columns <- function(q, meta) {
    x <- rlang::quo_get_expr(q)
    if (is.null(x)) return(character())
    if (is.symbol(x)) x <- as.character(x)
    if (rlang::is_call(x, "c"))
        x <- vapply(as.list(x)[-1L], rlang::as_name, character(1))
    if (!is.character(x) || any(!x %in% names(meta)))
        stop("Expected column names from colData")
    if (anyNA(meta[x])) stop("Missing values in colData")
    x
}

tidybulk_mode <- function(.data) {
    m <- as.matrix(SummarizedExperiment::assay(.data, 1L))
    ids <- rownames(m)
    samples <- colnames(m)
    if (is.null(ids) || is.null(samples) || anyDuplicated(ids) ||
        anyDuplicated(samples) || anyNA(ids) || anyNA(samples))
        stop("Unique feature and sample names are required")
    meta <- as.data.frame(SummarizedExperiment::colData(.data))
    info <- as.data.frame(SummarizedExperiment::rowData(.data))
    if (is.null(info[["feature"]])) info[["feature"]] <- ids
    if (any(names(meta) %in% c(".feature", ".sample", "counts", "feature")))
        stop("Reserved name in colData")
    out <- tibble::tibble(.feature = rep(ids, times = ncol(m)),
                          .sample = rep(samples, each = nrow(m)),
                          counts = as.vector(m))
    for (k in names(meta)) out[[k]] <- rep(meta[[k]], each = nrow(m))
    for (k in setdiff(names(info), names(out)))
        out[[k]] <- rep(info[[k]], times = ncol(m))
    out
}

.keep_abundant <- function(.data, factor_of_interest = NULL, design = NULL,
                          minimum_counts = 10, minimum_proportion = 0.7) {
    .need("edgeR")
    if (minimum_counts < 0 || minimum_proportion < 0 || minimum_proportion > 1)
        stop("Invalid minimum count or proportion")
    meta <- as.data.frame(SummarizedExperiment::colData(.data))
    keys <- .columns(rlang::enquo(factor_of_interest), meta)
    if (any(vapply(meta[keys], is.numeric, logical(1))))
        stop("Use categorical grouping variables")
    group <- if (length(keys)) interaction(meta[keys], drop = TRUE)
    m <- as.matrix(SummarizedExperiment::assay(.data, 1L))
    keep <- edgeR::filterByExpr(m, group = group, design = design,
        min.count = minimum_counts, min.prop = minimum_proportion,
        lib.size = colSums(m, na.rm = TRUE))
    SummarizedExperiment::rowData(.data)$.abundant <- unname(keep)
    .data[keep, , drop = FALSE]
}

#' @importFrom stats model.matrix reformulate
#' @noRd
.adjust_abundance <- function(.data, .factor_unwanted, .factor_of_interest,
                             method = "combat_seq", ...) {
    meta <- droplevels(as.data.frame(SummarizedExperiment::colData(.data)))
    batch <- .columns(rlang::enquo(.factor_unwanted), meta)
    keys <- .columns(rlang::enquo(.factor_of_interest), meta)
    if (!length(batch) || !length(keys) || length(intersect(batch, keys)))
        stop("Provide distinct batch and interest columns")
    design <- model.matrix(reformulate(keys), meta)
    m <- as.matrix(SummarizedExperiment::assay(.data, 1L))
    method <- tolower(method)
    if (method == "limma_remove_batch_effect") {
        .need("edgeR")
        .need("limma")
        cov <- model.matrix(reformulate(batch, intercept = FALSE), meta)
        # Reproduce the uncentred covariate convention of limma 3.62.2.
        # Keep all indicators in order: lmFit determines which are aliased.
        log_cpm <- edgeR::cpm(m, log = TRUE)
        fit <- limma::lmFit(log_cpm, cbind(design, cov), ...)
        beta <- fit$coefficients[, ncol(design) + seq_len(ncol(cov)), drop = FALSE]
        beta[is.na(beta)] <- 0
        m <- log_cpm - beta %*% t(cov)
        m <- pmax(expm1(m), 0)
    } else if (method %in% c("combat", "combat_seq")) {
        .need("sva")
        if (method == "combat") m <- log1p(m) + stats::rnorm(length(m), sd = 1e-6)
        for (key in batch) {
            m <- if (method == "combat")
                sva::ComBat(m, batch = meta[[key]], mod = design,
                            prior.plots = FALSE, ...)
            else sva::ComBat_seq(m, batch = meta[[key]], covar_mod = design,
                                 full_mod = TRUE, ...)
        }
        if (method == "combat") m <- pmax(expm1(m), 0)
    } else stop("Unsupported adjustment method: ", method)
    dimnames(m) <- dimnames(.data)
    SummarizedExperiment::assay(.data, "counts_adjusted") <- m
    .data
}

# Reduced from tidybulk 1.19.2, 2026-12-18. See inst/NOTICE.
# Only the two-group, one-contrast path used by EMP is exposed.
.differential_abundance <- function(.data, .formula, contrasts = NULL,
    method = "edgeR_quasi_likelihood", test_above_log2_fold_change = NULL,
    scaling_method = "TMM", omit_contrast_in_colnames = FALSE,
    prefix = "", action = "get", ...) {
    if (action != "get") stop("Only action = 'get' is supported")
    method <- match.arg(tolower(method), c("edger_quasi_likelihood",
        "edger_likelihood_ratio", "edger_robust_likelihood_ratio",
        "limma_voom", "limma_voom_sample_weights", "deseq2"))
    lfc <- test_above_log2_fold_change
    if (!is.null(lfc) && (!is.finite(lfc) || lfc < 0)) stop("Invalid threshold")
    if (!is.null(contrasts) && length(contrasts) != 1L)
        stop("Exactly one contrast is supported")
    vars <- all.vars(.formula)
    if (!length(vars) || !all(vars %in% names(.data))) stop("Invalid design")
    sample <- unique(.data$.sample)
    id <- unique(.data$.feature)
    i <- match(.data$.feature, id)
    j <- match(.data$.sample, sample)
    pos <- i + (j - 1) * length(id)
    if (!length(pos) || length(pos) != length(id) * length(sample) ||
        anyDuplicated(pos)) stop("Expected a complete feature by sample table")
    m <- matrix(NA_real_, length(id), length(sample), dimnames = list(id, sample))
    m[pos] <- .data$counts
    if (any(!is.finite(m)) || any(m < 0)) stop("Invalid counts")
    meta <- droplevels(as.data.frame(.data[match(sample, .data$.sample), vars, drop = FALSE]))
    rownames(meta) <- sample
    if (anyNA(meta)) stop("Missing design values")
    key <- vars[length(vars)]
    if (is.character(meta[[key]])) meta[[key]] <- factor(meta[[key]])
    if (length(unique(meta[[key]])) != 2L) stop("Expected two groups")
    label <- NULL
    if (method == "deseq2") {
        .need("DESeq2")
        # Upstream tidybulk 1.19.2 uses as.integer(), not rounding.
        # Convert only this local copy and guard against NA from overflow.
        if (any(trunc(m) > .Machine$integer.max))
            stop("DESeq2 counts exceed the R integer range")
        if (any(m != trunc(m)))
            warning("Truncating fractional values for tidybulk compatibility. ",
                    "DESeq2 requires count data. Check the input scale.", call. = FALSE)
        storage.mode(m) <- "integer"
        d <- DESeq2::DESeqDataSetFromMatrix(m, meta, design = .formula)
        d <- DESeq2::DESeq(d, ...)
        cmp <- if (is.null(contrasts)) {
            if (is.factor(meta[[key]])) c(key, rev(levels(meta[[key]])))
        } else {
            if (!is.list(contrasts) || length(contrasts[[1]]) != 3L)
                stop("Expected list(c(group, numerator, denominator))")
            x <- contrasts[[1]]
            label <- paste(x[1], paste(x[2], x[3], sep = "-"))
            x
        }
        if (is.null(lfc)) lfc <- 0
        tab <- as.data.frame(DESeq2::results(d, contrast = cmp, lfcThreshold = lfc))
    } else {
        .need("edgeR")
        .need("limma")
        if (length(list(...))) stop("Additional arguments are for DESeq2 only")
        design <- model.matrix(.formula, meta)
        # The last variable is EMP's target. Do not test a batch coefficient.
        cmp <- NULL
        if (!is.null(contrasts)) {
            label <- contrasts
            cmp <- limma::makeContrasts(contrasts = contrasts, levels = design)
        } else if (attr(stats::terms(.formula), "intercept") == 0L) {
            stop("Supply group_level for a design without an intercept")
        }
        coef <- ncol(design)
        y <- edgeR::DGEList(counts = m)
        if (scaling_method != "none")
            y <- edgeR::calcNormFactors(y, method = scaling_method)
        if (startsWith(method, "limma")) {
            v <- if (method == "limma_voom") limma::voom(y, design, plot = FALSE)
                 else limma::voomWithQualityWeights(y, design, plot = FALSE)
            fit <- limma::lmFit(v, design)
            fit <- if (is.null(cmp)) limma::contrasts.fit(fit, coefficients = coef)
                   else limma::contrasts.fit(fit, contrasts = cmp)
            tab <- if (is.null(lfc)) limma::topTable(limma::eBayes(fit), n = Inf)
                   else limma::topTreat(limma::treat(fit, lfc = lfc), n = Inf)
        } else {
            ql <- method == "edger_quasi_likelihood"
            y <- if (method == "edger_robust_likelihood_ratio")
                edgeR::estimateGLMRobustDisp(y, design)
            else edgeR::estimateDisp(y, design)
            fit <- if (ql) edgeR::glmQLFit(y, design) else edgeR::glmFit(y, design)
            result <- if (!is.null(lfc))
                edgeR::glmTreat(fit, coef = coef, contrast = cmp, lfc = lfc)
            else if (ql) edgeR::glmQLFTest(fit, coef = coef, contrast = cmp)
            else edgeR::glmLRT(fit, coef = coef, contrast = cmp)
            tab <- edgeR::topTags(result, n = Inf)$table
        }
    }
    suffix <- if (!is.null(label) && !omit_contrast_in_colnames)
        paste0("___", label) else ""
    names(tab) <- paste0(prefix, names(tab), suffix)
    index <- match(id, rownames(tab))
    if (anyNA(index)) stop("Backend did not return all feature IDs")
    features <- .data[["feature"]][match(id, .data$.feature)]
    out <- tibble::tibble(.feature = id, feature = features)
    tibble::as_tibble(cbind(out, tab[index, , drop = FALSE]))
}
