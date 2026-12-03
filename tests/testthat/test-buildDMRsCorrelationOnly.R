.makeCorrelationOnlyInput <- function(n = 12L) {
    m <- rbind(
        seq(-1.5, 1.5, length.out = n),
        rep(c(-1.4, 0.4, -0.8, -1.1, 0.2, -0.5, 0.9, -0.1, 1.4, 0.7, 0.5, 1.1), length.out = n),
        seq(1.5, -1.5, length.out = n),
        seq(-1, 2, length.out = n),
        seq(-1.5, 1.5, length.out = n),
        rep(0, n),
        seq(1.5, -1.5, length.out = n),
        seq(-1, 1, length.out = n)
    )
    beta <- plogis(log(2) * m)
    dimnames(beta) <- list(paste0("cg", seq_len(nrow(beta))), paste0("S", seq_len(n)))
    locs <- data.frame(
        chr = c(rep("chr1", 4), rep("chr2", 3), "chr3"),
        start = c(100, 200, 300, 5000, 100, 200, 300, 100),
        row.names = rownames(beta)
    )
    pheno <- data.frame(
        Group = "healthy",
        age = rep(c(2, 7, 3, 9, 1, 8, 4, 12, 6, 10, 5, 11), length.out = n),
        batch = rep(c("A", "B", "C"), length.out = n),
        row.names = colnames(beta)
    )
    list(beta = beta, locs = locs, pheno = pheno,
         handler = getBetaHandler(beta, sorted_locs = locs))
}

.runCorrelationOnly <- function(input, ...) {
    buildDMRs(
        beta = input$handler, pheno = input$pheno,
        sample_group_col = "Group", correlation_only = TRUE,
        testing_mode = "parametric", max_lookup_dist = 1000,
        njobs = 1, verbose = 0, ...
    )
}

test_that("correlation-only mode exports unfiltered adjacent-pair statistics without DMR processing", {
    input <- .makeCorrelationOnlyInput()
    prefix <- tempfile()
    withr::defer(unlink(Sys.glob(paste0(prefix, ".*"))))
    local_mocked_bindings(
        .buildDMRsChromosomeTask = function(...) stop("DMR processing was called"),
        .package = "CMEnt"
    )
    result <- .runCorrelationOnly(input, output_prefix = prefix, ext_site_delta_beta = 0)
    expect_s3_class(result, "data.frame")
    expect_identical(result$site1, paste0("cg", c(1, 2, 3, 5, 6)))
    expect_identical(result$site2, paste0("cg", c(2, 3, 4, 6, 7)))
    expect_identical(result$chr, c(rep("chr1", 3), rep("chr2", 2)))
    expect_true(all(result$group == "healthy"))
    expect_false(any(c("delta_beta", "qval", "cases_beta", "controls_beta", "score") %in% names(result)))
    expect_true(all(result$n[c(1, 2, 4, 5)] == 12))
    expect_true(all(result$df[c(1, 2, 4, 5)] == 10))
    expect_true(any(!result$connected))
    expect_identical(result$reason[3], "exceeded max distance")
    expect_true(is.na(result$correlation[3]))
    expect_true(is.na(result$pval[3]))
    expect_true(all(is.na(result$correlation[4:5])))
    expect_true(all(!result$connected[4:5]))

    m <- log2(input$beta / (1 - input$beta + 1e-6) + 1e-6)
    for (i in 1:2) {
        expected <- cor.test(m[i, ], m[i + 1L, ])
        expect_equal(result$correlation[i], unname(expected$estimate))
        expect_equal(result$pval[i], expected$p.value)
    }
    saved <- read.table(gzfile(paste0(prefix, ".correlations.tsv.gz")), header = TRUE, sep = "\t")
    expect_equal(saved, result, ignore_attr = TRUE)
    meta <- readRDS(paste0(prefix, ".meta.rds"))
    expect_true(meta$correlation_only)
    expect_identical(meta$pheno, input$pheno)
    expect_equal(meta$sample_group_col, "Group")
    expect_equal(meta$testing_mode, "parametric")
    expect_false(file.exists(paste0(prefix, ".dmrs.tsv.gz")))
    expect_false(file.exists(paste0(prefix, ".seeds_beta.tsv.gz")))
})

test_that("correlation-only covariate statistics agree with regression and case-control connectivity", {
    input <- .makeCorrelationOnlyInput()
    result <- .runCorrelationOnly(input, covariates = c("age", "batch"))
    m <- log2(input$beta / (1 - input$beta + 1e-6) + 1e-6)
    data <- cbind(input$pheno, x = m[1, ], y = m[2, ])
    fit <- lm(y ~ x + age + batch, data)
    expect_equal(result$pval[1], summary(fit)$coefficients["x", "Pr(>|t|)"])
    expect_equal(result$df[1], df.residual(fit))
    expect_equal(result$correlation[1], unname(cor(residuals(lm(x ~ age + batch, data)), residuals(lm(y ~ age + batch, data)))))

    # Keep case and control samples in the input, selecting the control group
    # through the same low-level call used by case-control DMR construction.
    pheno <- rbind(input$pheno, input$pheno)
    pheno$Group <- rep(c("healthy", "affected"), each = 12)
    pheno[["__casecontrol__"]] <- rep(0:1, each = 12)
    for (entanglement in c("weak", "strong")) {
        baseline <- CMEnt:::.testConnectivityBatch(
            sites_beta = cbind(input$beta[1:4, ], input$beta[1:4, ]),
            group_inds = list(healthy = 1:12), pheno = pheno,
            covariates = c("age", "batch"), max_pval = 0.05,
            max_lookup_dist = 1000, site_starts = input$locs$start[1:4],
            testing_mode_per_group = c(healthy = "parametric"),
            empirical_strategy_per_group = c(healthy = "auto"),
            entanglement = entanglement
        )
        actual <- .runCorrelationOnly(input, covariates = c("age", "batch"), entanglement = entanglement)
        expect_equal(actual$pval[1:3], baseline$pval)
        expect_identical(actual$connected[1:3], baseline$connected)
        expect_identical(actual$reason[1:3], baseline$reason)
    }
})

test_that("correlation-only mode validates the selected group and does not require seeds or case-control roles", {
    input <- .makeCorrelationOnlyInput()
    expect_error(.runCorrelationOnly(input, seeds = c("cg1", "cg2")), "seeds must be NULL", fixed = TRUE)
    input$pheno$Group[1] <- "affected"
    expect_error(.runCorrelationOnly(input), "exactly one selected sample group", fixed = TRUE)
    selected <- .runCorrelationOnly(input, ignored_sample_groups = "affected")
    expect_true(all(selected$n[!is.na(selected$n)] == 11))
    input$pheno$Group[1] <- NA_character_
    expect_error(.runCorrelationOnly(input), "exactly one selected sample group", fixed = TRUE)
    expect_error(.runCorrelationOnly(.makeCorrelationOnlyInput(2L)), "at least three samples", fixed = TRUE)
    for (flag in list(NA, NULL, 1, "TRUE", c(TRUE, FALSE))) {
        expect_error(buildDMRs(beta = NULL, pheno = NULL, correlation_only = flag), "correlation_only must be TRUE or FALSE", fixed = TRUE)
    }
})

test_that("correlation-only empirical and automatic tests reuse existing test selection", {
    input <- .makeCorrelationOnlyInput(5L)
    for (strategy in c("montecarlo", "permutations")) {
        set.seed(42)
        baseline <- CMEnt:::.testConnectivityBatch(
            sites_beta = input$beta[1:4, ], group_inds = list(healthy = 1:5),
            pheno = input$pheno, max_pval = 0.05,
            max_lookup_dist = 1000, site_starts = input$locs$start[1:4],
            testing_mode_per_group = c(healthy = "empirical"),
            empirical_strategy_per_group = c(healthy = strategy),
            ntries = 120, entanglement = "weak"
        )
        set.seed(42)
        actual <- buildDMRs(
            input$handler, pheno = input$pheno, sample_group_col = "Group",
            correlation_only = TRUE, testing_mode = "empirical",
            empirical_strategy = strategy, ntries = 120,
            max_lookup_dist = 1000, njobs = 1, verbose = 0
        )
        expect_equal(actual$pval[1:3], baseline$pval)
        expect_identical(actual$connected[1:3], baseline$connected)
        expect_true(all(actual$testing_mode == "empirical"))
        expect_true(all(actual$empirical_strategy == strategy))
    }
    auto <- buildDMRs(
        input$handler, pheno = input$pheno, sample_group_col = "Group",
        correlation_only = TRUE, max_lookup_dist = 1000, njobs = 1, verbose = 0
    )
    expect_true(all(auto$testing_mode %in% c("parametric", "empirical")))
    expect_false(any(auto$testing_mode == "auto"))
})

test_that("correlation-only mode keeps chromosome and chunk parallelism", {
    skip_on_os("windows")
    input <- .makeCorrelationOnlyInput()
    baseline <- .runCorrelationOnly(input)
    withr::local_options(list(CMEnt.chr_njobs = 3L, CMEnt.biocparallel_backend = "multicore"))
    parallel <- buildDMRs(
        input$handler, pheno = input$pheno, sample_group_col = "Group",
        correlation_only = TRUE, testing_mode = "parametric",
        max_lookup_dist = 1000, njobs = 3, verbose = 0
    )
    expect_equal(parallel, baseline)
    withr::local_options(list(CMEnt.chr_njobs = 1L, CMEnt.min_pairs_for_parallel = 1L))
    local_mocked_bindings(.connectivityChunkSize = function(...) 1L, .package = "CMEnt")
    chunk_parallel <- buildDMRs(
        input$handler, pheno = input$pheno, sample_group_col = "Group",
        correlation_only = TRUE, testing_mode = "parametric",
        max_lookup_dist = 1000, njobs = 2, verbose = 0
    )
    expect_equal(chunk_parallel, baseline)
})

test_that("correlation-only BSseq input preserves chromosome coordinates and sample alignment", {
    input <- .makeCorrelationOnlyInput()
    counts <- round(input$beta * 100)
    gr <- GenomicRanges::GRanges(
        input$locs$chr,
        IRanges::IRanges(start = input$locs$start, width = 1)
    )
    object <- bsseq::BSseq(
        M = counts, Cov = matrix(100, nrow(counts), ncol(counts)),
        gr = gr, sampleNames = colnames(counts)
    )
    result <- buildDMRs(
        beta = object, pheno = input$pheno[12:1, ],
        sample_group_col = "Group", correlation_only = TRUE,
        testing_mode = "parametric", max_lookup_dist = 1000,
        covariates = "age", njobs = 1, verbose = 0
    )
    site_ids <- paste0(input$locs$chr, ":", input$locs$start)
    rownames(input$locs) <- rownames(counts) <- site_ids
    input$handler <- getBetaHandler(counts / 100, sorted_locs = input$locs)
    expect_equal(result, .runCorrelationOnly(input, covariates = "age"))
    expect_identical(result$site1, site_ids[c(1, 2, 3, 5, 6)])
})

test_that("correlation-only output handles chromosome singletons and strong-mode constant sites", {
    input <- .makeCorrelationOnlyInput()
    strong <- .runCorrelationOnly(input, entanglement = "strong")
    expect_true(all(is.na(strong$correlation[4:5])))
    expect_true(all(strong$pval[4:5] == 0))
    expect_true(all(strong$connected[4:5]))
    input$handler <- input$handler$subset(row_names = c("cg1", "cg5", "cg8"))
    empty <- .runCorrelationOnly(input)
    expect_s3_class(empty, "data.frame")
    expect_equal(nrow(empty), 0L)
    expect_identical(names(empty), names(strong))
})
