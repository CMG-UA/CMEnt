.makeMotifInteractionFixture <- function() {
    pwm_a <- matrix(rep(c(1, 0, 0, 0), 12), nrow = 4, dimnames = list(Biostrings::DNA_BASES, NULL))
    pwm_c <- matrix(rep(c(0, 1, 0, 0), 12), nrow = 4, dimnames = list(Biostrings::DNA_BASES, NULL))
    dmrs <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(start = seq(100L, 500L, 100L), width = 50L),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg38")
    )
    S4Vectors::mcols(dmrs)$pwm <- list(pwm_a, pwm_a, pwm_c, pwm_c, matrix(0.25, 4, 12))
    dmrs
}

test_that("blockwise motif links match dense similarities with missing and nonfinite PWMs", {
    dmrs <- .makeMotifInteractionFixture()[c(1:5, 5, 5)]
    S4Vectors::mcols(dmrs)$pwm[6:7] <- list(NULL, matrix(NA_real_, 4, 12))
    dense <- CMEnt:::.extractMotifsSimilarity(dmrs)

    for (threshold in c(-0.5, 0, 0.8, 1, 1.1)) {
        pairs <- which(!is.na(dense) & dense >= threshold & upper.tri(dense), arr.ind = TRUE)
        actual <- CMEnt:::.extractMotifLinks(dmrs, threshold)
        expect_identical(actual$index1, as.integer(pairs[, 1L]))
        expect_identical(actual$index2, as.integer(pairs[, 2L]))
        expect_equal(actual$sim, as.numeric(dense[pairs]), tolerance = 1e-14)
    }
})

test_that("motif links retain threshold matches across comparison block boundaries", {
    set.seed(154)
    dmrs <- .makeMotifInteractionFixture()[rep(5L, 1027L)]
    pwms <- replicate(length(dmrs), {
        x <- matrix(runif(48L), 4, 12)
        sweep(x, 2, colSums(x), "/")
    }, simplify = FALSE)
    pwms[[1027L]] <- pwms[[1L]]
    S4Vectors::mcols(dmrs)$pwm <- pwms
    dense <- CMEnt:::.extractMotifsSimilarity(dmrs)
    for (threshold in c(0.8, 1)) {
        pairs <- which(dense >= threshold & upper.tri(dense), arr.ind = TRUE)
        actual <- CMEnt:::.extractMotifLinks(dmrs, threshold)

        expect_identical(actual$index1, as.integer(pairs[, 1L]))
        expect_identical(actual$index2, as.integer(pairs[, 2L]))
        expect_equal(actual$sim, as.numeric(dense[pairs]), tolerance = 1e-14)
        if (threshold == 0.8) {
            expect_true(any(actual$index1 == 1L & actual$index2 == 1027L))
        }
    }
})

test_that("motif interactions preserve score direction, ties and isolated components", {
    dmrs <- .makeMotifInteractionFixture()
    S4Vectors::mcols(dmrs)$score <- c(2, 2, 4, 1, 0)
    ret <- computeDMRsInteraction(
        dmrs, min_similarity = 0.8, min_component_size = 1,
        query_components_with_jaspar = FALSE
    )

    expect_identical(ret$interactions$index1, c(2L, 1L, 3L))
    expect_identical(ret$interactions$index2, c(1L, 2L, 4L))
    expect_equal(ret$interactions$sim, rep(1, 3))
    expect_identical(ret$interactions$component_id, c(1L, 1L, 2L))
    expect_identical(ret$components$size, c(2, 2, 1))
    expect_identical(as.character(S4Vectors::mcols(ret$dmrs)$component_ids), c("1", "1", "2", "2", "3"))

    S4Vectors::mcols(dmrs)$score[[2L]] <- NA_real_
    expect_error(
        computeDMRsInteraction(dmrs, query_components_with_jaspar = FALSE),
        "subscript contains NAs"
    )
})

test_that("sparse interactions keep original indices across 80000 DMRs without dense matrices", {
    dmrs <- GenomicRanges::GRanges(
        "chr1", IRanges::IRanges(start = seq_len(80000L), width = 1L),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg38")
    )
    pwms <- vector("list", length(dmrs))
    pwms[c(2L, 80000L)] <- rep(S4Vectors::mcols(.makeMotifInteractionFixture())$pwm[1L], 2L)
    S4Vectors::mcols(dmrs)$pwm <- pwms
    local_mocked_bindings(
        .extractMotifsSimilarity = function(...) stop("Dense similarity matrix requested"),
        .package = "CMEnt"
    )

    ret <- computeDMRsInteraction(dmrs, query_components_with_jaspar = FALSE)

    expect_identical(ret$interactions$index1, 2L)
    expect_identical(ret$interactions$index2, 80000L)
    expect_identical(rownames(ret$interactions), "row")
    expect_identical(ret$components$indices[[1L]], c(2L, 80000L))
    expect_identical(which(!is.na(S4Vectors::mcols(ret$dmrs)$component_ids)), c(2L, 80000L))
})
