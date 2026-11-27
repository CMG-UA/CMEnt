options("CMEnt.verbose" = 0)

loadExampleInputDataChr5And11()

test_that("Circos interaction legend labels keep sequences and JASPAR matches on separate lines", {
    label <- CMEnt:::.formatCircosInteractionLegendLabel(
        score = 0.91,
        size = 2,
        sequence = "CCGG",
        jaspar_names = "KLF7,ELF1,SP1,CEBPB",
        jaspar_corr = "0.95,0.9,0.88,0.84"
    )
    lines <- strsplit(label, "\n", fixed = TRUE)[[1]]

    expect_length(lines, 2L)
    expect_equal(lines[1], "[score=0.91] [n=2] CCGG")
    expect_equal(lines[2], "JASPAR matches: KLF7 (0.95) | ELF1 (0.9) | SP1 (0.88) | ...")
})

test_that("hg19 cytobands fall back to circlize bundled data when UCSC is unavailable", {
    local_mocked_bindings(
        .readBiocFileCacheRDS = function(...) NULL,
        .downloadFirstAvailable = function(...) stop("UCSC unavailable"),
        .package = "CMEnt"
    )

    cytoband <- CMEnt:::.getCytobandData("hg19")

    expect_s3_class(cytoband, "data.frame")
    expect_equal(colnames(cytoband), paste0("V", 1:5))
    expect_true(all(c("chr5", "chr11") %in% cytoband$V1))
})

test_that("plotDMRsCircos creates a circos plot", {

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))

    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }

    dmrs_subset <- dmrs[seq_len(min(5, length(dmrs))), drop = FALSE]
    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            min_similarity = 0.8
        )
    )
})

test_that("plotDMRsCircos works with interactions", {
    skip_if_not_integration_tests()

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))

    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }

    dmrs_subset <- dmrs[as.character(dmrs@seqnames) %in% c("chr5", "chr11"), , drop = FALSE]

    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            min_similarity = 0.8
        )
    )
})

test_that("plotDMRsCircos handles BetaHandler input", {

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))

    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }
    
    dmrs_subset <- dmrs[seq_len(min(3, length(dmrs)))]

    beta_handler <- getBetaHandler(beta, array = array_type, genome = "hg19")

    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta_handler,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group"
        )
    )
})

test_that("plotDMRsCircos handles data frame DMRs input", {

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))
    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }

    dmrs_subset <- dmrs[seq_len(min(3, length(dmrs)))]
    dmrs_df <- .convertToDataFrame(dmrs_subset)

    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs_df,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group"
        )
    )
})

test_that("plotDMRsCircos omits beta track when beta is not provided", {
    skip_if_not_installed("mockery")
    library(mockery)

    dmrs <- GenomicRanges::GRanges(
        seqnames = "chr1",
        ranges = IRanges::IRanges(start = 100L, width = 80L),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$delta_beta <- 0.3
    S4Vectors::mcols(dmrs)$sites <- "cg1,cg2"
    S4Vectors::mcols(dmrs)$seeds <- "cg1,cg2"
    S4Vectors::mcols(dmrs)$pwm <- list(matrix(0.25, nrow = 4, ncol = 10))

    stub(plotDMRsCircos, ".prepareCircosLinkData", function(...) NULL)
    stub(
        plotDMRsCircos,
        ".getCytobandData",
        function(genome) {
            data.frame(
                V1 = "chr1",
                V2 = 1L,
                V3 = 1e6L,
                V4 = "p",
                V5 = "gneg"
            )
        }
    )

    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs,
            beta = NULL,
            pheno = NULL,
            genome = "hg19",
            query_components_with_jaspar = FALSE
        )
    )
})

test_that("plotDMRsCircos validates inputs", {

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))

    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }

    dmrs_subset <- dmrs[seq_len(min(3, length(dmrs)))]

    expect_error(
        plotDMRsCircos(
            dmrs = dmrs_subset,
            beta = "nonexistent_file.txt",
            pheno = pheno,
            genome = "hg19"
        ),
        "does not exist"
    )

    bad_pheno <- pheno
    colnames(bad_pheno) <- c("col1", "col2", "col3")

    expect_error(
        plotDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = bad_pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group"
        ),
        "not found in pheno"
    )
})

test_that("plotDMRsCircos supports chromosome and region filters", {

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))
    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }

    dmrs_subset <- dmrs[seq_len(min(12, length(dmrs)))]
    target_chr <- as.character(GenomicRanges::seqnames(dmrs_subset)[1])
    target_start <- GenomicRanges::start(dmrs_subset)[1]
    target_end <- GenomicRanges::end(dmrs_subset)[1]
    target_region <- sprintf("%s:%d-%d", target_chr, target_start, target_end)

    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            chromosomes = target_chr,
            region = target_region,
            max_components = 5
        )
    )

    expect_error(
        plotDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            region = "chr5-100-200"
        ),
        "chr:start-end"
    )
})

test_that(".filterDMRsByScopeForCircos preserves GRanges when some regions are empty", {
    dmrs <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr2"),
        ranges = IRanges::IRanges(start = c(100L, 1000L), width = c(80L, 80L))
    )

    scoped <- CMEnt:::.filterDMRsByScopeForCircos(
        dmrs,
        region_df = data.frame(
            chr = c("chr3", "chr1"),
            start = c(1L, 90L),
            end = c(100L, 200L),
            stringsAsFactors = FALSE
        )
    )

    expect_s4_class(scoped, "GRanges")
    expect_length(scoped, 1L)
    expect_equal(as.character(GenomicRanges::seqnames(scoped)), "chr1:90-200")
    expect_equal(GenomicRanges::start(scoped), 100L)
    expect_equal(GenomicRanges::end(scoped), 179L)
})

test_that("plotDMRsCircos extracts motifs only for scoped DMRs", {
    skip_if_not_installed("mockery")
    library(mockery)

    dmrs <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr2"),
        ranges = IRanges::IRanges(start = c(100L, 1000L), width = c(80L, 80L)),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$delta_beta <- c(0.3, -0.2)
    S4Vectors::mcols(dmrs)$sites <- c("cg1,cg2", "cg3,cg4")
    S4Vectors::mcols(dmrs)$seeds <- c("cg1,cg2", "cg3,cg4")

    beta <- matrix(
        c(0.4, 0.5, 0.6, 0.7),
        ncol = 1,
        dimnames = list(c("cg1", "cg2", "cg3", "cg4"), "S1")
    )
    sorted_locs <- data.frame(
        chr = c("chr1", "chr1", "chr2", "chr2"),
        start = c(100L, 140L, 1000L, 1040L),
        end = c(100L, 140L, 1000L, 1040L),
        row.names = c("cg1", "cg2", "cg3", "cg4")
    )
    beta_handler <- getBetaHandler(beta = beta, sorted_locs = sorted_locs)
    pheno <- data.frame(Sample_Group = "case", row.names = "S1")

    extracted <- new.env(parent = emptyenv())
    extracted$n <- NA_integer_
    stub(
        plotDMRsCircos,
        "extractDMRMotifs",
        function(dmrs, ...) {
            extracted$n <- length(dmrs)
            S4Vectors::mcols(dmrs)$pwm <- replicate(
                length(dmrs),
                matrix(0.25, nrow = 4, ncol = 10),
                simplify = FALSE
            )
            dmrs
        }
    )
    stub(plotDMRsCircos, ".prepareCircosLinkData", function(...) NULL)
    stub(
        plotDMRsCircos,
        ".getCytobandData",
        function(genome) {
            data.frame(
                V1 = c("chr1", "chr2"),
                V2 = c(1L, 1L),
                V3 = c(1e6L, 1e6L),
                V4 = c("p", "p"),
                V5 = c("gneg", "gneg")
            )
        }
    )

    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs,
            beta = beta_handler,
            pheno = pheno,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            region = "chr1:50-250"
        )
    )
    expect_equal(extracted$n, 1L)
})

test_that("plotDMRsCircos skips non-drawable gneg-only ideograms without warning", {
    skip_if_not_installed("mockery")
    library(mockery)

    dmrs <- GenomicRanges::GRanges(
        seqnames = "chr1",
        ranges = IRanges::IRanges(start = 100L, width = 80L),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$delta_beta <- 0.3
    S4Vectors::mcols(dmrs)$sites <- "cg1,cg2"
    S4Vectors::mcols(dmrs)$seeds <- "cg1,cg2"

    beta <- matrix(
        c(0.4, 0.5),
        ncol = 1,
        dimnames = list(c("cg1", "cg2"), "S1")
    )
    sorted_locs <- data.frame(
        chr = c("chr1", "chr1"),
        start = c(100L, 140L),
        end = c(100L, 140L),
        row.names = c("cg1", "cg2")
    )
    beta_handler <- getBetaHandler(beta = beta, sorted_locs = sorted_locs)
    pheno <- data.frame(Sample_Group = "case", row.names = "S1")

    stub(
        plotDMRsCircos,
        "extractDMRMotifs",
        function(dmrs, ...) {
            S4Vectors::mcols(dmrs)$pwm <- list(matrix(0.25, nrow = 4, ncol = 10))
            dmrs
        }
    )
    stub(plotDMRsCircos, ".prepareCircosLinkData", function(...) NULL)
    stub(
        plotDMRsCircos,
        ".getCytobandData",
        function(genome) {
            data.frame(
                V1 = "chr1",
                V2 = 1L,
                V3 = 1e6L,
                V4 = "p",
                V5 = "gneg"
            )
        }
    )
    heatmap_bed <- NULL
    draw_heatmap <- circlize::circos.genomicHeatmap
    stub(
        plotDMRsCircos,
        "circlize::circos.genomicHeatmap",
        function(bed, ...) {
            heatmap_bed <<- bed
            draw_heatmap(bed = bed, ...)
        }
    )

    expect_no_warning(
        plotDMRsCircos(
            dmrs = dmrs,
            beta = beta_handler,
            pheno = pheno,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            region = "chr1:50-250"
        )
    )
    expect_identical(colnames(heatmap_bed), c("chr", "start", "end", "S1"))
    expect_equal(as.character(heatmap_bed$chr), rep("chr1:50-250", 2L))
    expect_equal(heatmap_bed$start, c(100, 140))
    expect_equal(heatmap_bed$end, c(100, 140))
    expect_equal(heatmap_bed$S1, c(0.4, 0.5))
})

test_that("plotDMRsCircos reuses precomputed interactions without extracting motifs again", {
    skip_if_not_installed("mockery")
    library(mockery)

    dmrs <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr1"),
        ranges = IRanges::IRanges(start = c(100L, 1000L), width = c(80L, 80L)),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$delta_beta <- c(0.3, -0.2)
    S4Vectors::mcols(dmrs)$sites <- c("cg1,cg2", "cg3,cg4")
    S4Vectors::mcols(dmrs)$seeds <- c("cg1,cg2", "cg3,cg4")

    beta <- matrix(
        c(0.4, 0.5, 0.6, 0.7),
        ncol = 1,
        dimnames = list(c("cg1", "cg2", "cg3", "cg4"), "S1")
    )
    sorted_locs <- data.frame(
        chr = c("chr1", "chr1", "chr1", "chr1"),
        start = c(100L, 140L, 1000L, 1040L),
        end = c(100L, 140L, 1000L, 1040L),
        row.names = c("cg1", "cg2", "cg3", "cg4")
    )
    beta_handler <- getBetaHandler(beta = beta, sorted_locs = sorted_locs)
    pheno <- data.frame(Sample_Group = "case", row.names = "S1")

    extracted <- new.env(parent = emptyenv())
    extracted$motifs <- FALSE
    stub(
        plotDMRsCircos,
        "extractDMRMotifs",
        function(...) {
            extracted$motifs <- TRUE
            stop("extractDMRMotifs should not run when precomputed interactions are supplied")
        }
    )
    stub(
        plotDMRsCircos,
        ".getCytobandData",
        function(genome) {
            data.frame(
                V1 = "chr1",
                V2 = 1L,
                V3 = 2e6L,
                V4 = "p",
                V5 = "gneg"
            )
        }
    )

    components <- data.frame(
        component_id = 1L,
        size = 2L,
        indices = "1,2",
        stringsAsFactors = FALSE
    )
    interactions <- data.frame(
        index1 = 1L,
        chr1 = "chr1",
        start1 = 100L,
        end1 = 180L,
        index2 = 2L,
        chr2 = "chr1",
        start2 = 1000L,
        end2 = 1080L,
        sim = 0.95,
        component_id = 1L,
        stringsAsFactors = FALSE
    )

    expect_no_error(
        plotDMRsCircos(
            dmrs = dmrs,
            beta = beta_handler,
            pheno = pheno,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            components = components,
            interactions = interactions,
            query_components_with_jaspar = FALSE
        )
    )
    expect_false(extracted$motifs)
})

test_that("regional Circos plots retain and clip precomputed interaction anchors", {
    dmrs <- GenomicRanges::GRanges(
        seqnames = c("chr3", "chr2", "chr1"),
        ranges = IRanges::IRanges(start = c(100L, 5000L, 1000L), width = 500L),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$score <- c(0.9, 0.4, 0.7)
    S4Vectors::mcols(dmrs)$delta_beta <- c(0.3, -0.2, 0.4)
    interactions <- data.frame(
        index1 = 3L, chr1 = "chr1", start1 = 1000L, end1 = 1499L,
        index2 = 2L, chr2 = "chr2", start2 = 5000L, end2 = 5499L,
        sim = 0.95, component_id = 1L
    )
    components <- data.frame(component_id = 1L, size = 2L)
    drawn <- list()
    local_mocked_bindings(
        .getCytobandData = function(...) data.frame(
            V1 = c("chr1", "chr2", "chr3"), V2 = 1L, V3 = 1e6L,
            V4 = "p", V5 = "gneg"
        ),
        extractDMRMotifs = function(...) stop("Precomputed motifs must be reused"),
        .package = "CMEnt"
    )
    local_mocked_bindings(
        circos.link = function(...) drawn[[length(drawn) + 1L]] <<- list(...),
        .package = "circlize"
    )
    output_file <- tempfile(fileext = ".pdf")
    on.exit(unlink(output_file), add = TRUE)
    plotDMRsCircos(dmrs,
        region = c("chr1:1200-1400", "chr2:5100-5300"),
        interactions = interactions, components = components,
        query_components_with_jaspar = FALSE, degenerate_resolution = 1,
        output_file = output_file)

    expect_length(drawn, 1L)
    if (length(drawn) == 1L) {
        expect_identical(drawn[[1]]$sector.index1, "chr1:1200-1400")
        expect_identical(drawn[[1]]$sector.index2, "chr2:5100-5300")
        expect_equal(drawn[[1]]$point1, c(1200, 1400))
        expect_equal(drawn[[1]]$point2, c(5100, 5300))
        expect_equal(drawn[[1]]$directional, 1)
    }
})

test_that(".selectCircosRegions respects region caps and block priority", {
    dmrs <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr1", "chr1", "chr2", "chr2", "chr3"),
        ranges = IRanges::IRanges(
            start = c(100, 300, 9000000, 100, 500, 100),
            width = c(50, 50, 50, 60, 60, 40)
        ),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$score <- c(1, 2, 6, 3, 4, 5)
    S4Vectors::mcols(dmrs)$delta_beta <- c(0.4, 0.3, 0.1, 0.35, 0.34, 0.2)
    S4Vectors::mcols(dmrs)$block_id <- c("chr1_b1", "chr1_b1", "chr1_b2", "chr2_b1", "chr2_b1", NA)

    selected <- CMEnt:::.selectCircosRegions(
        dmrs = dmrs,
        method = "blocks",
        n_regions = 3,
        region_flank_bp = 100,
        max_regions_per_chr = 1,
        min_inter_region_bp = 1000
    )

    expect_s3_class(selected, "data.frame")
    expect_lte(nrow(selected), 3)
    expect_true(all(table(selected$chr) <= 1))
    expect_equal(selected$chr[1], "chr1")
})

test_that(".selectCircosRegions supports component and hybrid candidate selection", {
    dmrs <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr1", "chr2", "chr2", "chr3"),
        ranges = IRanges::IRanges(
            start = c(100, 400, 150, 600, 200),
            width = c(50, 50, 60, 60, 40)
        ),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$score <- c(1, 2, 4, 5, 3)
    S4Vectors::mcols(dmrs)$delta_beta <- c(0.45, 0.41, 0.3, 0.28, 0.34)
    S4Vectors::mcols(dmrs)$block_id <- c("chr1_b1", "chr1_b1", NA, NA, "chr3_b1")

    components <- data.frame(
        component_id = c(1, 2),
        size = c(3, 2),
        jaspar_names = c("TFAP2A", NA),
        stringsAsFactors = FALSE
    )
    components$indices <- list(c(1, 3, 5), c(2, 4))

    selected_components <- CMEnt:::.selectCircosRegions(
        dmrs = dmrs,
        method = "components",
        n_regions = 3,
        region_flank_bp = 100,
        max_regions_per_chr = 2,
        min_inter_region_bp = 1000,
        components = components
    )
    selected_hybrid <- CMEnt:::.selectCircosRegions(
        dmrs = dmrs,
        method = "hybrid",
        n_regions = 3,
        region_flank_bp = 100,
        max_regions_per_chr = 2,
        min_inter_region_bp = 1000,
        components = components
    )

    expect_s3_class(selected_components, "data.frame")
    expect_true(nrow(selected_components) >= 1)
    expect_true(all(c("chr", "start", "end") %in% colnames(selected_components)))
    expect_s3_class(selected_hybrid, "data.frame")
    expect_true(nrow(selected_hybrid) >= 1)
    expect_true(any(selected_hybrid$chr %in% c("chr1", "chr3")))
})

test_that(".selectCircosRegions accepts serialized component index strings", {
    dmrs <- GenomicRanges::GRanges(
        seqnames = c("chr1", "chr1", "chr2"),
        ranges = IRanges::IRanges(
            start = c(100, 400, 150),
            width = c(50, 50, 60)
        ),
        seqinfo = GenomeInfoDb::Seqinfo(genome = "hg19")
    )
    S4Vectors::mcols(dmrs)$score <- c(1, 2, 3)
    S4Vectors::mcols(dmrs)$delta_beta <- c(0.45, 0.41, 0.3)

    components <- data.frame(
        component_id = 1L,
        size = 3L,
        indices = "1,3",
        stringsAsFactors = FALSE
    )

    selected <- CMEnt:::.selectCircosRegions(
        dmrs = dmrs,
        method = "components",
        n_regions = 2,
        region_flank_bp = 100,
        max_regions_per_chr = 2,
        min_inter_region_bp = 1000,
        components = components
    )

    expect_s3_class(selected, "data.frame")
    expect_true(nrow(selected) >= 1)
    expect_true(any(selected$chr %in% c("chr1", "chr2")))
})

test_that("plotAutoDMRsCircos returns selected regions invisibly", {

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))
    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }

    dmrs_subset <- dmrs[seq_len(min(12, length(dmrs)))]
    selected <- NULL
    selected <- plotAutoDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            method = "quick",
            n_regions = 2,
            max_regions_per_chr = 1,
            query_components_with_jaspar = FALSE
        )

    expect_s3_class(selected, "data.frame")
    expect_true(all(c("chr", "start", "end") %in% colnames(selected)))
    expect_lte(nrow(selected), 2)
})

test_that("plotAutoDMRsCircos forwards plot arguments through dots", {

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))
    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }

    expect_false("max_dmrs_per_chr" %in% names(formals(plotAutoDMRsCircos)))

    dmrs_subset <- dmrs[seq_len(min(12, length(dmrs)))]
    selected <- plotAutoDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            sample_group_col = "Sample_Group",
            method = "quick",
            n_regions = 1,
            max_regions_per_chr = 1,
            query_components_with_jaspar = FALSE,
            max_dmrs_per_chr = 1,
            max_sites_per_dmr = 1,
            max_num_samples_per_group = 2
        )
    expect_s3_class(selected, "data.frame")
    expect_error(
        plotAutoDMRsCircos(
            dmrs = dmrs_subset,
            beta = beta,
            pheno = pheno,
            region = data.frame(chr = "chr5", start = 1L, end = 10L)
        ),
        "manages `region` directly",
        fixed = TRUE
    )
})

test_that("plotAutoDMRsCircos supports components and hybrid selection", {
    skip_if_not_integration_tests()

    dmrs <- readRDS(system.file("extdata/example_outputChr5And11.rds", package = "CMEnt"))
    if (is.null(dmrs) || length(dmrs) == 0) {
        skip("No DMRs available for testing")
    }
    dmrs_subset <- dmrs[as.character(GenomicRanges::seqnames(dmrs)) %in% c("chr5", "chr11"), ]

    interaction_state <- suppressWarnings(computeDMRsInteraction(
        dmrs = dmrs_subset,
        genome = "hg19",
        array = array_type,
        min_similarity = 0.8,
        query_components_with_jaspar = FALSE
    ))
    if (is.null(interaction_state$components) || nrow(interaction_state$components) == 0) {
        skip("No interaction components available for testing")
    }

    selected_components <- NULL
    selected_hybrid <- NULL
    expect_no_error(
        selected_components <- plotAutoDMRsCircos(
            dmrs = interaction_state$dmrs,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            components = interaction_state$components,
            interactions = interaction_state$interactions,
            sample_group_col = "Sample_Group",
            method = "components",
            n_regions = 2,
            max_regions_per_chr = 1,
            query_components_with_jaspar = FALSE
        )
    )
    expect_no_error(
        selected_hybrid <- plotAutoDMRsCircos(
            dmrs = interaction_state$dmrs,
            beta = beta,
            pheno = pheno,
            array = array_type,
            genome = "hg19",
            components = interaction_state$components,
            interactions = interaction_state$interactions,
            sample_group_col = "Sample_Group",
            method = "hybrid",
            n_regions = 2,
            max_regions_per_chr = 1,
            query_components_with_jaspar = FALSE
        )
    )

    expect_s3_class(selected_components, "data.frame")
    expect_s3_class(selected_hybrid, "data.frame")
    expect_true(all(c("chr", "start", "end") %in% colnames(selected_components)))
    expect_true(all(c("chr", "start", "end") %in% colnames(selected_hybrid)))
})
