.filterDMRsForCircos <- function(dmrs, max_dmrs_per_chr) {
    dmrs_split <- split(seq_along(dmrs), as.character(GenomicRanges::seqnames(dmrs)))
    filtered_dmrs_list <- lapply(dmrs_split, function(inds) {
        chr_dmrs <- dmrs[inds]
        if (length(chr_dmrs) <= max_dmrs_per_chr) {
            return(chr_dmrs)
        }
        abs_delta_beta <- abs(chr_dmrs$delta_beta)
        score <- minmaxscale(abs_delta_beta)
        ord <- order(score, decreasing = TRUE)
        selected_indices <- ord[seq_len(max_dmrs_per_chr)]
        chr_dmrs[selected_indices]
    })
    filtered_dmrs <- unlist(GenomicRanges::GRangesList(filtered_dmrs_list))
    filtered_dmrs
}

.hasNonEmptyString <- function(x) {
    x <- as.character(x)
    !is.na(x) & nzchar(trimws(x))
}

.parseCoordinateNum <- function(x) {
    x <- trimws(as.character(x))
    is_kb <- grepl("k", x, ignore.case = TRUE)
    is_mb <- grepl("m", x, ignore.case = TRUE)
    is_gb <- grepl("g", x, ignore.case = TRUE)
    x <- sub("[k|m|g]*b?p?$", "", x, ignore.case = TRUE)
    e <- try(x <- as.numeric(x), silent = TRUE)
    if (inherits(e, "try-error") || !is.finite(x) || x < 0) {
        stop("Coordinate must be a finite numeric value >= 0. Invalid coordinate: '", x, "'")
    }
    if (is_kb) {
        x <- x * 1e3
    } else if (is_mb) {
        x <- x * 1e6
    } else if (is_gb) {
        x <- x * 1e9
    }
    if (round(x) != x) {
        warning("Coordinate value '", x, "' is not an integer. Rounding to nearest integer.")
    }
    as.integer(round(x))
}

.parseRegionString <- function(region_str) {
    clean <- trimws(unlist(base::strsplit(region_str, ",")))
    matched <- list()
    for (i in seq_along(clean)) {
        chr <- base::strsplit(clean[i], ":", fixed = TRUE)[[1]]
        if (length(chr) != 2) {
            stop("Each region must be in the format 'chr:start-end' (e.g., 'chr7:100000-200000'). Invalid region: '", clean[i], "'")
        }
        start_end <- base::strsplit(chr[2], "-", fixed = TRUE)[[1]]
        chr <- trimws(chr[[1]])
        if (length(start_end) != 2) {
            stop("Each region must be in the format 'chr:start-end' (e.g., 'chr7:100000-200000'). Invalid region: '", clean[i], "'")
        }
        e <- try(start <- .parseCoordinateNum(start_end[1]))
        if (inherits(e, "try-error") || !is.finite(start) || start < 0) {
            stop("Start position must be a valid genomic number in the format 'chr:start-end'. Invalid start: '", start_end[1], "' in region '", clean[i], "'")
        }
        e <- try(end <- .parseCoordinateNum(start_end[2]))
        if (inherits(e, "try-error") || !is.finite(end) || end < 0) {
            stop("End position must be a valid genomic number in the format 'chr:start-end'. Invalid end: '", start_end[2], "' in region '", clean[i], "'")
        }
        matched[[i]] <- c(chr, start, end)
    }
    matched <- do.call(rbind, matched)
    data.frame(
        chr = matched[, 1],
        start = pmax(1, as.numeric(matched[, 2])),
        end = pmax(1, as.numeric(matched[, 3])),
        stringsAsFactors = FALSE
    )
}

.normalizeCircosRegion <- function(region, cytoband = NULL) {
    if (is.null(region)) {
        return(NULL)
    }

    # Normalize every supported region representation to one coordinate table,
    # then validate and intersect it with available cytoband ranges.
    region_df <- NULL
    if (inherits(region, "GRanges")) {
        if (length(region) == 0) {
            return(NULL)
        }
        region_df <- data.frame(
            chr = as.character(GenomeInfoDb::seqnames(region)),
            start = GenomicRanges::start(region),
            end = GenomicRanges::end(region),
            stringsAsFactors = FALSE
        )
    } else if (is.character(region)) {
        region_df <- .parseRegionString(region)
    } else if (is.data.frame(region)) {
        req_cols <- c("chr", "start", "end")
        if (!all(req_cols %in% colnames(region))) {
            stop("region data frame must contain columns: chr, start, end.")
        }
        region_df <- data.frame(
            chr = as.character(region$chr),
            start = as.numeric(region$start),
            end = as.numeric(region$end),
            stringsAsFactors = FALSE
        )
    } else if (is.list(region) && all(c("chr", "start", "end") %in% names(region))) {
        region_df <- data.frame(
            chr = as.character(region$chr),
            start = as.numeric(region$start),
            end = as.numeric(region$end),
            stringsAsFactors = FALSE
        )
    } else {
        stop("region must be NULL, GRanges, a 'chr:start-end' string, or a data.frame/list with chr/start/end.")
    }

    region_df <- region_df[.hasNonEmptyString(region_df$chr), , drop = FALSE]
    if (nrow(region_df) == 0) {
        return(NULL)
    }
    if (any(!is.finite(region_df$start)) || any(!is.finite(region_df$end))) {
        stop("region start/end must be finite numeric values.")
    }
    region_df$start <- floor(region_df$start)
    region_df$end <- ceiling(region_df$end)
    if (any(region_df$start < 1L) || any(region_df$end < 1L)) {
        stop("region start/end must be >= 1.")
    }
    if (any(region_df$start > region_df$end)) {
        stop("region start must be <= end.")
    }
    if (!is.null(cytoband) && nrow(cytoband) > 0) {
        cytoband_gr <- GenomicRanges::GRanges(
            seqnames = cytoband$V1,
            ranges = IRanges::IRanges(start = cytoband$V2, end = cytoband$V3)
        )
        region_gr <- GenomicRanges::GRanges(
            seqnames = region_df$chr,
            ranges = IRanges::IRanges(start = region_df$start, end = region_df$end)
        )
        region_gr <- GenomicRanges::intersect(region_gr, cytoband_gr, ignore.strand = TRUE)
        if (length(region_gr) == 0) {
            return(NULL)
        }
        region_df <- as.data.frame(region_gr)[, c("seqnames", "start", "end")]
        colnames(region_df) <- c("chr", "start", "end")
    }
    unique(region_df)
}

.filterDMRsByScopeForCircos <- function(dmrs, chromosomes = NULL, region_df = NULL) {
    ret <- dmrs
    if (!is.null(chromosomes)) {
        keep_chr <- as.character(GenomicRanges::seqnames(ret)) %in% chromosomes
        ret <- ret[keep_chr]
    }
    if (!is.null(region_df) && nrow(region_df) > 0) {
        empty_ret <- ret[0]
        ret <- lapply(seq_len(nrow(region_df)), function(i) {
            chr <- region_df$chr[i]
            reg_start <- region_df$start[i]
            reg_end <- region_df$end[i]
            chr_dmrs <- ret[as.character(GenomicRanges::seqnames(ret)) == chr]
            if (length(chr_dmrs) == 0) {
                return(NULL)
            }
            overlaps <- GenomicRanges::findOverlaps(
                chr_dmrs,
                GenomicRanges::GRanges(seqnames = chr, ranges = IRanges::IRanges(start = reg_start, end = reg_end)),
                ignore.strand = TRUE
            )
            if (length(overlaps) == 0) {
                return(NULL)
            }
            overlap <- chr_dmrs[S4Vectors::queryHits(overlaps)]
            GenomicRanges::start(overlap) <- pmax(GenomicRanges::start(overlap), reg_start)
            GenomicRanges::end(overlap) <- pmin(GenomicRanges::end(overlap), reg_end)
            overlap <- overlap[GenomicRanges::start(overlap) <= GenomicRanges::end(overlap)]
            if (length(overlap) == 0) {
                return(NULL)
            }
            new_seqlevel <- sprintf("%s:%d-%d", region_df$chr[i], region_df$start[i], region_df$end[i])
            names(new_seqlevel) <- chr
            GenomeInfoDb::renameSeqlevels(overlap, new_seqlevel)
        })
        ret <- Filter(function(x) !is.null(x) && length(x) > 0, ret)
        if (length(ret) == 0) {
            return(empty_ret)
        }
        ret <- suppressWarnings(do.call(c, ret))
    }
    ret
}

.subsetDMRsByScopeForCircos <- function(dmrs, chromosomes = NULL, region_df = NULL) {
    ret <- dmrs
    if (!is.null(chromosomes)) {
        ret <- ret[as.character(GenomicRanges::seqnames(ret)) %in% chromosomes]
    }
    if (!is.null(region_df) && nrow(region_df) > 0 && length(ret) > 0) {
        region_gr <- GenomicRanges::GRanges(
            seqnames = region_df$chr,
            ranges = IRanges::IRanges(start = region_df$start, end = region_df$end)
        )
        overlaps <- GenomicRanges::findOverlaps(ret, region_gr, ignore.strand = TRUE)
        ret <- ret[unique(S4Vectors::queryHits(overlaps))]
    }
    ret
}


.subsetCytobandForCircos <- function(cytoband, unique_chrs = NULL, region_df = NULL) {
    if (is.null(cytoband) || nrow(cytoband) == 0) {
        return(NULL)
    }
    cb <- cytoband
    if (!is.null(unique_chrs)) {
        unique_chrs <- as.character(unique_chrs)
        cb <- cb[cb$V1 %in% lapply(base::strsplit(unique_chrs, ":"), function(x) x[1]), , drop = FALSE]
    }
    if (nrow(cb) == 0) {
        return(NULL)
    }
    cb <- cb[order(match(cb$V1, unique_chrs), cb$V2, cb$V3), , drop = FALSE]

    if (!is.null(region_df) && nrow(region_df) > 0) {
        trimmed <- do.call(rbind, lapply(seq_len(nrow(region_df)), function(i) {
            chr <- region_df$chr[i]
            chr_cb <- cb[cb$V1 == chr, , drop = FALSE]
            if (nrow(chr_cb) == 0) {
                return(NULL)
            }
            reg_start <- region_df$start[i]
            reg_end <- region_df$end[i]
            overlap <- chr_cb[chr_cb$V3 >= reg_start & chr_cb$V2 <= reg_end, , drop = FALSE]
            if (nrow(overlap) == 0) {
                return(NULL)
            }
            overlap$V1 <- sprintf("%s:%d-%d", region_df$chr[i], reg_start, reg_end)
            overlap$V2 <- pmax(overlap$V2, reg_start)
            overlap$V3 <- pmin(overlap$V3, reg_end)
            overlap[overlap$V2 < overlap$V3, , drop = FALSE]
        }))
        if (is.null(trimmed) || nrow(trimmed) == 0) {
            return(NULL)
        }
        cb <- unique(trimmed)
    }

    if (nrow(cb) == 0) {
        return(NULL)
    }
    cb
}

.hasDrawableCircosCytobands <- function(cytoband) {
    if (is.null(cytoband) || nrow(cytoband) == 0 || !"V5" %in% colnames(cytoband)) {
        return(FALSE)
    }
    drawable_stains <- c(
        "gpos100", "gpos", "gpos75", "gpos66", "gpos50",
        "gpos33", "gpos25", "gvar", "acen", "stalk"
    )
    stains <- trimws(tolower(as.character(cytoband$V5)))
    any(!is.na(stains) & nzchar(stains) & stains %in% drawable_stains)
}

.addCircosIdeogramIfAvailable <- function(cytoband_subset, genome, use_manual_init = FALSE) {
    if (isTRUE(use_manual_init)) {
        return(invisible(FALSE))
    }
    if (!is.null(cytoband_subset) && nrow(cytoband_subset) > 0) {
        if (.hasDrawableCircosCytobands(cytoband_subset)) {
            circlize::circos.genomicIdeogram(cytoband = cytoband_subset)
            return(invisible(TRUE))
        }
        .log_info(
            "Skipping ideogram track because the selected cytobands only contain gneg/unknown stains.",
            level = 2
        )
        return(invisible(FALSE))
    }
    circlize::circos.genomicIdeogram(species = genome)
    invisible(TRUE)
}

.scopeCircosRangesDf <- function(df,
                                 chromosomes = NULL,
                                 region_df = NULL,
                                 chr_col = "chr",
                                 start_col = "start",
                                 end_col = "end") {
    if (is.null(df)) {
        return(NULL)
    }
    ret <- if (is.data.frame(df)) df else as.data.frame(df, stringsAsFactors = FALSE)
    if (nrow(ret) == 0) {
        return(ret)
    }
    ret[[chr_col]] <- as.character(ret[[chr_col]])
    ret[[start_col]] <- as.numeric(ret[[start_col]])
    ret[[end_col]] <- as.numeric(ret[[end_col]])

    if (!is.null(chromosomes)) {
        ret <- ret[ret[[chr_col]] %in% chromosomes, , drop = FALSE]
    }
    if (nrow(ret) == 0) {
        return(ret)
    }
    if (!is.null(region_df) && nrow(region_df) > 0) {
        scoped <- lapply(seq_len(nrow(region_df)), function(i) {
            reg_chr <- region_df$chr[i]
            reg_start <- region_df$start[i]
            reg_end <- region_df$end[i]
            keep <- ret[[chr_col]] == reg_chr &
                ret[[end_col]] >= reg_start &
                ret[[start_col]] <= reg_end
            if (!any(keep)) {
                return(NULL)
            }
            chunk <- ret[keep, , drop = FALSE]
            chunk[[start_col]] <- pmax(chunk[[start_col]], reg_start)
            chunk[[end_col]] <- pmin(chunk[[end_col]], reg_end)
            chunk <- chunk[chunk[[start_col]] <= chunk[[end_col]], , drop = FALSE]
            if (nrow(chunk) == 0) {
                return(NULL)
            }
            # Give each displayed interval its own sector ID. Two windows on one
            # chromosome must remain distinct after clipping their track
            # coordinates.
            chunk[[chr_col]] <- sprintf("%s:%d-%d", reg_chr, reg_start, reg_end)
            chunk
        })
        scoped <- Filter(Negate(is.null), scoped)
        if (length(scoped) == 0) {
            return(ret[0, , drop = FALSE])
        }
        ret <- do.call(rbind, scoped)
    }

    rownames(ret) <- NULL
    ret
}

.scopeCircosLinkAnchors <- function(link_data, anchor, region_df) {
    chr_col <- paste0("chr", anchor)
    start_col <- paste0("start", anchor)
    end_col <- paste0("end", anchor)
    scoped <- lapply(seq_len(nrow(region_df)), function(i) {
        reg_chr <- region_df$chr[i]
        reg_start <- region_df$start[i]
        reg_end <- region_df$end[i]
        keep <- link_data[[chr_col]] == reg_chr &
            link_data[[end_col]] >= reg_start &
            link_data[[start_col]] <= reg_end
        if (!any(keep)) {
            return(NULL)
        }
        data.frame(
            .row_id = link_data$.row_id[keep],
            chr = sprintf("%s:%d-%d", reg_chr, reg_start, reg_end),
            start = pmax(as.numeric(link_data[[start_col]][keep]), reg_start),
            end = pmin(as.numeric(link_data[[end_col]][keep]), reg_end),
            stringsAsFactors = FALSE
        )
    })
    scoped <- Filter(Negate(is.null), scoped)
    if (length(scoped) == 0) {
        return(NULL)
    }
    do.call(rbind, scoped)
}

.scopeCircosLinkData <- function(link_data, chromosomes = NULL, region_df = NULL) {
    if (is.null(link_data)) {
        return(NULL)
    }
    ret <- link_data
    if (nrow(ret) == 0) {
        return(ret)
    }
    ret$chr1 <- as.character(ret$chr1)
    ret$chr2 <- as.character(ret$chr2)
    ret$start1 <- as.numeric(ret$start1)
    ret$end1 <- as.numeric(ret$end1)
    ret$start2 <- as.numeric(ret$start2)
    ret$end2 <- as.numeric(ret$end2)

    if (!is.null(chromosomes)) {
        keep <- ret$chr1 %in% chromosomes & ret$chr2 %in% chromosomes
        ret <- ret[keep, , drop = FALSE]
    }
    if (nrow(ret) == 0) {
        return(ret)
    }
    if (!is.null(region_df) && nrow(region_df) > 0) {
        # Scope both link endpoints independently, then join by original link
        # ID. A link is drawable only when both anchors survive the selected
        # regions.
        ret$.row_id <- seq_len(nrow(ret))
        anchor1 <- .scopeCircosLinkAnchors(ret, anchor = 1, region_df = region_df)
        anchor2 <- .scopeCircosLinkAnchors(ret, anchor = 2, region_df = region_df)
        if (is.null(anchor1) || is.null(anchor2)) {
            return(ret[0, setdiff(colnames(ret), ".row_id"), drop = FALSE])
        }
        scoped_pairs <- merge(
            anchor1,
            anchor2,
            by = ".row_id",
            all = FALSE,
            sort = FALSE,
            suffixes = c("1", "2")
        )
        if (nrow(scoped_pairs) == 0) {
            return(ret[0, setdiff(colnames(ret), ".row_id"), drop = FALSE])
        }
        ret <- ret[match(scoped_pairs$.row_id, ret$.row_id), , drop = FALSE]
        ret$chr1 <- scoped_pairs$chr1
        ret$start1 <- scoped_pairs$start1
        ret$end1 <- scoped_pairs$end1
        ret$chr2 <- scoped_pairs$chr2
        ret$start2 <- scoped_pairs$start2
        ret$end2 <- scoped_pairs$end2
        ret$.row_id <- NULL
    }

    rownames(ret) <- NULL
    ret
}

.prepareCircosPlotState <- function(dmrs,
                                    beta,
                                    pheno,
                                    genome = NULL,
                                    array = NULL,
                                    sorted_locs = NULL,
                                    components = NULL,
                                    interactions = NULL,
                                    sample_group_col = NULL,
                                    min_similarity = 0.8,
                                    motif_site_flank_size = 5,
                                    max_num_samples_per_group = 5,
                                    max_dmrs_per_chr = 10,
                                    max_sites_per_dmr = 5,
                                    min_component_size = 2,
                                    max_components = 30,
                                    query_components_with_jaspar = TRUE,
                                    verbose = NULL) {
    # Prepare expensive motif, beta and interaction data once for reuse by the
    # viewer. Display-specific clipping is handled by the renderer.
    dmrs <- .convertToGRanges(dmrs, genome)
    genome <- .resolveGRangesGenome(dmrs, "DMRs")
    if (!is.null(max_components)) {
        if (!is.numeric(max_components) || length(max_components) != 1 || is.na(max_components)) {
            stop("max_components must be NULL or a single numeric value.")
        }
        if (max_components < 1) {
            stop("max_components must be >= 1 when provided.")
        }
        max_components <- as.integer(max_components)
    }
    if (!is.logical(query_components_with_jaspar) || length(query_components_with_jaspar) != 1 || is.na(query_components_with_jaspar)) {
        stop("query_components_with_jaspar must be TRUE or FALSE.")
    }

    if (!is.null(verbose)) {
        old_setting <- options("CMEnt.verbose" = verbose)
        on.exit(options(old_setting), add = TRUE)
    }

    cytoband <- .getCytobandData(genome)
    show_beta_track <- !is.null(beta) && !is.null(pheno)
    beta_handler <- if (is.null(beta)) {
        NULL
    } else {
        getBetaHandler(
            beta = beta,
            array = array,
            genome = genome,
            sorted_locs = sorted_locs
        )
    }
    beta_locs <- if (!is.null(beta_handler)) beta_handler$getBetaLocs() else sorted_locs

    has_precomputed_interaction_state <- is.data.frame(components) &&
        nrow(components) > 0 &&
        is.data.frame(interactions) &&
        nrow(interactions) > 0
    if (!has_precomputed_interaction_state && !"pwm" %in% colnames(S4Vectors::mcols(dmrs))) {
        .log_info("DMR motifs not precomputed. Extracting motifs...", level = 2)
        dmrs <- extractDMRMotifs(
            dmrs,
            genome,
            array,
            beta_locs = beta_locs,
            motif_site_flank_size = motif_site_flank_size
        )
    } else if (has_precomputed_interaction_state) {
        .log_info("Using precomputed Circos interactions; skipping DMR motif extraction.", level = 2)
    }

    if (show_beta_track) {
        sample_group_col <- .requireSampleGroupCol(sample_group_col, ".prepareCircosPlotState()")
        if (is.character(pheno) && length(pheno) == 1 && file.exists(pheno)) {
            pheno <- read.table(pheno, header = TRUE, row.names = 1, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
        }
        if (!is.data.frame(pheno)) {
            stop("pheno must be a data frame or a valid file path to a phenotype table")
        }
        if (!(sample_group_col %in% colnames(pheno))) {
            stop(sprintf("sample_group_col '%s' not found in pheno data frame", sample_group_col))
        }
    }

    .log_step("Preparing data for Circos plot...")

    # The DMR limit applies to the beta heatmap selection. Arc and interaction
    # data are prepared from the full DMR set supplied to this stage.
    heatmap_dmrs <- NULL
    if (show_beta_track) {
        .log_step("Filtering DMRs for plotting by maximum absolute delta beta...", level = 2)
        heatmap_dmrs <- .filterDMRsForCircos(dmrs, max_dmrs_per_chr)
        .log_success("DMRs filtered for Circos plot heatmap", level = 2)
        .log_info("Total DMRs to plot on heatmap: ", length(heatmap_dmrs), level = 2)
    }

    .log_step("Preparing DMRs data...", level = 2)
    arc_data <- .prepareCircosArcData(dmrs)
    .log_success("DMR arcs data prepared", level = 2)

    heatmap_data <- list(heatmap_df = NULL, reduced_pheno = NULL)
    if (show_beta_track) {
        .log_step("Preparing heatmap data...", level = 2)
        heatmap_data <- .prepareCircosHeatmapData(
            heatmap_dmrs, beta_handler, pheno, sample_group_col,
            max_sites_per_dmr, max_num_samples_per_group
        )
        .log_success("Heatmap data prepared", level = 2)
    }
    .log_info(
        "Total heatmap entries: ",
        if (is.null(heatmap_data$heatmap_df)) 0L else nrow(heatmap_data$heatmap_df),
        level = 2
    )

    .log_step("Computing DMRs links...", level = 2)
    link_data <- .prepareCircosLinkData(
        dmrs = dmrs,
        genome = genome,
        array = array,
        beta_locs = beta_locs,
        min_similarity = min_similarity,
        motif_site_flank_size = motif_site_flank_size,
        max_components = max_components,
        min_component_size = min_component_size,
        query_components_with_jaspar = query_components_with_jaspar,
        components = components,
        interactions = interactions
    )
    .log_success("DMR links data prepared", level = 2)

    list(
        dmrs = dmrs,
        cytoband = cytoband,
        heatmap_df = heatmap_data$heatmap_df,
        reduced_pheno = heatmap_data$reduced_pheno,
        arc_data = arc_data,
        link_data = link_data,
        components = components,
        sample_group_col = sample_group_col,
        genome = genome
    )
}

.getGroupColors <- function(groups, group_colors = NULL) {
    if (is.null(group_colors)) {
        group_colors <- colorspace::qualitative_hcl(length(unique(groups)), palette = "Pastel 1")
        names(group_colors) <- unique(groups)
    } else {
        missing_groups <- setdiff(unique(groups), names(group_colors))
        if (length(missing_groups) > 0) {
            warning("The following sample groups are missing from group_colors and will be assigned default colors: ", paste(missing_groups, collapse = ", "))
            new_colors <- colorspace::qualitative_hcl(length(missing_groups), palette = "Pastel 1")
            names(new_colors) <- missing_groups
            group_colors <- c(group_colors, new_colors)
        }
    }
    group_colors[groups]
}

.plotDMRsCircosFromPreparedState <- function(prepared_state,
                                             chromosomes = NULL,
                                             region = NULL,
                                             unmatched_interaction_color = "#B3B3B3",
                                             group_colors = NULL,
                                             low_beta_color = "#2b83ba",
                                             mid_beta_color = "#f7f7f7",
                                             high_beta_color = "#d7191c",
                                             neg_delta_color = "#055709",
                                             zero_delta_color = "#f7f7f7",
                                             pos_delta_color = "#801414",
                                             legend_width_ratio = 0.50,
                                             degenerate_resolution = 1e6,
                                             output_file = NULL,
                                             verbose = NULL) {
    if (!is.list(prepared_state) || !inherits(prepared_state$dmrs, "GRanges")) {
        stop("prepared_state must contain a GRanges `dmrs` entry.")
    }
    if (!is.character(unmatched_interaction_color) || length(unmatched_interaction_color) != 1 || !nzchar(unmatched_interaction_color)) {
        stop("unmatched_interaction_color must be a single non-empty color string.")
    }
    if (!is.numeric(legend_width_ratio) || length(legend_width_ratio) != 1 || is.na(legend_width_ratio) ||
            legend_width_ratio <= 0.05 || legend_width_ratio >= 0.80) {
        stop("legend_width_ratio must be a single numeric value in (0.05, 0.80).")
    }

    # Rendering workflow: scope prepared tracks to the requested view, open the
    # device if needed, draw the circle tracks, then assemble legends.
    requested_chrs <- NULL
    if (!is.null(chromosomes)) {
        if (!is.character(chromosomes)) {
            stop("chromosomes must be a character vector when provided.")
        }
        requested_chrs <- unique(trimws(chromosomes))
        requested_chrs <- requested_chrs[nzchar(requested_chrs)]
        if (length(requested_chrs) == 0) {
            stop("chromosomes must contain at least one non-empty chromosome name.")
        }
    }

    cytoband <- prepared_state$cytoband
    if (!is.null(verbose)) {
        old_setting <- options("CMEnt.verbose" = verbose)
        on.exit(options(old_setting), add = TRUE)
    }
    # Apply the same display scope to DMRs, arcs, heatmap rows and both link
    # anchors so cached data cannot draw outside the requested view.
    region_df <- .normalizeCircosRegion(region, cytoband)
    dmrs <- .filterDMRsByScopeForCircos(
        prepared_state$dmrs,
        chromosomes = requested_chrs,
        region_df = region_df
    )
    if (length(dmrs) == 0) {
        stop("No DMRs remain after applying chromosome/region filters.")
    }

    present_chrs <- unique(as.character(GenomicRanges::seqnames(dmrs)))
    unique_chrs <- .orderChromosomesNaturally(present_chrs)
    if (!is.null(region_df)) {
        region_df <- region_df[
            sprintf("%s:%d-%d", region_df$chr, region_df$start, region_df$end) %in% unique_chrs, ,
            drop = FALSE
        ]
        if (nrow(region_df) == 0) {
            stop("No region entries overlap the selected chromosomes/DMRs.")
        }
    }

    cytoband_subset <- .subsetCytobandForCircos(cytoband, unique_chrs, region_df = region_df)
    arc_data <- .scopeCircosRangesDf(prepared_state$arc_data, requested_chrs, region_df)
    heatmap_df <- .scopeCircosRangesDf(prepared_state$heatmap_df, requested_chrs, region_df)
    reduced_pheno <- prepared_state$reduced_pheno
    if (!is.null(heatmap_df) && nrow(heatmap_df) > 1) {
        ord_heatmap <- order(match(heatmap_df$chr, unique_chrs), heatmap_df$start, heatmap_df$end)
        heatmap_df <- heatmap_df[ord_heatmap, , drop = FALSE]
    }
    link_data <- .scopeCircosLinkData(prepared_state$link_data, requested_chrs, region_df)
    if (!is.null(link_data) && nrow(link_data) > 0) {
        link_data <- .orderCircosInteractionRows(link_data)
    }

    opened_device <- FALSE
    if (!is.null(output_file)) {
        grDevices::cairo_pdf(output_file, width = 14, height = 10, fallback_resolution = 300)
        opened_device <- TRUE
    } else if (.Device == "null device") {
        grDevices::cairo_pdf(width = 14, height = 10, fallback_resolution = 300)
        opened_device <- TRUE
    }

    .log_step("Creating Circos plot...")
    if (opened_device) {
        on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
    }
    on.exit(try(circlize::circos.clear(), silent = TRUE), add = TRUE)
    on.exit(try(grid::upViewport(0), silent = TRUE), add = TRUE)
    graphics::plot.new()
    circle_width_ratio <- 1 - legend_width_ratio
    # Reserve separate viewports for the circle and legends before track
    # creation, so legend width does not depend on the number of drawn tracks.
    root_layout <- grid::viewport(layout = grid::grid.layout(
        nrow = 1, ncol = 2,
        widths = grid::unit.c(grid::unit(circle_width_ratio, "npc"), grid::unit(legend_width_ratio, "npc"))
    ))
    grid::pushViewport(root_layout)
    grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    grid::pushViewport(grid::viewport(width = grid::unit(1, "snpc"), height = grid::unit(1, "snpc")))
    graphics::par(omi = gridBase::gridOMI(), new = TRUE)
    circlize::circos.par(gap.after = c(rep(2, length(unique_chrs) - 1), 10))

    heatmap_legend <- NULL
    arc_legend <- NULL
    link_legend <- NULL
    use_manual_init <- FALSE
    if (!is.null(cytoband_subset) && nrow(cytoband_subset) > 0) {
        circlize::circos.initializeWithIdeogram(
            cytoband = cytoband_subset,
            plotType = c("labels", "axis"),
            tickLabelsStartFromZero = FALSE
        )
    } else {
        circlize::circos.initializeWithIdeogram(
            species = prepared_state$genome,
            chromosome.index = unique_chrs,
            plotType = c("labels", "axis")
        )
    }
    # Draw sample beta tracks in phenotype order with shared group colors. The
    # following arc track instead encodes DMR-level delta beta.
    if (!is.null(heatmap_df) && nrow(heatmap_df) > 0) {
        .log_step("Adding heatmap track...", level = 2)
        heatmap_numeric <- as.matrix(heatmap_df[, -seq_len(3L), drop = FALSE])
        storage.mode(heatmap_numeric) <- "numeric"
        valid_vals <- as.numeric(heatmap_numeric)
        valid_vals <- valid_vals[is.finite(valid_vals)]
        if (length(valid_vals) == 0) {
            .log_warn("Heatmap beta values are all missing/non-finite. Skipping heatmap track.")
        } else {
            q <- stats::quantile(valid_vals, probs = c(0.05, 0.95), na.rm = TRUE, names = FALSE, type = 8)
            vals_range <- range(valid_vals, na.rm = TRUE)
            if (vals_range[1] <= 0.5 && vals_range[2] >= 0.5) {
                q <- sort(c(q[1], 0.5, q[2]))
                col_fun <- circlize::colorRamp2(q, c(low_beta_color, mid_beta_color, high_beta_color))
            } else if (vals_range[2] < 0.5) {
                col_fun <- circlize::colorRamp2(q, c(low_beta_color, mid_beta_color))
            } else {
                col_fun <- circlize::colorRamp2(q, c(mid_beta_color, high_beta_color))
            }
            heatmap_height <- 0.3
            heatmap_df_plot <- data.frame(
                heatmap_df[, seq_len(3L), drop = FALSE],
                heatmap_numeric,
                check.names = FALSE,
                stringsAsFactors = FALSE
            )
            previous_track_index <- circlize::get.current.track.index()
            circlize::circos.genomicHeatmap(
                bed = heatmap_df_plot,
                col = col_fun,
                border = NA,
                side = "outside",
                border_lwd = 0,
                line_col = "#6E6E6E",
                line_lwd = 0.45,
                heatmap_height = heatmap_height
            )
            heatmap_track_index <- previous_track_index + 1
        }

        if (length(valid_vals) > 0) {
            suppressMessages(circlize::circos.track(track.index = heatmap_track_index, panel.fun = function(x, y) {
                if (circlize::CELL_META$sector.numeric.index == length(unique_chrs)) {
                    groups <- as.character(reduced_pheno[[prepared_state$sample_group_col]])
                    group_runs <- rle(groups)
                    unique_groups <- unique(group_runs$values)

                    group_colors <- .getGroupColors(unique_groups, group_colors)
                    y_limits <- circlize::CELL_META$cell.ylim
                    n_samples <- sum(group_runs$lengths)
                    if (n_samples <= 0) {
                        return(invisible(NULL))
                    }
                    row_height <- (y_limits[2] - y_limits[1]) / n_samples
                    y_cursor <- y_limits[1]
                    for (i in seq_along(group_runs$values)) {
                        group <- group_runs$values[i]
                        group_size <- group_runs$lengths[i]
                        y_next <- y_cursor + group_size * row_height
                        y_bottom <- min(y_cursor, y_next)
                        y_top <- max(y_cursor, y_next)
                        circlize::circos.rect(
                            circlize::CELL_META$cell.xlim[2] + circlize::convert_x(1, "mm"),
                            y_bottom,
                            circlize::CELL_META$cell.xlim[2] + circlize::convert_x(5, "mm"),
                            y_top,
                            col = group_colors[group],
                            border = NA
                        )
                        circlize::circos.text(
                            circlize::CELL_META$cell.xlim[2] + circlize::convert_x(3, "mm"),
                            y_bottom + (y_top - y_bottom) / 2,
                            group,
                            cex = 0.5,
                            facing = "clockwise"
                        )
                        y_cursor <- y_next
                    }
                }
            }, bg.border = NA))

            legend_at <- signif(q, 2)
            heatmap_legend <- ComplexHeatmap::Legend(
                title = "Samples beta-values",
                at = legend_at,
                col_fun = col_fun,
                title_position = "topleft",
                legend_height = grid::unit(4, "cm"),
                labels_gp = grid::gpar(fontsize = 8),
                title_gp = grid::gpar(fontsize = 10, fontface = "bold")
            )
            .log_success("Heatmap track added", level = 2)
        }
    }

    .addCircosIdeogramIfAvailable(
        cytoband_subset = cytoband_subset,
        genome = prepared_state$genome,
        use_manual_init = use_manual_init
    )

    if (!is.null(arc_data)) {
        .log_step("Adding DMR arc track...", level = 2)
        delta_beta <- as.numeric(arc_data$delta_beta)
        valid_vals <- delta_beta[is.finite(delta_beta)]
        if (length(valid_vals) == 0) {
            .log_warn("DMR delta_beta values are all missing/non-finite. Skipping arc track.")
            arc_data <- NULL
        } else {
            neg_min <- suppressWarnings(min(valid_vals[valid_vals < 0], na.rm = TRUE))
            pos_max <- suppressWarnings(max(valid_vals[valid_vals > 0], na.rm = TRUE))
            if (!is.finite(neg_min)) {
                neg_min <- -max(1e-6, abs(pos_max) * 0.05)
            }
            if (!is.finite(pos_max)) {
                pos_max <- max(1e-6, abs(neg_min) * 0.05)
            }
            if (neg_min >= 0) {
                neg_min <- -max(1e-6, abs(pos_max) * 0.05)
            }
            if (pos_max <= 0) {
                pos_max <- max(1e-6, abs(neg_min) * 0.05)
            }
            q <- c(neg_min, 0, pos_max)
            col_fun <- circlize::colorRamp2(q, c(neg_delta_color, zero_delta_color, pos_delta_color))
        }

        if (!is.null(arc_data)) {
            arc_colors <- col_fun(arc_data$delta_beta)
            arc_df <- data.frame(
                chr = arc_data$chr,
                start = arc_data$start,
                end = arc_data$end,
                delta_beta = arc_data$delta_beta,
                color = arc_colors,
                stringsAsFactors = FALSE
            )

            circlize::circos.trackPlotRegion(
                sectors = unique_chrs,
                bg.border = NA,
                bg.col = "white",
                track.height = 0.05,
                ylim = c(0, 1),
                panel.fun = function(x, y) {
                    chr <- circlize::CELL_META$sector.index
                    dmr_chr <- arc_df[arc_df$chr == chr, , drop = FALSE]
                    if (nrow(dmr_chr) > 0) {
                        for (i in seq_len(nrow(dmr_chr))) {
                            if (dmr_chr$end[i] - dmr_chr$start[i] < degenerate_resolution) {
                                circlize::circos.lines(
                                    x = c((dmr_chr$start[i] + dmr_chr$end[i]) / 2, (dmr_chr$start[i] + dmr_chr$end[i]) / 2),
                                    y = c(0, 1),
                                    col = dmr_chr$color[i],
                                    border = NA
                                )
                            } else {
                                circlize::circos.rect(
                                    xleft = dmr_chr$start[i],
                                    xright = dmr_chr$end[i],
                                    ybottom = 0,
                                    ytop = 1,
                                    col = dmr_chr$color[i],
                                    border = NA,
                                    density = NULL
                                )
                            }
                        }
                    }
                }
            )
            arc_legend <- ComplexHeatmap::Legend(
                title = "DMR delta beta",
                at = signif(q, 2),
                col_fun = col_fun,
                direction = "horizontal",
                title_position = "topleft",
                legend_width = .circosLegendWidthForChars(40L, fontsize = 8),
                grid_height = grid::unit(4, "mm"),
                labels_gp = grid::gpar(fontsize = 8),
                title_gp = grid::gpar(fontsize = 10, fontface = "bold")
            )
            .log_success("Arc track added", level = 2)
        }
    }

    # Assign interaction colors at the component level, then draw links using
    # the already scoped endpoints and collect their legend entries.
    if (!is.null(link_data) && nrow(link_data) > 0) {
        .log_step("Adding link track...", level = 2)

        link_data$has_jaspar_match <- !is.na(link_data$has_jaspar_match) & link_data$has_jaspar_match
        comp_data <- link_data[
            !duplicated(link_data$component_id),
            c("component_id", "size", "consensus_seq", "jaspar_names", "jaspar_corr", "has_jaspar_match", "component_best_score"),
            drop = FALSE
        ]

        component_colors <- setNames(
            rep(unmatched_interaction_color, nrow(comp_data)),
            as.character(comp_data$component_id)
        )
        matched_components <- comp_data[comp_data$has_jaspar_match, , drop = FALSE]
        if (nrow(matched_components) > 0) {
            score_vec <- matched_components$component_best_score
            score_vec[!is.finite(score_vec)] <- 0
            matched_components <- matched_components[
                order(-score_vec, -matched_components$size, matched_components$component_id),
                ,
                drop = FALSE
            ]
            hues <- seq(15, 375, length.out = nrow(matched_components) + 1)
            matched_cols <- grDevices::hcl(h = hues, l = 62, c = 95)[seq_len(nrow(matched_components))]
            component_colors[as.character(matched_components$component_id)] <- matched_cols
        }

        link_data$colors <- vapply(seq_len(nrow(link_data)), function(i) {
            comp_id <- as.character(link_data$component_id[i])
            if (!isTRUE(link_data$has_jaspar_match[i])) {
                return(grDevices::adjustcolor(unmatched_interaction_color, alpha.f = 0.85))
            }
            base_color <- component_colors[comp_id]
            sim_val <- link_data$sim[i]
            if (!is.finite(sim_val)) {
                sim_val <- 0
            }
            sim_val <- pmax(0, pmin(1, sim_val))
            shade_factor <- 0.45 + 0.55 * sim_val
            base_rgb <- grDevices::col2rgb(base_color) / 255
            grDevices::rgb(
                red = base_rgb[1] * shade_factor,
                green = base_rgb[2] * shade_factor,
                blue = base_rgb[3] * shade_factor,
                alpha = 0.85
            )
        }, character(1))

        link_legend_labels <- NULL
        legend_components <- comp_data[comp_data$has_jaspar_match, , drop = FALSE]
        if (nrow(legend_components) > 0) {
            score_vec <- legend_components$component_best_score
            score_vec[!is.finite(score_vec)] <- 0
            legend_components <- legend_components[order(-score_vec, legend_components$component_id), , drop = FALSE]
            link_legend_colors <- component_colors[as.character(legend_components$component_id)]
            link_legend_labels <- vapply(seq_len(nrow(legend_components)), function(i) {
                .formatCircosInteractionLegendLabel(
                    score = legend_components$component_best_score[i],
                    size = legend_components$size[i],
                    sequence = legend_components$consensus_seq[i],
                    jaspar_names = legend_components$jaspar_names[i],
                    jaspar_corr = legend_components$jaspar_corr[i]
                )
            }, character(1))
        }

        if (any(!link_data$has_jaspar_match)) {
            if (is.null(link_legend_labels)) {
                link_legend_labels <- c("DMR Interactions without JASPAR Matches")
                link_legend_colors <- unmatched_interaction_color
            } else if (any(!comp_data$has_jaspar_match)) {
                link_legend_labels <- c(link_legend_labels, "DMR Interactions without JASPAR Matches")
                link_legend_colors <- c(link_legend_colors, unmatched_interaction_color)
            }
        }
        if (!is.null(link_legend_labels)) {
            link_legend <- ComplexHeatmap::Legend(
                labels = link_legend_labels,
                legend_gp = grid::gpar(fill = link_legend_colors),
                title = "DMR Interactions",
                title_position = "topleft",
                title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
                labels_gp = grid::gpar(fontsize = 8)
            )
        }

        has_directionality <- "score" %in% colnames(S4Vectors::mcols(dmrs)) &&
            any(is.finite(suppressWarnings(as.numeric(S4Vectors::mcols(dmrs)$score))))
        directional_flag <- if (has_directionality) 1 else 0
        for (i in seq_len(nrow(link_data))) {
            point1 <- c(link_data$start1[i], link_data$end1[i])
            point2 <- c(link_data$start2[i], link_data$end2[i])
            if ((point1[2] - point1[1]) < degenerate_resolution) {
                point1 <- mean(point1)
            }
            if ((point2[2] - point2[1]) < degenerate_resolution) {
                point2 <- mean(point2)
            }

            if (has_directionality) {
                circlize::circos.link(
                    sector.index1 = link_data$chr1[i],
                    point1 = point1,
                    sector.index2 = link_data$chr2[i],
                    point2 = point2,
                    col = link_data$colors[i],
                    directional = directional_flag,
                    arr.type = "triangle",
                    arr.length = 0.3,
                    arr.width = 0.05,
                    border = NA
                )
            } else {
                circlize::circos.link(
                    sector.index1 = link_data$chr1[i],
                    point1 = point1,
                    sector.index2 = link_data$chr2[i],
                    point2 = point2,
                    col = link_data$colors[i],
                    directional = 0,
                    border = NA
                )
            }
        }
        .log_success("Link track added", level = 2)
    }

    circlize::circos.clear()
    grid::upViewport(2)
    # Pack only legends for tracks that were actually drawn, then position the
    # interaction legend within the reserved legend viewport.
    top_legends <- Filter(Negate(is.null), list(heatmap_legend, arc_legend))
    has_any_legend <- length(top_legends) > 0 || !is.null(link_legend)
    if (has_any_legend) {
        grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
        top_packed <- NULL
        if (length(top_legends) > 0) {
            top_args <- c(top_legends, list(
                direction = "vertical",
                column_gap = grid::unit(6, "mm"),
                row_gap = grid::unit(6, "mm"),
                max_height = grid::unit(0.98, "npc")
            ))
            top_packed <- do.call(ComplexHeatmap::packLegend, top_args)
        }
        lgd_list <- top_packed
        if (!is.null(link_legend)) {
            if (is.null(top_packed)) {
                lgd_list <- link_legend
            } else {
                lgd_list <- ComplexHeatmap::packLegend(
                    top_packed,
                    link_legend,
                    direction = "vertical",
                    row_gap = grid::unit(3, "mm"),
                    max_height = grid::unit(0.98, "npc")
                )
            }
        }
        ComplexHeatmap::draw(
            lgd_list,
            x = grid::unit(0, "npc"),
            y = grid::unit(0.5, "npc"),
            just = c("left", "center")
        )
        grid::upViewport()
    }
    grid::upViewport()
    .log_success("Circos plot created successfully")

    invisible(prepared_state)
}

.orderCircosInteractionRows <- function(link_data) {
    if (is.null(link_data) || nrow(link_data) == 0) {
        return(link_data)
    }
    if ("component_best_score" %in% colnames(link_data) && any(is.finite(link_data$component_best_score))) {
        score_vec <- link_data$component_best_score
        score_vec[!is.finite(score_vec)] <- 0
        ord <- order(-score_vec, -link_data$sim, link_data$component_id)
    } else {
        ord <- order(-link_data$sim, link_data$component_id)
    }
    link_data[ord, , drop = FALSE]
}

.selectCircosInteractions <- function(link_data, max_components) {
    link_data <- .orderCircosInteractionRows(link_data)
    if (is.null(link_data) || nrow(link_data) == 0) {
        return(link_data)
    }
    if (is.null(max_components) || !is.finite(max_components)) {
        return(link_data)
    }
    max_components <- as.integer(max_components)
    if (max_components < 1L) {
        return(link_data[0, , drop = FALSE])
    }
    if (nrow(link_data) <= max_components) {
        return(link_data)
    }

    matched_mask <- !is.na(link_data$has_jaspar_match) & link_data$has_jaspar_match
    matched <- .orderCircosInteractionRows(link_data[matched_mask, , drop = FALSE])
    unmatched <- .orderCircosInteractionRows(link_data[!matched_mask, , drop = FALSE])
    unique_matched <- unique(matched$component_id)
    n_matched_take <- min(length(unique_matched), max_components)
    matched_comps <- unique_matched[seq_len(n_matched_take)]

    ret <- if (n_matched_take > 0) {
        matched[matched$component_id %in% matched_comps, , drop = FALSE]
    } else {
        matched[0, , drop = FALSE]
    }
    if (length(matched_comps) < max_components && nrow(unmatched) > 0) {
        unique_unmatched <- unique(unmatched$component_id)
        n_unmatched_take <- min(length(unique_unmatched), max_components - length(matched_comps))
        unmatched_comps <- unique_unmatched[seq_len(n_unmatched_take)]
        ret <- rbind(ret, unmatched[unmatched$component_id %in% unmatched_comps, , drop = FALSE])
    }
    ret
}

.formatCircosInteractionLegendLabel <- function(score, size, sequence, jaspar_names, jaspar_corr) {
    score_prefix <- if (is.finite(score)) {
        paste0("[score=", round(score, 2), "] ")
    } else {
        ""
    }
    first_line <- paste0(score_prefix, "[n=", size, "] ", sequence)
    second_line <- "JASPAR matches: none"

    if (.hasNonEmptyString(jaspar_names)) {
        names <- trimws(base::strsplit(jaspar_names, ",", fixed = TRUE)[[1]])
        correlations <- if (.hasNonEmptyString(jaspar_corr)) {
            trimws(base::strsplit(jaspar_corr, ",", fixed = TRUE)[[1]])
        } else {
            rep("", length(names))
        }
        n_show <- min(3L, length(names))
        matches <- vapply(seq_len(n_show), function(i) {
            corr_val <- suppressWarnings(as.numeric(correlations[i]))
            corr_txt <- if (is.finite(corr_val)) paste0(" (", signif(corr_val, 3), ")") else ""
            paste0(names[i], corr_txt)
        }, character(1))
        if (length(names) > n_show) {
            matches <- c(matches, "...")
        }
        second_line <- paste0("JASPAR matches: ", paste(matches, collapse = " | "))
    }

    paste(first_line, second_line, sep = "\n")
}

.circosLegendWidthForChars <- function(n_chars, fontsize) {
    grid::convertWidth(
        grid::grobWidth(grid::textGrob(strrep("M", n_chars), gp = grid::gpar(fontsize = fontsize))),
        "mm"
    )
}

.emptyCircosCandidateFrame <- function() {
    data.frame(
        chr = character(0),
        start = numeric(0),
        end = numeric(0),
        priority = numeric(0),
        annotation_priority = numeric(0),
        size = numeric(0),
        mean_abs_delta = numeric(0),
        source = character(0),
        source_id = character(0),
        stringsAsFactors = FALSE
    )
}

.safeFiniteMean <- function(x) {
    x <- suppressWarnings(as.numeric(x))
    x <- x[is.finite(x)]
    if (length(x) == 0) {
        NA_real_
    } else {
        mean(x)
    }
}

.getCircosDMRPriority <- function(dmrs) {
    n <- length(dmrs)
    mcols_df <- S4Vectors::mcols(dmrs)
    scores <- if ("score" %in% colnames(mcols_df)) {
        suppressWarnings(as.numeric(mcols_df$score))
    } else {
        rep(NA_real_, n)
    }
    abs_delta <- if ("delta_beta" %in% colnames(mcols_df)) {
        abs(suppressWarnings(as.numeric(mcols_df$delta_beta)))
    } else {
        rep(NA_real_, n)
    }
    ord <- order(
        ifelse(is.finite(scores), -scores, 0),
        ifelse(is.finite(abs_delta), -abs_delta, 0),
        seq_len(n)
    )
    priority <- integer(n)
    priority[ord] <- seq_len(n)
    priority
}

.buildCircosBlockCandidates <- function(dmrs, region_flank_bp) {
    if (!"block_id" %in% colnames(S4Vectors::mcols(dmrs))) {
        return(.emptyCircosCandidateFrame())
    }
    block_ids <- as.character(S4Vectors::mcols(dmrs)$block_id)
    keep <- .hasNonEmptyString(block_ids)
    if (!any(keep)) {
        return(.emptyCircosCandidateFrame())
    }
    abs_delta <- if ("delta_beta" %in% colnames(S4Vectors::mcols(dmrs))) {
        abs(suppressWarnings(as.numeric(S4Vectors::mcols(dmrs)$delta_beta)))
    } else {
        rep(NA_real_, length(dmrs))
    }
    block_df <- data.frame(
        chr = as.character(GenomicRanges::seqnames(dmrs))[keep],
        start = GenomicRanges::start(dmrs)[keep],
        end = GenomicRanges::end(dmrs)[keep],
        block_id = block_ids[keep],
        priority = .getCircosDMRPriority(dmrs)[keep],
        abs_delta = abs_delta[keep],
        stringsAsFactors = FALSE
    )
    split_keys <- split(seq_len(nrow(block_df)), paste(block_df$chr, block_df$block_id, sep = "::"))
    candidates <- do.call(rbind, lapply(split_keys, function(idx) {
        d <- block_df[idx, , drop = FALSE]
        data.frame(
            chr = d$chr[1],
            start = pmax(1, floor(min(d$start) - region_flank_bp)),
            end = ceiling(max(d$end) + region_flank_bp),
            priority = min(d$priority),
            annotation_priority = 0,
            size = nrow(d),
            mean_abs_delta = .safeFiniteMean(d$abs_delta),
            source = "block",
            source_id = d$block_id[1],
            stringsAsFactors = FALSE
        )
    }))
    candidates <- candidates[order(
        candidates$priority,
        -candidates$annotation_priority,
        -candidates$size,
        -ifelse(is.finite(candidates$mean_abs_delta), candidates$mean_abs_delta, 0),
        candidates$chr,
        candidates$start
    ), , drop = FALSE]
    rownames(candidates) <- NULL
    candidates
}

.buildCircosQuickCandidates <- function(dmrs, region_flank_bp) {
    abs_delta <- if ("delta_beta" %in% colnames(S4Vectors::mcols(dmrs))) {
        abs(suppressWarnings(as.numeric(S4Vectors::mcols(dmrs)$delta_beta)))
    } else {
        rep(NA_real_, length(dmrs))
    }
    candidates <- data.frame(
        chr = as.character(GenomicRanges::seqnames(dmrs)),
        start = pmax(1, floor(GenomicRanges::start(dmrs) - region_flank_bp)),
        end = ceiling(GenomicRanges::end(dmrs) + region_flank_bp),
        priority = .getCircosDMRPriority(dmrs),
        annotation_priority = 0,
        size = 1,
        mean_abs_delta = abs_delta,
        source = "dmr",
        source_id = as.character(seq_along(dmrs)),
        stringsAsFactors = FALSE
    )
    candidates <- candidates[order(
        candidates$priority,
        -candidates$annotation_priority,
        -ifelse(is.finite(candidates$mean_abs_delta), candidates$mean_abs_delta, 0),
        candidates$chr,
        candidates$start
    ), , drop = FALSE]
    rownames(candidates) <- NULL
    candidates
}

.buildCircosComponentCandidates <- function(dmrs, components, region_flank_bp) {
    if (is.null(components) || nrow(components) == 0 || !"indices" %in% colnames(components)) {
        return(.emptyCircosCandidateFrame())
    }
    abs_delta <- if ("delta_beta" %in% colnames(S4Vectors::mcols(dmrs))) {
        abs(suppressWarnings(as.numeric(S4Vectors::mcols(dmrs)$delta_beta)))
    } else {
        rep(NA_real_, length(dmrs))
    }
    # A component can span chromosomes. Build one candidate window per
    # chromosome while carrying its component identity and ranking evidence.
    dmr_priority <- .getCircosDMRPriority(dmrs)
    candidates <- lapply(seq_len(nrow(components)), function(i) {
        idxs <- .parseDMRComponentIndices(components$indices[[i]])
        idxs <- unique(idxs[is.finite(idxs) & idxs >= 1 & idxs <= length(dmrs)])
        if (length(idxs) == 0) {
            return(NULL)
        }
        has_jaspar_match <- if ("jaspar_names" %in% colnames(components)) {
            .hasNonEmptyString(components$jaspar_names[[i]])
        } else {
            FALSE
        }
        component_size <- if ("size" %in% colnames(components)) {
            suppressWarnings(as.numeric(components$size[[i]]))
        } else {
            length(idxs)
        }
        split_idxs <- split(idxs, as.character(GenomicRanges::seqnames(dmrs)[idxs]))
        do.call(rbind, lapply(split_idxs, function(chr_idxs) {
            data.frame(
                chr = as.character(GenomicRanges::seqnames(dmrs)[chr_idxs[1]]),
                start = pmax(1, floor(min(GenomicRanges::start(dmrs)[chr_idxs]) - region_flank_bp)),
                end = ceiling(max(GenomicRanges::end(dmrs)[chr_idxs]) + region_flank_bp),
                priority = min(dmr_priority[chr_idxs]),
                annotation_priority = if (has_jaspar_match) 1 else 0,
                size = component_size,
                mean_abs_delta = .safeFiniteMean(abs_delta[chr_idxs]),
                source = "component",
                source_id = as.character(components$component_id[[i]]),
                stringsAsFactors = FALSE
            )
        }))
    })
    candidates <- do.call(rbind, candidates)
    if (is.null(candidates) || nrow(candidates) == 0) {
        return(.emptyCircosCandidateFrame())
    }
    candidates <- candidates[order(
        candidates$priority,
        -candidates$annotation_priority,
        -candidates$size,
        -ifelse(is.finite(candidates$mean_abs_delta), candidates$mean_abs_delta, 0),
        candidates$chr,
        candidates$start
    ), , drop = FALSE]
    rownames(candidates) <- NULL
    candidates
}

.interleaveCircosCandidates <- function(primary_candidates, secondary_candidates, max_pool) {
    primary_candidates <- primary_candidates[seq_len(min(nrow(primary_candidates), max_pool)), , drop = FALSE]
    secondary_candidates <- secondary_candidates[seq_len(min(nrow(secondary_candidates), max_pool)), , drop = FALSE]
    ret <- list()
    i <- 1L
    j <- 1L
    while (i <= nrow(primary_candidates) || j <= nrow(secondary_candidates)) {
        if (i <= nrow(primary_candidates)) {
            ret[[length(ret) + 1L]] <- primary_candidates[i, , drop = FALSE]
            i <- i + 1L
        }
        if (j <= nrow(secondary_candidates)) {
            ret[[length(ret) + 1L]] <- secondary_candidates[j, , drop = FALSE]
            j <- j + 1L
        }
    }
    if (length(ret) == 0) {
        return(.emptyCircosCandidateFrame())
    }
    do.call(rbind, ret)
}

.greedySelectCircosRegions <- function(candidates, n_regions, max_regions_per_chr, min_inter_region_bp) {
    if (is.null(candidates) || nrow(candidates) == 0) {
        return(data.frame(chr = character(0), start = numeric(0), end = numeric(0)))
    }
    # Consume candidates in priority order. Nearby windows merge into an
    # existing selection; new windows must fit the total and chromosome limits.
    selected <- candidates[0, , drop = FALSE]
    selected$selection_order <- numeric(0)
    for (i in seq_len(nrow(candidates))) {
        cand <- candidates[i, , drop = FALSE]
        same_chr <- selected$chr == cand$chr
        near_hits <- which(
            same_chr &
                cand$start <= (selected$end + min_inter_region_bp) &
                cand$end >= (selected$start - min_inter_region_bp)
        )
        if (length(near_hits) > 0) {
            keep_hit <- near_hits[1]
            merged_start <- min(c(selected$start[near_hits], cand$start))
            merged_end <- max(c(selected$end[near_hits], cand$end))
            merged_priority <- min(c(selected$priority[near_hits], cand$priority))
            merged_annotation_priority <- max(c(selected$annotation_priority[near_hits], cand$annotation_priority), na.rm = TRUE)
            merged_size <- sum(c(selected$size[near_hits], cand$size), na.rm = TRUE)
            merged_abs <- .safeFiniteMean(c(selected$mean_abs_delta[near_hits], cand$mean_abs_delta))
            merged_source <- paste(unique(c(selected$source[near_hits], cand$source)), collapse = ",")
            merged_source_id <- paste(unique(c(selected$source_id[near_hits], cand$source_id)), collapse = ",")
            selected$start[keep_hit] <- merged_start
            selected$end[keep_hit] <- merged_end
            selected$priority[keep_hit] <- merged_priority
            selected$annotation_priority[keep_hit] <- merged_annotation_priority
            selected$size[keep_hit] <- merged_size
            selected$mean_abs_delta[keep_hit] <- merged_abs
            selected$source[keep_hit] <- merged_source
            selected$source_id[keep_hit] <- merged_source_id
            if (length(near_hits) > 1) {
                selected <- selected[-near_hits[-1], , drop = FALSE]
            }
            next
        }
        chr_count <- sum(selected$chr == cand$chr)
        if (nrow(selected) >= n_regions) {
            next
        }
        if (!is.null(max_regions_per_chr) && is.finite(max_regions_per_chr) && chr_count >= max_regions_per_chr) {
            next
        }
        cand$selection_order <- nrow(selected) + 1L
        selected <- rbind(selected, cand)
    }
    if (nrow(selected) == 0) {
        return(data.frame(chr = character(0), start = numeric(0), end = numeric(0)))
    }
    # Re-rank the merged windows using priority and tie breakers, then return
    # only the coordinates needed by the plotting entry point.
    chr_levels <- .orderChromosomesNaturally(selected$chr)
    selected <- selected[order(
        selected$priority,
        -selected$annotation_priority,
        -selected$size,
        factor(selected$chr, levels = chr_levels),
        selected$start
    ), , drop = FALSE]
    rownames(selected) <- NULL
    selected[, c("chr", "start", "end"), drop = FALSE]
}

.selectCircosRegions <- function(
    dmrs,
    method = c("blocks", "components", "hybrid", "quick"),
    n_regions = 6L,
    region_flank_bp = 1e6,
    max_regions_per_chr = 2L,
    min_inter_region_bp = 5e6,
    components = NULL
) {
    method <- match.arg(method)
    if (!is.numeric(n_regions) || length(n_regions) != 1 || is.na(n_regions) || n_regions < 1) {
        stop("n_regions must be a single numeric value >= 1.")
    }
    if (!is.numeric(region_flank_bp) || length(region_flank_bp) != 1 || is.na(region_flank_bp) || region_flank_bp < 0) {
        stop("region_flank_bp must be a single numeric value >= 0.")
    }
    if (!is.null(max_regions_per_chr)) {
        if (!is.numeric(max_regions_per_chr) || length(max_regions_per_chr) != 1 || is.na(max_regions_per_chr) || max_regions_per_chr < 1) {
            stop("max_regions_per_chr must be NULL or a single numeric value >= 1.")
        }
        max_regions_per_chr <- as.integer(max_regions_per_chr)
    }
    if (!is.numeric(min_inter_region_bp) || length(min_inter_region_bp) != 1 || is.na(min_inter_region_bp) || min_inter_region_bp < 0) {
        stop("min_inter_region_bp must be a single numeric value >= 0.")
    }
    # Generate candidate windows from blocks, individual DMRs and components.
    # The chosen method sets priority; empty specialized sets fall back below.
    block_candidates <- .buildCircosBlockCandidates(dmrs, region_flank_bp = region_flank_bp)
    quick_candidates <- .buildCircosQuickCandidates(dmrs, region_flank_bp = region_flank_bp)
    component_candidates <- .buildCircosComponentCandidates(
        dmrs = dmrs,
        components = components,
        region_flank_bp = region_flank_bp
    )

    candidates <- switch(
        method,
        blocks = block_candidates,
        components = component_candidates,
        hybrid = .interleaveCircosCandidates(
            primary_candidates = block_candidates,
            secondary_candidates = component_candidates,
            max_pool = max(2L, as.integer(n_regions) * 2L)
        ),
        quick = quick_candidates
    )
    if (method == "blocks" && nrow(candidates) == 0) {
        .log_warn("No finite block_id values found. Falling back to quick DMR-based Circos region selection.")
        candidates <- quick_candidates
    }
    if (method == "components" && nrow(candidates) == 0) {
        .log_warn("No retained interaction components found. Falling back to quick DMR-based Circos region selection.")
        candidates <- quick_candidates
    }
    if (method == "hybrid" && nrow(candidates) == 0) {
        .log_warn("No block or component candidates found. Falling back to quick DMR-based Circos region selection.")
        candidates <- quick_candidates
    }
    selected <- .greedySelectCircosRegions(
        candidates = candidates,
        n_regions = as.integer(n_regions),
        max_regions_per_chr = max_regions_per_chr,
        min_inter_region_bp = as.numeric(min_inter_region_bp)
    )
    if (nrow(selected) == 0) {
        stop("Automatic Circos region selection did not yield any regions.")
    }
    selected$chr <- as.character(selected$chr)
    selected$start <- as.integer(round(selected$start))
    selected$end <- as.integer(round(selected$end))
    rownames(selected) <- NULL
    selected
}

.formatCircosRegionSelection <- function(region_df) {
    paste(sprintf("%s:%s-%s", region_df$chr, format(region_df$start, big.mark = ","), format(region_df$end, big.mark = ",")), collapse = ", ")
}

.computeCircosInteractionState <- function(dmrs,
                                           genome,
                                           array,
                                           sorted_locs,
                                           min_similarity,
                                           motif_site_flank_size,
                                           min_component_size,
                                           query_components_with_jaspar,
                                           components = NULL,
                                           interactions = NULL) {
    if (xor(is.null(components), is.null(interactions))) {
        stop("components and interactions must both be NULL or both be provided.")
    }
    if (!is.null(components) && !is.null(interactions)) {
        return(list(
            dmrs = dmrs,
            components = components,
            interactions = interactions
        ))
    }
    beta_locs <- NULL
    if (!is.null(sorted_locs)) {
        beta_locs <- sorted_locs
    }
    computeDMRsInteraction(
        dmrs = dmrs,
        genome = genome,
        array = array,
        min_similarity = min_similarity,
        beta_locs = beta_locs,
        motif_site_flank_size = motif_site_flank_size,
        min_component_size = min_component_size,
        query_components_with_jaspar = query_components_with_jaspar
    )
}

.remapCircosInteractionsToDMRs <- function(dmrs, interactions, components = NULL) {
    if (is.null(interactions) || nrow(interactions) == 0) {
        return(list(interactions = interactions, components = components))
    }
    dmr_keys <- paste(
        as.character(GenomicRanges::seqnames(dmrs)),
        GenomicRanges::start(dmrs),
        GenomicRanges::end(dmrs),
        sep = "::"
    )
    key1 <- paste(interactions$chr1, interactions$start1, interactions$end1, sep = "::")
    key2 <- paste(interactions$chr2, interactions$start2, interactions$end2, sep = "::")
    match1 <- match(key1, dmr_keys)
    match2 <- match(key2, dmr_keys)
    keep <- !is.na(match1) & !is.na(match2)
    interactions <- interactions[keep, , drop = FALSE]
    if (nrow(interactions) == 0) {
        if (!is.null(components) && "component_id" %in% colnames(components)) {
            components <- components[0, , drop = FALSE]
        }
        return(list(interactions = interactions, components = components))
    }
    interactions$index1 <- match1[keep]
    interactions$index2 <- match2[keep]
    if (!is.null(components) && "component_id" %in% colnames(components) && "component_id" %in% colnames(interactions)) {
        used_components <- unique(interactions$component_id[!is.na(interactions$component_id)])
        components <- components[components$component_id %in% used_components, , drop = FALSE]
    }
    list(interactions = interactions, components = components)
}

#' Plot Circos Visualization of DMRs
#'
#' @description Creates a circular genome plot using circlize showing DMRs with multiple tracks:
#' ideogram track with chromosome bands, DMR arcs colored by delta beta,
#' beta value heatmaps for each sample, and motif-based interaction links between DMRs.
#'
#' @param dmrs GRanges object or data frame. DMR results from buildDMRs.
#' @param beta BetaHandler object, character path to beta file, or beta values matrix. If not provided, beta heatmap track will be omitted.
#' @param pheno Data frame or character path to phenotype file. Sample information with
#'   rownames matching beta column names (required for beta track, if not provided beta track will not be shown).
#' @param genome Character. Required if DMRs are provided as a data frame or they lack seqinfo.
#' @param array Character. Array platform type (e.g., "EPIC", "450K"). Required if beta is provided as a file path and is indexed by array probe IDs.
#' @param sorted_locs Data frame. Genomic locations sorted by position (optional). If NULL, will be fetched based on array and genome.
#' @param components Data frame. Output from motif component detection (optional, will be computed if missing).
#' @param interactions Data frame. Output from motif interaction detection (optional, will be computed if missing).
#' @param sample_group_col Character. Required column in pheno for sample grouping when `pheno` is provided.
#' @param min_similarity Numeric. Minimum motifs PWM similarity threshold for considering DMRs are related (default: 0.8).
#' @param motif_site_flank_size Integer. Flanking region size for motif extraction in bp (default: 5).
#' @param max_num_samples_per_group Integer. Maximum number of samples to show per group in heatmap (default: 5).
#' @param max_dmrs_per_chr Integer. Maximum number of DMRs to use per chromosome (default: 10). The DMRs with highest absolute delta beta will be selected.
#' @param max_sites_per_dmr Integer. Maximum number of sites to show per DMR in scatter/heatmap (default: 5).
#' @param min_component_size Integer. Minimum motif component size to retain (default: 2).
#' @param max_components Integer. Maximum number of interactions to plot (default: 30).
#' @param chromosomes Character vector. Subset of chromosomes to display (default: NULL, show all available).
#' @param region Genomic region to display. Can be NULL, a GRanges, a string in the form `chr:start-end`,
#'   or a data.frame/list with columns `chr`, `start`, `end`.
#' @param query_components_with_jaspar Logical. Whether computed motif components should be queried against JASPAR
#'   before plotting (default: `TRUE`). Set to `FALSE` to keep link computation cheaper.
#' @param unmatched_interaction_color Character. Color used for interaction components without JASPAR matches.
#'   These links are shown but omitted from the interaction legend (default: `"#B3B3B3"`).
#' @param group_colors Named character vector of colors for sample groups labels in the beta values track (names should match unique values in `pheno[[sample_group_col]]`). If not provided, default colors will be used.
#' @param low_beta_color Character. Color for low beta values in the heatmap (default: "#2b83ba").
#' @param mid_beta_color Character. Color for mid beta values in the heatmap (default: "#f7f7f7").
#' @param high_beta_color Character. Color for high beta values in the heatmap (default: "#d7191c").
#' @param neg_delta_color Character. Color for negative delta beta values in the DMR arcs (default: "#055709").
#' @param zero_delta_color Character. Color for zero delta beta values in the DMR arcs (default: "#f7f7f7").
#' @param pos_delta_color Character. Color for positive delta beta values in the DMR arcs (default: "#801414").
#' @param legend_width_ratio Numeric. Fraction of horizontal canvas reserved for legends (default: 0.50).
#' @param degenerate_resolution Integer. Resolution in base pairs for simplifying narrow glyphs:
#'   link ribbons are drawn as lines when both anchors are below this span, and DMR arcs
#'   are drawn as lines instead of rectangles below this span (default: 1e6).
#' @param output_file Character or NULL. Optional PDF path for the plot.
#' @param verbose Numeric. Optional verbosity override.
#'
#' @return `NULL` invisibly after drawing the plot.
#'
#' @examples
#' dmrs <- readRDS(system.file(
#'     "extdata", "example_outputChr5And11.rds", package = "CMEnt"
#' ))
#' plotDMRsCircos(dmrs, query_components_with_jaspar = FALSE)
#'
#' @importFrom circlize circos.initializeWithIdeogram circos.trackPlotRegion circos.genomicHeatmap
#' @importFrom circlize circos.genomicLink circos.clear colorRamp2 circos.rect circos.link CELL_META
#' @export
plotDMRsCircos <- function(
    dmrs,
    beta = NULL,
    pheno = NULL,
    genome = NULL,
    array = NULL,
    sorted_locs = NULL,
    components = NULL,
    interactions = NULL,
    sample_group_col = NULL,
    min_similarity = 0.8,
    motif_site_flank_size = 5,
    max_num_samples_per_group = 5,
    max_dmrs_per_chr = 10,
    max_sites_per_dmr = 5,
    min_component_size = 2,
    max_components = 30,
    chromosomes = NULL,
    region = NULL,
    query_components_with_jaspar = TRUE,
    unmatched_interaction_color = "#B3B3B3",
    group_colors = NULL,
    low_beta_color = "#2b83ba",
    mid_beta_color = "#f7f7f7",
    high_beta_color = "#d7191c",
    neg_delta_color = "#055709",
    zero_delta_color = "#f0ec10",
    pos_delta_color = "#801414",
    legend_width_ratio = 0.50,
    degenerate_resolution = 1e6,
    output_file = NULL,
    verbose = NULL
) {
    # Workflow: resolve the display scope, prepare motifs and optional beta
    # tracks, prepare links, then render tracks and their matching legends.
    dmrs <- .convertToGRanges(dmrs, genome)
    genome <- .resolveGRangesGenome(dmrs, "DMRs")
    if (!is.null(max_components)) {
        if (!is.numeric(max_components) || length(max_components) != 1 || is.na(max_components)) {
            stop("max_components must be NULL or a single numeric value.")
        }
        if (max_components < 1) {
            stop("max_components must be >= 1 when provided.")
        }
        max_components <- as.integer(max_components)
    }
    if (!is.logical(query_components_with_jaspar) || length(query_components_with_jaspar) != 1 || is.na(query_components_with_jaspar)) {
        stop("query_components_with_jaspar must be TRUE or FALSE.")
    }
    if (!is.character(unmatched_interaction_color) || length(unmatched_interaction_color) != 1 || !nzchar(unmatched_interaction_color)) {
        stop("unmatched_interaction_color must be a single non-empty color string.")
    }
    if (!is.numeric(legend_width_ratio) || length(legend_width_ratio) != 1 || is.na(legend_width_ratio) ||
            legend_width_ratio <= 0.05 || legend_width_ratio >= 0.80) {
        stop("legend_width_ratio must be a single numeric value in (0.05, 0.80).")
    }

    requested_chrs <- NULL
    if (!is.null(chromosomes)) {
        if (!is.character(chromosomes)) {
            stop("chromosomes must be a character vector when provided.")
        }
        requested_chrs <- unique(trimws(chromosomes))
        requested_chrs <- requested_chrs[nzchar(requested_chrs)]
        if (length(requested_chrs) == 0) {
            stop("chromosomes must contain at least one non-empty chromosome name.")
        }
    }
    cytoband <- .getCytobandData(genome)

    if (!is.null(verbose)) {
        old_setting <- options("CMEnt.verbose" = verbose)
        on.exit(options(old_setting), add = TRUE)
    }
    verbose <- getOption("CMEnt.verbose", default = 2)
    show_beta_track <- !is.null(beta) && !is.null(pheno)
    beta_handler <- if (is.null(beta)) {
        NULL
    } else {
        getBetaHandler(
            beta = beta,
            array = array,
            genome = genome,
            sorted_locs = sorted_locs
        )
    }
    if (!is.null(beta_handler)){
        array <- beta_handler$array
    }

    beta_locs <- if (!is.null(beta_handler)) beta_handler$getBetaLocs() else sorted_locs
    region_df <- .normalizeCircosRegion(region, cytoband)
    # Subset by overlap before extracting motifs, keeping original DMR spans for
    # sequence offsets. Clip ranges to display windows only afterwards.
    dmrs_for_motif_prep <- .subsetDMRsByScopeForCircos(
        dmrs,
        chromosomes = requested_chrs,
        region_df = region_df
    )
    if (length(dmrs_for_motif_prep) == 0) {
        stop("No DMRs remain after applying chromosome/region filters.")
    }

    if (!is.null(region_df) && !is.null(beta_locs)) {
        beta_locs <- .convertToDataFrame(.filterDMRsByScopeForCircos(
            .convertToGRanges(beta_locs, genome),
            chromosomes = requested_chrs,
            region_df = region_df
        ))
        beta_locs <- beta_locs[-c(4, 5)]
    }
    has_precomputed_interaction_state <- is.data.frame(components) &&
        nrow(components) > 0 &&
        is.data.frame(interactions) &&
        nrow(interactions) > 0
    if (!has_precomputed_interaction_state && !"pwm" %in% colnames(S4Vectors::mcols(dmrs_for_motif_prep))) {
        .log_info("DMR motifs not precomputed. Extracting motifs...", level = 2)
        dmrs_for_motif_prep <- extractDMRMotifs(
            dmrs_for_motif_prep,
            genome,
            array,
            beta_locs = beta_locs,
            motif_site_flank_size = motif_site_flank_size
        )
    } else if (has_precomputed_interaction_state) {
        .log_info("Using precomputed Circos interactions; skipping DMR motif extraction.", level = 2)
    }
    dmrs <- .filterDMRsByScopeForCircos(dmrs_for_motif_prep, chromosomes = requested_chrs, region_df = region_df)
    if (length(dmrs) == 0) {
        stop("No DMRs remain after applying chromosome/region filters.")
    }
    present_chrs <- unique(as.character(GenomicRanges::seqnames(dmrs)))
    unique_chrs <- .orderChromosomesNaturally(present_chrs)

    if (!is.null(region_df)) {
        region_df <- region_df[
            sprintf("%s:%d-%d", region_df$chr, region_df$start, region_df$end) %in% unique_chrs, ,
            drop = FALSE
        ]
        if (nrow(region_df) == 0) {
            stop("No region entries overlap the selected chromosomes/DMRs.")
        }
    }

    if (show_beta_track) {
        sample_group_col <- .requireSampleGroupCol(sample_group_col, "plotDMRsCircos()")
        if (is.character(pheno) && length(pheno) == 1 && file.exists(pheno)) {
            pheno <- read.table(pheno, header = TRUE, row.names = 1, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
        }
        if (!is.data.frame(pheno)) {
            stop("pheno must be a data frame or a valid file path to a phenotype table")
        }
        if (!(sample_group_col %in% colnames(pheno))) {
            stop(sprintf("sample_group_col '%s' not found in pheno data frame", sample_group_col))
        }
    }

    .log_step("Preparing data for Circos plot...")

    # Choose heatmap DMRs separately from arcs and links: limiting displayed
    # beta rows should not redefine the full set of retained DMR ranges.
    heatmap_dmrs <- NULL
    if (show_beta_track) {
        .log_step("Filtering DMRs for plotting by maximum absolute delta beta...", level = 2)
        heatmap_dmrs <- .filterDMRsForCircos(dmrs, max_dmrs_per_chr)
        .log_success("DMRs filtered for Circos plot heatmap", level = 2)
        .log_info("Total DMRs to plot on heatmap: ", length(heatmap_dmrs), level = 2)
    }

    cytoband_subset <- .subsetCytobandForCircos(cytoband, unique_chrs, region_df = region_df)

    .log_step("Preparing DMRs data...", level = 2)
    arc_data <- .prepareCircosArcData(dmrs)
    .log_success("DMR arcs data prepared", level = 2)
    if (getOption("CMEnt.make_debug_dir", FALSE)) {
        .log_info("Saving DMR arcs data to debug/circos_arc_data.tsv", level = 1)
        dir.create("debug", showWarnings = FALSE)
        write.table(arc_data, file = "debug/circos_arc_data.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
    }

    heatmap_data <- list(heatmap_df = NULL, reduced_pheno = NULL)
    if (show_beta_track) {
        .log_step("Preparing heatmap data...", level = 2)
        heatmap_data <- .prepareCircosHeatmapData(
            heatmap_dmrs, beta_handler, pheno, sample_group_col,
            max_sites_per_dmr, max_num_samples_per_group
        )
    }

    heatmap_df <- heatmap_data$heatmap_df
    if (!is.null(region_df) && !is.null(heatmap_df)) {
        heatmap_df <- .scopeCircosRangesDf(
            heatmap_df,
            chromosomes = requested_chrs,
            region_df = region_df
        )
    }
    reduced_pheno <- heatmap_data$reduced_pheno
    if (!is.null(heatmap_df) && nrow(heatmap_df) > 1) {
        ord_heatmap <- order(match(heatmap_df$chr, unique_chrs), heatmap_df$start, heatmap_df$end)
        heatmap_df <- heatmap_df[ord_heatmap, , drop = FALSE]
    }
    if (show_beta_track) {
        .log_success("Heatmap data prepared", level = 2)
    }
    .log_info("Total heatmap entries: ", if (is.null(heatmap_df)) 0L else nrow(heatmap_df), level = 2)
    if (getOption("CMEnt.make_debug_dir", FALSE) && !is.null(heatmap_df)) {
        .log_info("Saving heatmap data to debug/circos_heatmap_data.tsv", level = 1)
        dir.create("debug", showWarnings = FALSE)
        write.table(heatmap_df, file = "debug/circos_heatmap_data.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
    }

    .log_step("Computing DMRs links...", level = 2)
    link_data <- .prepareCircosLinkData(
        dmrs = dmrs_for_motif_prep,
        genome = genome,
        array = array,
        beta_locs = beta_locs,
        min_similarity = min_similarity,
        motif_site_flank_size = motif_site_flank_size,
        max_components = max_components,
        min_component_size = min_component_size,
        query_components_with_jaspar = query_components_with_jaspar,
        components = components,
        interactions = interactions
    )
    link_data <- .scopeCircosLinkData(link_data, requested_chrs, region_df)
    .log_success("DMR links data prepared", level = 2)
    if (getOption("CMEnt.make_debug_dir", FALSE) && !is.null(link_data) && nrow(link_data) > 0) {
        .log_info("Saving DMR links data to debug/circos_link_data.tsv", level = 1)
        dir.create("debug", showWarnings = FALSE)
        write.table(link_data, file = "debug/circos_link_data.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
    }
    opened_device <- FALSE
    if (!is.null(output_file)) {
        grDevices::cairo_pdf(output_file, width = 14, height = 10, fallback_resolution = 300)
        opened_device <- TRUE
    } else if (.Device == "null device") {
        grDevices::cairo_pdf(width = 14, height = 10, fallback_resolution = 300)
        opened_device <- TRUE
    }

    .log_step("Creating Circos plot...")
    if (opened_device) {
        on.exit(try(grDevices::dev.off(), silent = TRUE), add = TRUE)
    }
    on.exit(try(circlize::circos.clear(), silent = TRUE), add = TRUE)
    on.exit(try(grid::upViewport(0), silent = TRUE), add = TRUE)
    graphics::plot.new()
    circle_width_ratio <- 1 - legend_width_ratio
    # Reserve separate viewports for the circle and legends before track
    # creation, so legend width does not depend on the number of drawn tracks.
    root_layout <- grid::viewport(layout = grid::grid.layout(
        nrow = 1, ncol = 2,
        widths = grid::unit.c(grid::unit(circle_width_ratio, "npc"), grid::unit(legend_width_ratio, "npc"))
    ))
    grid::pushViewport(root_layout)
    grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
    grid::pushViewport(grid::viewport(width = grid::unit(1, "snpc"), height = grid::unit(1, "snpc")))
    graphics::par(omi = gridBase::gridOMI(), new = TRUE)
    circlize::circos.par(gap.after = c(rep(2, length(unique_chrs) - 1), 10))

    heatmap_legend <- NULL
    arc_legend <- NULL
    link_legend <- NULL
    use_manual_init <- FALSE
    if (!is.null(cytoband_subset) && nrow(cytoband_subset) > 0) {
        circlize::circos.initializeWithIdeogram(
            cytoband = cytoband_subset,
            plotType = c("labels", "axis"),
            tickLabelsStartFromZero = FALSE
        )
    } else {
        circlize::circos.initializeWithIdeogram(
            species = genome,
            chromosome.index = unique_chrs,
            plotType = c("labels", "axis")
        )
    }
    # Draw sample beta tracks in phenotype order with shared group colors. The
    # following arc track instead encodes DMR-level delta beta.
    if (!is.null(heatmap_df) && nrow(heatmap_df) > 0) {
        .log_step("Adding heatmap track...", level = 2)
        heatmap_numeric <- as.matrix(heatmap_df[, -seq_len(3L), drop = FALSE])
        storage.mode(heatmap_numeric) <- "numeric"
        valid_vals <- as.numeric(heatmap_numeric)
        valid_vals <- valid_vals[is.finite(valid_vals)]
        if (length(valid_vals) == 0) {
            .log_warn("Heatmap beta values are all missing/non-finite. Skipping heatmap track.")
        } else {
            q <- stats::quantile(valid_vals, probs = c(0.05, 0.95), na.rm = TRUE, names = FALSE, type = 8)
            vals_range <- range(valid_vals, na.rm = TRUE)
            if (vals_range[1] <= 0.5 && vals_range[2] >= 0.5) {
                q <- sort(c(q[1], 0.5, q[2]))
                col_fun <- circlize::colorRamp2(q, c(low_beta_color, mid_beta_color, high_beta_color))
            } else if (vals_range[2] < 0.5) {
                col_fun <- circlize::colorRamp2(q, c(low_beta_color, mid_beta_color))
            } else {
                col_fun <- circlize::colorRamp2(q, c(mid_beta_color, high_beta_color))
            }
            heatmap_height <- 0.3
            heatmap_df_plot <- data.frame(
                heatmap_df[, seq_len(3L), drop = FALSE],
                heatmap_numeric,
                check.names = FALSE,
                stringsAsFactors = FALSE
            )
            previous_track_index <- circlize::get.current.track.index()
            circlize::circos.genomicHeatmap(
                bed = heatmap_df_plot,
                col = col_fun,
                border = NA,
                side = "outside",
                border_lwd = 0,
                line_col = "#6E6E6E",
                line_lwd = 0.45,
                heatmap_height = heatmap_height
            )
            heatmap_track_index <- previous_track_index + 1
        }

        if (length(valid_vals) > 0) {
            suppressMessages(circlize::circos.track(track.index = heatmap_track_index, panel.fun = function(x, y) {
                if (circlize::CELL_META$sector.numeric.index == length(unique_chrs)) {
                    groups <- as.character(reduced_pheno[[sample_group_col]])
                    group_runs <- rle(groups)
                    unique_groups <- unique(group_runs$values)
                    group_colors <- .getGroupColors(unique_groups, group_colors)
                    y_limits <- circlize::CELL_META$cell.ylim
                    n_samples <- sum(group_runs$lengths)
                    if (n_samples <= 0) {
                        return(invisible(NULL))
                    }
                    row_height <- (y_limits[2] - y_limits[1]) / n_samples
                    y_cursor <- y_limits[1]
                    for (i in seq_along(group_runs$values)) {
                        group <- group_runs$values[i]
                        group_size <- group_runs$lengths[i]
                        y_next <- y_cursor + group_size * row_height
                        y_bottom <- min(y_cursor, y_next)
                        y_top <- max(y_cursor, y_next)
                        circlize::circos.rect(
                            circlize::CELL_META$cell.xlim[2] + circlize::convert_x(1, "mm"),
                            y_bottom,
                            circlize::CELL_META$cell.xlim[2] + circlize::convert_x(5, "mm"),
                            y_top,
                            col = group_colors[group],
                            border = NA
                        )
                        circlize::circos.text(
                            circlize::CELL_META$cell.xlim[2] + circlize::convert_x(3, "mm"),
                            y_bottom + (y_top - y_bottom) / 2,
                            group,
                            cex = 0.5,
                            facing = "clockwise"
                        )
                        y_cursor <- y_next
                    }
                }
            }, bg.border = NA))

            legend_at <- signif(q, 2)
            heatmap_legend <- ComplexHeatmap::Legend(
                title = "Samples beta-values",
                at = legend_at,
                col_fun = col_fun,
                title_position = "topleft",
                legend_height = grid::unit(4, "cm"),
                labels_gp = grid::gpar(fontsize = 8),
                title_gp = grid::gpar(fontsize = 10, fontface = "bold")
            )
            .log_success("Heatmap track added", level = 2)
        }
    }

    .addCircosIdeogramIfAvailable(
        cytoband_subset = cytoband_subset,
        genome = genome,
        use_manual_init = use_manual_init
    )

    if (!is.null(arc_data)) {
        .log_step("Adding DMR arc track...", level = 2)
        delta_beta <- as.numeric(arc_data$delta_beta)
        valid_vals <- delta_beta[is.finite(delta_beta)]
        if (length(valid_vals) == 0) {
            .log_warn("DMR delta_beta values are all missing/non-finite. Skipping arc track.")
            arc_data <- NULL
        } else {
            neg_min <- suppressWarnings(min(valid_vals[valid_vals < 0], na.rm = TRUE))
            pos_max <- suppressWarnings(max(valid_vals[valid_vals > 0], na.rm = TRUE))
            if (!is.finite(neg_min)) {
                neg_min <- -max(1e-6, abs(pos_max) * 0.05)
            }
            if (!is.finite(pos_max)) {
                pos_max <- max(1e-6, abs(neg_min) * 0.05)
            }
            if (neg_min >= 0) {
                neg_min <- -max(1e-6, abs(pos_max) * 0.05)
            }
            if (pos_max <= 0) {
                pos_max <- max(1e-6, abs(neg_min) * 0.05)
            }
            q <- c(neg_min, 0, pos_max)
            col_fun <- circlize::colorRamp2(q, c(neg_delta_color, zero_delta_color, pos_delta_color))
        }

        if (!is.null(arc_data)) {
            arc_colors <- col_fun(arc_data$delta_beta)
            arc_df <- data.frame(
                chr = arc_data$chr,
                start = arc_data$start,
                end = arc_data$end,
                delta_beta = arc_data$delta_beta,
                color = arc_colors,
                stringsAsFactors = FALSE
            )

            circlize::circos.trackPlotRegion(
                sectors = unique_chrs,
                bg.border = NA,
                bg.col = "white",
                track.height = 0.05,
                ylim = c(0, 1),
                panel.fun = function(x, y) {
                    chr <- circlize::CELL_META$sector.index
                    dmr_chr <- arc_df[arc_df$chr == chr, , drop = FALSE]
                    if (nrow(dmr_chr) > 0) {
                        for (i in seq_len(nrow(dmr_chr))) {
                            if (dmr_chr$end[i] - dmr_chr$start[i] < degenerate_resolution) {
                                circlize::circos.lines(
                                    x = c((dmr_chr$start[i] + dmr_chr$end[i]) / 2, (dmr_chr$start[i] + dmr_chr$end[i]) / 2),
                                    y = c(0, 1),
                                    col = dmr_chr$color[i],
                                    border = NA
                                )
                            } else {
                                circlize::circos.rect(
                                    xleft = dmr_chr$start[i],
                                    xright = dmr_chr$end[i],
                                    ybottom = 0,
                                    ytop = 1,
                                    col = dmr_chr$color[i],
                                    border = NA,
                                    density = NULL
                                )
                            }
                        }
                    }
                }
            )
            arc_legend <- ComplexHeatmap::Legend(
                title = "DMR delta beta",
                at = signif(q, 2),
                col_fun = col_fun,
                direction = "horizontal",
                title_position = "topleft",
                legend_width = .circosLegendWidthForChars(40L, fontsize = 8),
                grid_height = grid::unit(4, "mm"),
                labels_gp = grid::gpar(fontsize = 8),
                title_gp = grid::gpar(fontsize = 10, fontface = "bold")
            )
            .log_success("Arc track added", level = 2)
        }
    }

    # Assign interaction colors at the component level, then draw links using
    # the already scoped endpoints and collect their legend entries.
    if (!is.null(link_data) && nrow(link_data) > 0) {
        .log_step("Adding link track...", level = 2)

        link_data$has_jaspar_match <- !is.na(link_data$has_jaspar_match) & link_data$has_jaspar_match
        comp_data <- link_data[
            !duplicated(link_data$component_id),
            c("component_id", "size", "consensus_seq", "jaspar_names", "jaspar_corr", "has_jaspar_match", "component_best_score"),
            drop = FALSE
        ]

        component_colors <- setNames(
            rep(unmatched_interaction_color, nrow(comp_data)),
            as.character(comp_data$component_id)
        )
        matched_components <- comp_data[comp_data$has_jaspar_match, , drop = FALSE]
        if (nrow(matched_components) > 0) {
            score_vec <- matched_components$component_best_score
            score_vec[!is.finite(score_vec)] <- 0
            matched_components <- matched_components[
                order(-score_vec, -matched_components$size, matched_components$component_id),
                ,
                drop = FALSE
            ]
            hues <- seq(15, 375, length.out = nrow(matched_components) + 1)
            matched_cols <- grDevices::hcl(h = hues, l = 62, c = 95)[seq_len(nrow(matched_components))]
            component_colors[as.character(matched_components$component_id)] <- matched_cols
        }

        link_data$colors <- vapply(seq_len(nrow(link_data)), function(i) {
            comp_id <- as.character(link_data$component_id[i])
            if (!isTRUE(link_data$has_jaspar_match[i])) {
                return(grDevices::adjustcolor(unmatched_interaction_color, alpha.f = 0.85))
            }
            base_color <- component_colors[comp_id]
            sim_val <- link_data$sim[i]
            if (!is.finite(sim_val)) {
                sim_val <- 0
            }
            sim_val <- pmax(0, pmin(1, sim_val))
            shade_factor <- 0.45 + 0.55 * sim_val
            base_rgb <- grDevices::col2rgb(base_color) / 255
            grDevices::rgb(
                red = base_rgb[1] * shade_factor,
                green = base_rgb[2] * shade_factor,
                blue = base_rgb[3] * shade_factor,
                alpha = 0.85
            )
        }, character(1))

        link_legend_labels <- NULL
        legend_components <- comp_data[comp_data$has_jaspar_match, , drop = FALSE]
        if (nrow(legend_components) > 0) {
            score_vec <- legend_components$component_best_score
            score_vec[!is.finite(score_vec)] <- 0
            legend_components <- legend_components[order(-score_vec, legend_components$component_id), , drop = FALSE]
            link_legend_colors <- component_colors[as.character(legend_components$component_id)]
            link_legend_labels <- vapply(seq_len(nrow(legend_components)), function(i) {
                .formatCircosInteractionLegendLabel(
                    score = legend_components$component_best_score[i],
                    size = legend_components$size[i],
                    sequence = legend_components$consensus_seq[i],
                    jaspar_names = legend_components$jaspar_names[i],
                    jaspar_corr = legend_components$jaspar_corr[i]
                )
            }, character(1))
        }

        if (any(!link_data$has_jaspar_match)) {
            if (is.null(link_legend_labels)) {
                link_legend_labels <- c("DMR Interactions without JASPAR Matches")
                link_legend_colors <- unmatched_interaction_color
            } else if (any(!comp_data$has_jaspar_match)) {
                link_legend_labels <- c(link_legend_labels, "DMR Interactions without JASPAR Matches")
                link_legend_colors <- c(link_legend_colors, unmatched_interaction_color)
            }
        }
        if (!is.null(link_legend_labels)) {
            link_legend <- ComplexHeatmap::Legend(
                labels = link_legend_labels,
                legend_gp = grid::gpar(fill = link_legend_colors),
                title = "DMR Interactions",
                title_position = "topleft",
                title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
                labels_gp = grid::gpar(fontsize = 8)
            )
        }

        has_directionality <- "score" %in% colnames(S4Vectors::mcols(dmrs)) &&
            any(is.finite(suppressWarnings(as.numeric(S4Vectors::mcols(dmrs)$score))))
        directional_flag <- if (has_directionality) 1 else 0
        for (i in seq_len(nrow(link_data))) {
            point1 <- c(link_data$start1[i], link_data$end1[i])
            point2 <- c(link_data$start2[i], link_data$end2[i])
            if ((point1[2] - point1[1]) < degenerate_resolution) {
                point1 <- mean(point1)
            }
            if ((point2[2] - point2[1]) < degenerate_resolution) {
                point2 <- mean(point2)
            }

            if (has_directionality) {
                circlize::circos.link(
                    sector.index1 = link_data$chr1[i],
                    point1 = point1,
                    sector.index2 = link_data$chr2[i],
                    point2 = point2,
                    col = link_data$colors[i],
                    directional = directional_flag,
                    arr.type = "triangle",
                    arr.length = 0.3,
                    arr.width = 0.05,
                    border = NA
                )
            } else {
                circlize::circos.link(
                    sector.index1 = link_data$chr1[i],
                    point1 = point1,
                    sector.index2 = link_data$chr2[i],
                    point2 = point2,
                    col = link_data$colors[i],
                    directional = 0,
                    border = NA
                )
            }
        }
        .log_success("Link track added", level = 2)
    }

    circlize::circos.clear()
    grid::upViewport(2)
    # Pack only legends for tracks that were actually drawn, then position the
    # interaction legend within the reserved legend viewport.
    top_legends <- Filter(Negate(is.null), list(heatmap_legend, arc_legend))
    has_any_legend <- length(top_legends) > 0 || !is.null(link_legend)
    if (has_any_legend) {
        grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
        top_packed <- NULL
        if (length(top_legends) > 0) {
            top_args <- c(top_legends, list(
                direction = "vertical",
                column_gap = grid::unit(6, "mm"),
                row_gap = grid::unit(6, "mm"),
                max_height = grid::unit(0.98, "npc")
            ))
            top_packed <- do.call(ComplexHeatmap::packLegend, top_args)
        }
        lgd_list <- top_packed
        if (!is.null(link_legend)) {
            if (is.null(top_packed)) {
                lgd_list <- link_legend
            } else {
                lgd_list <- ComplexHeatmap::packLegend(
                    top_packed,
                    link_legend,
                    direction = "vertical",
                    row_gap = grid::unit(3, "mm"),
                    max_height = grid::unit(0.98, "npc")
                )
            }
        }
        ComplexHeatmap::draw(
            lgd_list,
            x = grid::unit(0, "npc"),
            y = grid::unit(0.5, "npc"),
            just = c("left", "center")
        )
        grid::upViewport()
    }
    grid::upViewport()
    .log_success("Circos plot created successfully")

    invisible(NULL)
}

#' Plot DMR Circos Views Using Automatically Selected Regions
#'
#' @description Selects a small set of informative genomic windows from the input DMRs
#' and forwards them to [plotDMRsCircos()]. The default `blocks` mode prefers
#' localized high-scoring DMR blocks when `block_id` is available, while `quick` mode
#' falls back to top-scoring individual DMR windows. Both selectors are greedy and
#' avoid exhaustive optimization to keep region finding inexpensive.
#'
#' @param method Character. Automatic region selection mode: `"blocks"` (default),
#'   `"components"`, `"hybrid"`, or `"quick"`.
#' @param n_regions Integer. Target maximum number of regions to show (default: `6`).
#' @param region_flank_bp Numeric. Flank in base pairs added around each selected
#'   block or DMR before plotting (default: `1e6`).
#' @param max_regions_per_chr Integer or `NULL`. Per-chromosome cap on automatically
#'   selected regions (default: `2`).
#' @param min_inter_region_bp Numeric. Nearby candidate windows within this gap are
#'   merged instead of being shown as separate Circos sectors (default: `5e6`).
#' @param sample_group_col Character. Name of the column in `pheno` containing
#'   sample group labels. Required when both `beta` and `pheno` are provided;
#'   checked before motif preparation and automatic region selection.
#' @inheritParams plotDMRsCircos
#' @param ... Additional arguments passed to [plotDMRsCircos()]. This is where
#'   plot-only settings such as `max_dmrs_per_chr`, `max_sites_per_dmr`,
#'   `max_num_samples_per_group`, `max_components`, `unmatched_interaction_color`,
#'   `legend_width_ratio`, `degenerate_resolution`, `output_file`, and `verbose`
#'   can be supplied. Arguments managed by automatic selection, including `region`,
#'   should not be passed through `...`.
#'
#' @return Invisibly returns the selected region data frame with columns `chr`,
#'   `start`, and `end`.
#'
#' @examples
#' dmrs <- readRDS(system.file(
#'     "extdata", "example_outputChr5And11.rds", package = "CMEnt"
#' ))
#' regions <- plotAutoDMRsCircos(
#'     dmrs, beta = NULL, pheno = NULL, method = "quick", n_regions = 1,
#'     query_components_with_jaspar = FALSE
#' )
#' @export
plotAutoDMRsCircos <- function(dmrs,
                               beta,
                               pheno,
                               method = c("blocks", "components", "hybrid", "quick"),
                               n_regions = 6,
                               region_flank_bp = 1e6,
                               max_regions_per_chr = 2,
                               min_inter_region_bp = 5e6,
                               genome = NULL,
                               array = NULL,
                               sorted_locs = NULL,
                               components = NULL,
                               interactions = NULL,
                               sample_group_col = NULL,
                               min_similarity = 0.8,
                               motif_site_flank_size = 5,
                               min_component_size = 2,
                               chromosomes = NULL,
                               query_components_with_jaspar = TRUE,
                               ...) {
    # Automatic plotting owns region selection. Resolve any needed motif
    # components, choose windows, then delegate rendering to plotDMRsCircos().
    call_arg_names <- names(as.list(sys.call()))
    if (!is.null(call_arg_names) && "region" %in% call_arg_names[nzchar(call_arg_names)]) {
        stop("plotAutoDMRsCircos() manages `region` directly. Pass only plotDMRsCircos()-specific arguments through `...`.")
    }
    dots <- list(...)
    dot_names <- names(dots)
    if (!is.null(dot_names) && "region" %in% dot_names[nzchar(dot_names)]) {
        stop("plotAutoDMRsCircos() manages `region` directly. Pass only plotDMRsCircos()-specific arguments through `...`.")
    }
    if (!is.null(beta) && !is.null(pheno)) {
        sample_group_col <- .requireSampleGroupCol(sample_group_col, "plotAutoDMRsCircos()")
    }
    method <- match.arg(method)
    dmrs_gr <- .convertToGRanges(dmrs, genome = genome)
    genome <- .resolveGRangesGenome(dmrs_gr, "DMRs")
    if (!is.null(chromosomes)) {
        dmrs_gr <- dmrs_gr[as.character(GenomicRanges::seqnames(dmrs_gr)) %in% chromosomes]
    }
    if (length(dmrs_gr) == 0) {
        stop("No DMRs remain after applying automatic-selection chromosome filters.")
    }
    interaction_state <- NULL
    if (method %in% c("components", "hybrid") || !is.null(components) || !is.null(interactions)) {
        if (is.null(sorted_locs) && inherits(beta, "BetaHandler")) {
            sorted_locs <- beta$getBetaLocs()
        }
        interaction_state <- .computeCircosInteractionState(
            dmrs = dmrs_gr,
            genome = genome,
            array = array,
            sorted_locs = sorted_locs,
            min_similarity = min_similarity,
            motif_site_flank_size = motif_site_flank_size,
            min_component_size = min_component_size,
            query_components_with_jaspar = query_components_with_jaspar,
            components = components,
            interactions = interactions
        )
    }
    dmrs_for_plot <- if (!is.null(interaction_state$dmrs)) interaction_state$dmrs else dmrs_gr
    region_df <- .selectCircosRegions(
        dmrs = dmrs_for_plot,
        method = method,
        n_regions = n_regions,
        region_flank_bp = region_flank_bp,
        max_regions_per_chr = max_regions_per_chr,
        min_inter_region_bp = min_inter_region_bp,
        components = interaction_state$components
    )
    .log_info("Automatically selected Circos regions (", method, "): ", .formatCircosRegionSelection(region_df), level = 2)
    # Pass only chosen coordinates to the renderer and return that same table
    # invisibly, allowing callers to inspect or reuse the plotted windows.
    selected_region_df <- region_df[, c("chr", "start", "end"), drop = FALSE]

    plotDMRsCircos(
        dmrs = dmrs_for_plot,
        beta = beta,
        pheno = pheno,
        genome = genome,
        array = array,
        sorted_locs = sorted_locs,
        components = interaction_state$components,
        interactions = interaction_state$interactions,
        sample_group_col = sample_group_col,
        min_similarity = min_similarity,
        motif_site_flank_size = motif_site_flank_size,
        min_component_size = min_component_size,
        chromosomes = chromosomes,
        region = selected_region_df,
        query_components_with_jaspar = query_components_with_jaspar,
        ...
    )

    invisible(selected_region_df)
}

.getCytobandData <- function(genome) {
    cache_dir <- .getOSCacheDir(file.path("R", "CMEnt", "cytoband_cache"))
    # Prefer cached cytobands, then try the UCSC ideogram and ordinary tables.
    # The error handler supplies bundled hg19 data or the default-ideogram path.
    cache_key <- paste0("cytoband_", genome)
    cytoband <- .readBiocFileCacheRDS(cache_dir, cache_key)
    if (!is.null(cytoband)) {
        .log_info("Loading cached cytoband data for ", genome, level = 3)
        return(cytoband)
    }

    .log_step("Downloading cytoband data from UCSC for ", genome, "...", level = 3)
    tryCatch(
        {
            temp_file <- tempfile(fileext = ".txt.gz")
            on.exit(unlink(temp_file), add = TRUE)
            urls <- c(
                paste0(
                    "https://hgdownload.soe.ucsc.edu/goldenpath/",
                    genome,
                    "/database/cytoBandIdeo.txt.gz"
                ),
                paste0(
                    "https://hgdownload.soe.ucsc.edu/goldenpath/",
                    genome,
                    "/database/cytoBand.txt.gz"
                )
            )
            downloaded_url <- .downloadFirstAvailable(
                urls = urls,
                destfile = temp_file,
                mode = "wb",
                quiet = TRUE
            )
            if (identical(downloaded_url, urls[[2]])) {
                .log_warn("cytoBandIdeo not found, using cytoBand table instead...")
            }
            cytoband <- read.table(temp_file, sep = "\t", stringsAsFactors = FALSE, header = FALSE)
            if (ncol(cytoband) >= 5) {
                colnames(cytoband) <- c("V1", "V2", "V3", "V4", "V5")
            } else if (ncol(cytoband) == 4) {
                colnames(cytoband) <- c("V1", "V2", "V3", "V4")
                cytoband$V5 <- ""
            } else {
                stop("Unexpected cytoband format")
            }
            .saveBiocFileCacheRDS(cytoband, cache_dir, cache_key)
            .log_success("Cytoband data downloaded and cached", level = 3)
            cytoband
        },
        error = function(e) {
            if (identical(genome, "hg19")) {
                bundled_cytoband <- tryCatch(
                    circlize::read.cytoband()$df,
                    error = function(e) NULL
                )
                if (!is.null(bundled_cytoband)) {
                    return(bundled_cytoband)
                }
            }
            .log_warn("Failed to download cytoband data: ", e$message, ". Using default ideogram.")
            NULL
        }
    )
}

.closest_rows_indices_to_centroids <- function(beta_pcs, centers, verbose = FALSE) { # nolint
    stopifnot(nrow(beta_pcs) >= nrow(centers))
    selection <- integer()
    assessed_pcs <- beta_pcs
    assessed_centers <- centers
    assessed_indices <- seq_len(nrow(beta_pcs))
    while (length(selection) < nrow(centers)) {
        nn <- FNN::get.knnx(assessed_pcs, assessed_centers, k = 1)
        center_indices <- as.vector(nn$nn.index)
        duplicated_centers <- duplicated(center_indices)
        chosen_indices <- center_indices[!duplicated_centers]
        selection <- c(selection, assessed_indices[chosen_indices])
        if (any(duplicated_centers)) {
            .log_info(sum(duplicated_centers), " duplicated nearest neighbours, retrying on the duplicates...", level = 3)
            assessed_pcs <- assessed_pcs[-chosen_indices, , drop = FALSE]
            assessed_indices <- assessed_indices[-chosen_indices]
            assessed_centers <- assessed_centers[duplicated_centers, , drop = FALSE]
        }
    }
    sort(selection)
}

.prepareCircosHeatmapData <- function(dmrs, beta_handler, pheno, sample_group_col, max_sup_sites_per_dmr_side = 2, max_num_samples_per_group = 10) {
    beta_col_names <- beta_handler$getBetaColNames()
    pheno <- pheno[rownames(pheno) %in% beta_col_names, , drop = FALSE]
    if (nrow(pheno) == 0) {
        .log_warn("No samples in pheno match the samples in beta values. Skipping heatmap track.")
        return(list(heatmap_df = NULL, reduced_pheno = NULL))
    }
    pheno <- pheno[order(pheno[[sample_group_col]]), , drop = FALSE]
    # The heatmap represents supporting site beta values, so gather explicit DMR
    # membership and drop unavailable sites before requesting beta rows.
    dmrs_sites <- as.character(S4Vectors::mcols(dmrs)$sites)
    dmrs_sites <- dmrs_sites[!is.na(dmrs_sites)]
    dmrs_sites_list <- base::strsplit(dmrs_sites, split = ",", fixed = TRUE)
    dmrs_sites_inds <- trimws(unique(unlist(dmrs_sites_list, use.names = FALSE)))
    dmrs_sites_inds <- dmrs_sites_inds[nzchar(dmrs_sites_inds)]
    if (length(dmrs_sites_inds) == 0) {
        .log_warn("No supporting sites available for selected DMRs. Skipping heatmap track.")
        return(list(heatmap_df = NULL, reduced_pheno = NULL))
    }
    beta_row_names <- beta_handler$getBetaRowNames()
    missing_sites <- dmrs_sites_inds[!dmrs_sites_inds %in% beta_row_names]
    if (length(missing_sites) > 0) {
        .log_warn(
            "Skipping ",
            length(missing_sites),
            " supporting sites absent from beta values when preparing Circos heatmap: ",
            paste(head(missing_sites, 10), collapse = ", "),
            if (length(missing_sites) > 10) " ..." else ""
        )
    }
    dmrs_sites_inds <- dmrs_sites_inds[dmrs_sites_inds %in% beta_row_names]
    if (length(dmrs_sites_inds) == 0) {
        .log_warn("No selected DMR supporting sites are available in beta values. Skipping heatmap track.")
        return(list(heatmap_df = NULL, reduced_pheno = NULL))
    }

    shown_locs <- beta_handler$getBetaLocs()[dmrs_sites_inds, c("chr", "start"), drop = FALSE]
    shown_locs <- as.data.frame(shown_locs)
    shown_locs$chr <- as.character(shown_locs$chr)
    shown_locs$start <- as.numeric(shown_locs$start)
    shown_locs$end <- shown_locs$start
    if (nrow(shown_locs) > 1) {
        chr_levels <- .orderChromosomesNaturally(shown_locs$chr)
        ord <- order(
            factor(shown_locs$chr, levels = chr_levels),
            shown_locs$start,
            rownames(shown_locs)
        )
        shown_locs <- shown_locs[ord, , drop = FALSE]
    }
    beta_data <- beta_handler$getBeta(row_names = rownames(shown_locs), col_names = rownames(pheno))
    # For oversized groups, choose representative samples near PCA/k-means
    # centroids. Preserve that selected order in both beta data and phenotype.
    if (max_num_samples_per_group > 0) {
        selected_samples <- c()
        groups <- pheno[[sample_group_col]]
        unique_groups <- unique(groups)
        reduced_pheno <- data.frame()
        for (group in unique_groups) {
            group_samples <- rownames(pheno)[groups == group]
            if (length(group_samples) > max_num_samples_per_group) {
                group_beta <- t(beta_data[, group_samples, drop = FALSE])
                # PCA needs complete, finite sites; retain original values for the heatmap.
                non_zero_cols <- apply(group_beta, 2, function(v) {
                    all(is.finite(v)) && isTRUE(stats::var(v) > 0)
                })
                if (!any(non_zero_cols)) {
                    warning(
                        if (any(!is.finite(group_beta))) {
                            "No sites have complete beta values with non-zero variance within sample group '"
                        } else {
                            "All sites have zero variance within sample group '"
                        }, group,
                        "'. Skipping PCA and using the first ", max_num_samples_per_group,
                        " samples for the Circos heatmap.", call. = FALSE
                    )
                    group_samples <- head(group_samples, max_num_samples_per_group)
                } else {
                    if (any(!non_zero_cols)) {
                        warning(
                            "Excluding ", sum(!non_zero_cols),
                            if (any(!is.finite(group_beta))) {
                                " sites with missing/non-finite beta values or zero variance from PCA for sample group '"
                            } else {
                                " zero-variance sites from PCA for sample group '"
                            },
                            group, "'. These sites remain in the Circos heatmap.", call. = FALSE
                        )
                    }
                    group_beta <- group_beta[, non_zero_cols, drop = FALSE]
                    pcs <- stats::prcomp(group_beta, center = TRUE, scale. = TRUE, rank. = min(10, ncol(group_beta)))$x
                    kmeans <- stats::kmeans(
                        pcs,
                        centers = max_num_samples_per_group,
                        algorithm = "Lloyd",
                        iter.max = 1000,
                        nstart = 5
                    )
                    group_samples <- group_samples[.closest_rows_indices_to_centroids(pcs, kmeans$centers)]
                }
            }
            reduced_pheno <- rbind(reduced_pheno, pheno[group_samples, , drop = FALSE])
            selected_samples <- c(selected_samples, group_samples)
        }
        beta_data <- beta_data[, selected_samples, drop = FALSE]
    } else {
        reduced_pheno <- pheno
    }
    beta_data <- as.matrix(beta_data)
    storage.mode(beta_data) <- "numeric"
    if (nrow(beta_data) > 0 && nrow(shown_locs) > 0 && !is.null(rownames(beta_data))) {
        beta_data <- beta_data[match(rownames(shown_locs), rownames(beta_data)), , drop = FALSE]
    }
    heatmap_df <- data.frame(shown_locs, beta_data, check.names = FALSE, stringsAsFactors = FALSE)
    list(heatmap_df = heatmap_df, reduced_pheno = reduced_pheno)
}

.prepareCircosArcData <- function(dmrs) {
    data.frame(
        chr = as.character(GenomicRanges::seqnames(dmrs)),
        start = GenomicRanges::start(dmrs),
        end = GenomicRanges::end(dmrs),
        delta_beta = as.numeric(S4Vectors::mcols(dmrs)$delta_beta),
        stringsAsFactors = FALSE
    )
}

.prepareCircosLinkData <- function(dmrs,
                                   genome,
                                   array,
                                   beta_locs,
                                   min_similarity,
                                   motif_site_flank_size,
                                   max_components,
                                   min_component_size,
                                   query_components_with_jaspar = TRUE,
                                   components = NULL,
                                   interactions = NULL) {
    # Compute interaction state when needed, or remap supplied state to the
    # current DMR coordinates before using its indices to look up scores.
    if (is.null(components) || is.null(interactions)) {
        .log_info("Computing motif-based interactions for DMRs with min_similarity = ", min_similarity, "...")
        ret <- tryCatch(
            {
                computeDMRsInteraction(
                    dmrs = dmrs,
                    genome = genome,
                    array = array,
                    min_similarity = min_similarity,
                    beta_locs = beta_locs,
                    motif_site_flank_size = motif_site_flank_size,
                    min_component_size = min_component_size,
                    query_components_with_jaspar = query_components_with_jaspar
                )
            },
            error = function(e) {
                .log_warn("Failed to compute motif-based interactions: ", e$message)
                NULL
            }
        )
    } else {
        ret <- list(components = components, interactions = interactions)
        remapped <- .remapCircosInteractionsToDMRs(
            dmrs = dmrs,
            interactions = ret$interactions,
            components = ret$components
        )
        ret$interactions <- remapped$interactions
        ret$components <- remapped$components
    }

    if ((is.null(ret) || nrow(ret$interactions) == 0)) {
        .log_info("No significant interactions found at similarity >=", min_similarity, ". Skipping link track.", level = 2)
        return(NULL)
    }

    .log_success("Found ", nrow(ret$interactions), " motif-based interactions")
    if (!is.null(ret$components) && nrow(ret$components) > 0) {
        largest_component <- max(ret$components$size, na.rm = TRUE)
        if (is.finite(largest_component) && largest_component > 0.8 * length(dmrs)) {
            .log_warn(
                "Largest interaction component contains ", largest_component, " / ", length(dmrs),
                " DMRs. This often indicates dense generic site-context motif connectivity."
            )
        }
    }
    link_data <- ret$interactions
    if ("component_id" %in% colnames(link_data)) {
        link_data <- link_data[!is.na(link_data$component_id), , drop = FALSE]
    }
    if (nrow(link_data) == 0) {
        .log_warn("No motif interactions remain after component filtering. Skipping link track.")
        return(NULL)
    }

    if (!is.null(ret$components) && nrow(ret$components) > 0) {
        link_data <- merge(
            link_data,
            ret$components,
            by = "component_id",
            all.x = TRUE,
            suffixes = c("", "_comp"),
            sort = FALSE
        )
    }
    # Attach component annotations with explicit missing defaults so both newly
    # computed and precomputed links provide the same legend fields.
    required_defaults <- list(
        size = NA_real_,
        consensus_seq = NA_character_,
        jaspar_names = NA_character_,
        jaspar_corr = NA_character_
    )
    for (nm in names(required_defaults)) {
        if (!(nm %in% colnames(link_data))) {
            link_data[[nm]] <- rep(required_defaults[[nm]], nrow(link_data))
        }
    }

    link_data$has_jaspar_match <- .hasNonEmptyString(link_data$jaspar_names)
    if ("score" %in% colnames(S4Vectors::mcols(dmrs))) {
        scores <- suppressWarnings(as.numeric(S4Vectors::mcols(dmrs)$score))
        pair_score <- pmax(scores[link_data$index1], scores[link_data$index2], na.rm = TRUE)
        pair_score[!is.finite(pair_score)] <- NA_real_
        link_data$interaction_score <- pair_score
        comp_score_df <- stats::aggregate(
            interaction_score ~ component_id,
            data = link_data,
            FUN = function(x) {
                x <- x[is.finite(x)]
                if (length(x) == 0) {
                    NA_real_
                } else {
                    max(x)
                }
            }
        )
        colnames(comp_score_df)[colnames(comp_score_df) == "interaction_score"] <- "component_best_score"
        link_data <- merge(link_data, comp_score_df, by = "component_id", all.x = TRUE, sort = FALSE)
    } else {
        link_data$component_best_score <- NA_real_
    }

    # Rank and limit drawable interactions only after component scores and
    # JASPAR match status are available for the selection policy.
    original_n <- nrow(link_data)
    link_data <- .selectCircosInteractions(link_data, max_components)
    if (!is.null(max_components) && nrow(link_data) < original_n) {
        .log_info("Selected ", nrow(link_data), " interactions (max_components=", max_components, ").", level = 2)
    }
    if (nrow(link_data) > 0) {
        matched_n <- sum(link_data$has_jaspar_match, na.rm = TRUE)
        .log_info(
            "Selected interactions: ",
            matched_n, " JASPAR-matched + ",
            nrow(link_data) - matched_n, " unmatched.",
            level = 2
        )
    }
    link_data <- .orderCircosInteractionRows(link_data)
    if (nrow(link_data) == 0) {
        .log_warn("No motif interactions remain after filtering. Skipping link track.")
        return(NULL)
    }
    rownames(link_data) <- NULL
    link_data
}
