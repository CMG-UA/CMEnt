.maxPWMCorr <- function(pwm1, pwm2) {
    widthMin <- min(ncol(pwm1), ncol(pwm2))
    n1 <- ncol(pwm1) - widthMin + 1L
    n2 <- ncol(pwm2) - widthMin + 1L
    pwm1_center <- pwm1 - 0.25
    pwm2_center <- pwm2 - 0.25
    pwm1_center_sq <- pwm1_center^2
    pwm2_center_sq <- pwm2_center^2
    best <- -Inf
    for (i in seq_len(n1)) {
        i_idx <- i:(i + widthMin - 1L)
        pwm1Temp <- pwm1_center[, i_idx, drop = FALSE]
        pwm1TempNorm <- colSums(pwm1_center_sq[, i_idx, drop = FALSE])
        for (j in seq_len(n2)) {
            j_idx <- j:(j + widthMin - 1L)
            pwm2Temp <- pwm2_center[, j_idx, drop = FALSE]
            top <- colSums(pwm1Temp * pwm2Temp)
            bottom <- sqrt(pwm1TempNorm * colSums(pwm2_center_sq[, j_idx, drop = FALSE]))
            curr <- mean(top / (bottom + 1e-10))
            if (curr > best) {
                best <- curr
                if (best >= 0.999999) {
                    return(best)
                }
            }
        }
    }
    best
}

.motifCorr <- function(pwmSubjectMatrixList, pwmQuery, pwmQueryRevcomp = NULL) {
    vapply(pwmSubjectMatrixList, function(pwmSubject) {
        best <- .maxPWMCorr(pwmSubject, pwmQuery)
        if (!is.null(pwmQueryRevcomp)) {
            best <- max(best, .maxPWMCorr(pwmSubject, pwmQueryRevcomp))
        }
        best
    }, numeric(1))
}

.parseDMRComponentIndices <- function(x) {
    if (is.null(x) || length(x) == 0) {
        return(integer())
    }
    values <- if (is.list(x) && !is.data.frame(x)) {
        unlist(x, recursive = TRUE, use.names = FALSE)
    } else {
        x
    }
    if (is.character(values)) {
        values <- trimws(unlist(base::strsplit(values, ",", fixed = TRUE), use.names = FALSE))
        values <- values[nzchar(values)]
    }
    idxs <- suppressWarnings(as.integer(values))
    idxs[!is.na(idxs)]
}

.serializeDMRIntComps <- function(components_df) {
    if (!is.data.frame(components_df) || nrow(components_df) == 0) {
        return(components_df)
    }
    ret <- components_df
    if ("avg_pwm" %in% colnames(ret)) {
        ret$avg_pwm <- NULL
    }
    if ("indices" %in% colnames(ret)) {
        ret$indices <- vapply(ret$indices, function(x) {
            idxs <- .parseDMRComponentIndices(x)
            if (length(idxs) == 0) {
                NA_character_
            } else {
                paste(idxs, collapse = ",")
            }
        }, character(1))
    }
    list_cols <- vapply(ret, is.list, logical(1))
    for (col in names(ret)[list_cols]) {
        ret[[col]] <- vapply(ret[[col]], function(x) {
            if (is.null(x) || length(x) == 0) {
                NA_character_
            } else {
                paste(as.character(unlist(x, recursive = TRUE, use.names = FALSE)), collapse = ",")
            }
        }, character(1))
    }
    ret
}

.writeTabularOutputAtomic <- function(x, path, sep = "\t", quote = FALSE, row.names = FALSE) {
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    tmp_path <- tempfile(
        pattern = paste0(".", basename(path), "-"),
        tmpdir = dirname(path)
    )
    on.exit({
        if (file.exists(tmp_path)) {
            unlink(tmp_path)
        }
    }, add = TRUE)

    write.table(
        x,
        tmp_path,
        sep = sep,
        quote = quote,
        row.names = row.names
    )

    if (!file.rename(tmp_path, path)) {
        copied <- file.copy(tmp_path, path, overwrite = TRUE, copy.mode = TRUE)
        if (!copied) {
            stop("Failed to move temporary output into place: ", path, call. = FALSE)
        }
        unlink(tmp_path)
    }

    invisible(path)
}

comparePWMToJaspar <- function(pwm_queries) {
    cache <- getOption(
        "CMEnt.jaspar_cache_dir",
        .getOSCacheDir(file.path("R", "CMEnt", "jaspar_cache"))
    )
    # Keep one result row per query, including unmatched motifs. The cached
    # reference set is keyed by JASPAR version and taxonomic group.
    empty_jaspar_matches <- data.frame(
        jaspar_names = rep(NA_character_, length(pwm_queries)),
        jaspar_ids = rep(NA_character_, length(pwm_queries)),
        jaspar_corr = rep(NA_real_, length(pwm_queries)),
        stringsAsFactors = FALSE
    )
    tax_group <- getOption("CMEnt.jaspar_tax_group", "vertebrates")
    jaspar_version <- getOption("CMEnt.jaspar_version", 2024)
    corr_threshold <- getOption("CMEnt.jaspar_corr_threshold", 0.9)
    cache_key <- paste0("jaspar", jaspar_version, "_", tax_group, "_pwms")
    bfc <- .getBiocFileCache(cache)
    jaspar_pwms <- .readBiocFileCacheRDS(bfc, cache_key)

    if (!is.null(jaspar_pwms)) {
        .log_info("Loading JASPAR PWMs from cache...", level = 3)
    } else {
        .assertDependencyRequirements(
            requirements = .jasparDependencyRequirements(),
            context = "comparePWMToJaspar()"
        )
        .log_info("Downloading JASPAR PWMs...", level = 2)
        jaspar_pkg <- paste0("JASPAR", jaspar_version)
        ntries <- 3
        db <- NULL
        for (i in seq_len(ntries)) {
            constructor <- getExportedValue(jaspar_pkg, jaspar_pkg)
            db_accessor <- getExportedValue(jaspar_pkg, "db")
            db <- try(db_accessor(constructor()), silent = TRUE)
            if (!inherits(db, "try-error")) {
                break
            }
            db <- NULL
            try(BiocFileCache::bfcremove(bfc, BiocFileCache::bfcquery(bfc, jaspar_pkg)$rid), silent = TRUE)
            Sys.sleep(3)
        }
        if (is.null(db)) {
            .log_warn("Failed to load JASPAR PWMs after multiple attempts. Returning no matches.", level = 2)
            return(empty_jaspar_matches)
        }
        opts <- list()
        opts[["tax_group"]] <- tax_group
        vertebrate_pfms <- TFBSTools::getMatrixSet(db, opts)
        vertebrate_pwms <- TFBSTools::toPWM(vertebrate_pfms, type = "prob")
        .saveBiocFileCacheRDS(vertebrate_pwms, bfc, cache_key)
        jaspar_pwms <- vertebrate_pwms
    }
    # Compare both query orientations so a reverse-complement match receives the
    # same opportunity to pass the configured correlation threshold.
    jaspar_pwm_mats <- lapply(jaspar_pwms, TFBSTools::Matrix)
    complimentary_bases <- c("A" = "T", "C" = "G", "G" = "C", "T" = "A")
    revcomp_queries <- lapply(pwm_queries, function(pwm) {
        pwm_revcomp <- pwm[complimentary_bases[rownames(pwm)], rev(seq_len(ncol(pwm))), drop = FALSE]
        rownames(pwm_revcomp) <- rownames(pwm)
        pwm_revcomp
    })
    n_subject <- length(jaspar_pwm_mats)
    similarities <- vapply(pwm_queries, function(query) {
        .motifCorr(jaspar_pwm_mats, query)
    }, numeric(n_subject))
    revcomp_similarities <- vapply(revcomp_queries, function(query) {
        .motifCorr(jaspar_pwm_mats, query)
    }, numeric(n_subject))
    similarities <- pmax(similarities, revcomp_similarities)
    jaspar_names <- vapply(jaspar_pwms, TFBSTools::name, character(1))

    found <- which(similarities >= corr_threshold, arr.ind = TRUE)
    if (length(found) == 0) {
        .log_info("No similar motifs found in JASPAR database with correlation >=", corr_threshold, level = 2)
        similarities <-  c()
    } else {
        similar_motifs <- data.frame(
            query_index = found[, 2],
            jaspar_id = names(jaspar_pwms)[found[, 1]],
            jaspar_name = jaspar_names[found[, 1]],
            correlation = similarities[found]
        )
        # group by query_index and return comma-separated jaspar_ids and correlations
        similarities <- lapply(split(similar_motifs, similar_motifs$query_index, drop = FALSE), function(df) {
            if (is.data.frame(df)) {
                df <- df[order(df$correlation, decreasing = TRUE), ]
            }
            list(
                jaspar_names = paste(df$jaspar_name, collapse = ","),
                jaspar_ids = paste(df$jaspar_id, collapse = ","),
                jaspar_corr = paste(round(df$correlation, 3), collapse = ",")
            )
        })
    }
    # Fill in results for all queries
    results <- lapply(seq_along(pwm_queries), function(i) {
        if (as.character(i) %in% names(similarities)) {
            similarities[[as.character(i)]]
        } else {
            list(
                jaspar_names = NA,
                jaspar_ids = NA,
                jaspar_corr = NA
            )
        }
    })
    results <- do.call(rbind, lapply(results, as.data.frame))

    results
}


getBackgroundArrayMotif <- function(genome, array, motif_site_flank_size = 5, .sorted_locs = NULL) {
    cache_dir <- getOption("CMEnt.annotation_cache_dir",
        .getOSCacheDir(file.path("R", "CMEnt", "annotation_cache"))
    )
    # Estimate an array-wide background using the same centered windows and
    # orientation rules as DMR motifs; cache it for this genome/array/flank
    # size.
    cache_key <- paste0("bgpwm_", genome, "_", array, "_", motif_site_flank_size)
    bfc <- .getBiocFileCache(cache_dir)
    bg_pwm <- .readBiocFileCacheRDS(bfc, cache_key)
    if (is.null(bg_pwm)) {
        .log_info("Background array motif pwm not existing in cache, computing it..", level = 2)
        if (is.null(.sorted_locs)) {
            sorted_locs <- getSortedGenomicLocs(array = array, genome = genome)
        } else {
            sorted_locs <- .sorted_locs
        }
        sorted_locs <- .convertToGRanges(sorted_locs, genome)
        # Array annotations store sites as width-2 "CG" ranges, but motif windows in
        # this workflow are anchored on the site start base plus one downstream base.
        # Resize to width 1 so the extracted background windows match extractDMRMotifs().
        sorted_locs <- GenomicRanges::resize(sorted_locs, width = 1, fix = "start")
        site_seqs <- getDMRSequences(sorted_locs, genome, uflank_size = motif_site_flank_size, dflank_size = motif_site_flank_size + 1)
        expected_len <- 2 * motif_site_flank_size + 2
        valid_site_seqs <- !is.na(site_seqs) & nchar(site_seqs) == expected_len
        if (!all(valid_site_seqs)) {
            .log_warn(sum(!valid_site_seqs), " background motif windows had unexpected length and were ignored.")
        }
        site_seqs <- site_seqs[valid_site_seqs]
        site_seqs <- .normalizeMotifSiteSequences(site_seqs, motif_site_flank_size)
        site_center_base <- toupper(substr(site_seqs, motif_site_flank_size + 1L, motif_site_flank_size + 1L))
        valid_site_center <- site_center_base == "C"
        if (!all(valid_site_center)) {
            .log_info(sum(!valid_site_center), " background motif windows were not centered on C and were ignored.", level = 2)
            .log_info("The center base distribution of the background motif windows was: ", paste0(
                names(table(site_center_base)), "=", as.vector(table(site_center_base)),
                collapse = ", "
            ), level = 3)
        }
        site_seqs <- site_seqs[valid_site_center]
        if (length(site_seqs) == 0) {
            stop("Could not compute background motif PWM: no valid motif windows were extracted.")
        }
        site_seqs <- matrix(unlist(base::strsplit(site_seqs, split = "")), nrow = 2 * motif_site_flank_size + 2, byrow = FALSE)
        bg_frequencies <- as.matrix(apply(site_seqs, 1, function(x) table(factor(toupper(x), levels = Biostrings::DNA_BASES))))
        bg_pwm <- bg_frequencies / colSums(bg_frequencies) # row: position, column: base
        tryCatch(
            .saveBiocFileCacheRDS(bg_pwm, bfc, cache_key),
            error = function(e) {
                .log_info("Could not cache background motif PWM: ", e$message, level = 3)
            }
        )
    }
    bg_pwm
}


.normalizeMotifSiteSequences <- function(site_seqs, motif_site_flank_size) {
    if (length(site_seqs) == 0L) {
        return(site_seqs)
    }

    center_idx <- motif_site_flank_size + 1L
    next_idx <- center_idx + 1L
    site_center_base <- toupper(substr(site_seqs, center_idx, center_idx))
    complement_mask <- site_center_base == "G"
    if (any(complement_mask)) {
        site_seqs[complement_mask] <- chartr("ACGTacgt", "TGCAtgca", site_seqs[complement_mask])
    }

    site_center_base <- toupper(substr(site_seqs, center_idx, center_idx))
    site_next_base <- toupper(substr(site_seqs, next_idx, next_idx))
    revcomp_mask <- site_center_base != "C" & site_next_base == "G"
    if (any(revcomp_mask)) {
        site_seqs[revcomp_mask] <- as.character(
            Biostrings::reverseComplement(Biostrings::DNAStringSet(site_seqs[revcomp_mask]))
        )
    }

    site_seqs
}


.extractMotifSiteSequences <- function(sequence, seq_site_inds, motif_site_flank_size) {
    expected_len <- 2L * motif_site_flank_size + 2L
    center_idx <- motif_site_flank_size + 1L
    next_idx <- center_idx + 1L
    extract_at <- function(center_inds) {
        substring(sequence, center_inds - motif_site_flank_size, center_inds + motif_site_flank_size + 1L)
    }

    site_seqs <- extract_at(seq_site_inds)
    center_base <- toupper(substr(site_seqs, center_idx, center_idx))
    needs_rescue <- !is.na(site_seqs) & nchar(site_seqs) == expected_len & center_base != "C"
    if (!any(needs_rescue)) {
        return(site_seqs)
    }

    rescue_idx <- which(needs_rescue)
    for (offset in c(1L, -1L)) {
        candidates <- extract_at(seq_site_inds[rescue_idx] + offset)
        valid <- !is.na(candidates) &
            nchar(candidates) == expected_len &
            toupper(substr(candidates, center_idx, center_idx)) == "C" &
            toupper(substr(candidates, next_idx, next_idx)) == "G"
        if (any(valid)) {
            site_seqs[rescue_idx[valid]] <- candidates[valid]
            rescue_idx <- rescue_idx[!valid]
            if (length(rescue_idx) == 0L) {
                break
            }
        }
    }
    site_seqs
}


#' Extract DMR Motif Frequencies
#'
#' @description Extracts motif frequencies around site sites within DMRs.
#' For each DMR, retrieves sequences around the start and end site sites,
#' calculates base frequencies at each position, and stores the results in
#' the DMR metadata.
#' @param dmrs Dataframe or GRanges object containing DMR coordinates and site indices
#' @param genome Character. Genome version to use for sequence extraction. Required for data.frame DMRs; inferred from GRanges seqinfo when available.
#' @param array Character. Array platform type (e.g., "450K", "EPIC").
#'  Required only when `beta_locs` is not provided and DMR site IDs are array probe IDs.
#' @param beta_locs Data frame. Optional pre-computed genomic locations. If NULL,
#' locations will be retrieved using getSortedGenomicLocs (default: NULL)
#' @param motif_site_flank_size Integer. Number of base pairs to include as flanking regions around each site site (default: 5)
#' @param plot_dir Character. Optional directory where diagnostic motif plots may be written.
#' @return The input Dataframe/GRanges object with an additional metadata column:
#' \itemize{
#'   \item pwm: A matrix of base frequencies (rows: positions relative to site, columns: bases A, C, G, T)
#'   \item consensus_seq: A character string representing the consensus sequence derived from the PWM
#' }
#' @examples
#' # Extract motif frequencies for DMRs
#' dmrs <- data.frame(
#'     chr = c("chr16", "chr3"),
#'     start = c(53468112, 37459206),
#'     end = c(53468712, 37493431),
#'     start_site = c("cg00000029", "cg00000108"),
#'     start_seed = c("cg00000029", "cg00000108"),
#'     end_site = c("cg13426503", "cg08730726"),
#'     end_seed = c("cg13426503", "cg08730726"),
#'     seeds = c("cg00000029,cg13426503", "cg00000108,cg08730726")
#' )
#' dmrs_with_motifs <- extractDMRMotifs(dmrs, genome = "hg19", array = "450K")
#' # Access motif frequencies for the first DMR
#' motif_freqs_dmr1 <- dmrs_with_motifs$pwm[[1]]
#' @export
extractDMRMotifs <- function(
    dmrs, genome = NULL, array = NULL, beta_locs = NULL, motif_site_flank_size = 5, plot_dir = NULL
) {
    input_is_df <- is.data.frame(dmrs)
    dmrs <- .convertToGRanges(dmrs, genome)
    genome <- .resolveGRangesGenome(dmrs, "DMRs")

    .assertDependencyRequirements(
        requirements = .motifDependencyRequirements(
            genome = genome,
            array = array,
            beta_locs = beta_locs,
            context = "extractDMRMotifs()"
        ),
        context = "extractDMRMotifs()"
    )
    if (!is.null(array)) {
        if (length(array) > 1) {
            array <- array[[1]]
        }
        array <- strex::match_arg(
            array,
            choices = c("450K", "27K", "EPIC", "EPICv2", "Mouse"),
            ignore_case = TRUE
        )
    }
    if (is.null(beta_locs) || (is.character(beta_locs) && length(beta_locs) == 1 && file.exists(beta_locs))) {
        beta_locs <- getSortedGenomicLocs(array = array, genome = genome, locations_file = beta_locs)
    }
    array_based <- !is.null(array)
    if (array_based) {
        bg_pwm <- getBackgroundArrayMotif(genome, array, motif_site_flank_size = motif_site_flank_size)
    }
    sequences <- getDMRSequences(
        dmrs, genome, uflank_size = motif_site_flank_size, dflank_size = motif_site_flank_size + 1
    )
    # DMR sequence provides genomic context, but only the listed seed sites
    # contribute motif windows. Resolve seed locations before iterating regions.
    dmrs_seeds <- base::strsplit(as.character(S4Vectors::mcols(dmrs)[, "seeds"]), split = ",", fixed = TRUE)
    dmrs_seeds <- lapply(dmrs_seeds, function(x) x[nzchar(x)])
    dmr_seed_indices <- .matchListToReference(
        dmrs_seeds,
        rownames(beta_locs),
        return_missing = TRUE
    )
    missing_seed_ids <- attr(dmr_seed_indices, "missing_values")
    expected_len <- 2 * motif_site_flank_size + 2
    # Build each motif from valid, consistently oriented seed windows. Array
    # motifs additionally use the array background prepared above.
    pwms <- vector("list", length(dmrs))
    consensus_seq <- rep(NA_character_, length(dmrs))
    for (i in seq_along(dmrs)) {
        seed_idx <- dmr_seed_indices[[i]]
        missing_seeds <- missing_seed_ids[[i]]
        if (length(missing_seeds) > 0L) {
            .log_warn(
                length(missing_seeds), " seed(s) were missing genomic locations",
                " and were ignored in DMR motif extraction. (Genome used: ",
                genome, "; array: ", array, ")"
            )
        }
        start_locs <- as.integer(beta_locs[seed_idx, "start", drop = TRUE])
        if (length(start_locs) == 0) {
            next
        }

        sequence <- sequences[[i]]
        # `sequence` is extracted from the DMR range plus flanks, so seed
        # coordinates must be projected relative to the DMR start, not the
        # first seed. DMRs can extend upstream of their first seed.
        start_loc_base <- GenomicRanges::start(dmrs)[[i]]
        seq_site_inds <- start_locs - start_loc_base + 1 + motif_site_flank_size
        site_seqs <- .extractMotifSiteSequences(sequence, seq_site_inds, motif_site_flank_size)
        valid_site_seqs <- !is.na(site_seqs) & nchar(site_seqs) == expected_len
        if (!all(valid_site_seqs)) {
            .log_warn(
                sum(!valid_site_seqs),
                " motif windows had unexpected length and were ignored ",
                "for one DMR. (Genome used: ", genome, "; array: ", array, ")"
            )
            site_seqs <- site_seqs[valid_site_seqs]
        }
        site_seqs <- .normalizeMotifSiteSequences(site_seqs, motif_site_flank_size)
        site_center_base <- toupper(substr(site_seqs, motif_site_flank_size + 1L, motif_site_flank_size + 1L))
        valid_site_center <- site_center_base == "C"
        if (!all(valid_site_center)) {
            .log_warn(
                sum(!valid_site_center),
                " motif window(s) were not centered on C and were ignored",
                " for one DMR. (Genome used: ", genome, "; array: ", array, ")"
            )
            site_seqs <- site_seqs[valid_site_center]
        }
        if (length(site_seqs) == 0) {
            next
        }
        # Apply transpose to get each sequence as a column, and then calculate base frequencies per row
        site_seqs <- matrix(unlist(base::strsplit(site_seqs, split = "")), nrow = 2 * motif_site_flank_size + 2, byrow = FALSE)
        frequencies <- as.matrix(table(
            factor(toupper(site_seqs), levels = Biostrings::DNA_BASES),
            row(site_seqs)
        ))
        if (array_based) {
            frequencies <- frequencies * (1 / max(bg_pwm, 1e-7))
        }
        pwms[[i]] <- frequencies / colSums(frequencies) # row: position, column: base
        consensus_seq[[i]] <- paste(Biostrings::DNA_BASES[apply(frequencies, 2, which.max)], collapse = "")
    }
    S4Vectors::mcols(dmrs)$pwm <- pwms
    S4Vectors::mcols(dmrs)$consensus_seq <- consensus_seq
    if (input_is_df) {
        dmrs <- .convertToDataFrame(dmrs)
    }
    invisible(dmrs)
}


.prepareMotifSimilarity <- function(dmrs, motif_site_flank_size) {
    pwms <- if (inherits(dmrs, "GRanges")) S4Vectors::mcols(dmrs)$pwm else dmrs[, "pwm"]
    valid_pwms <- vapply(pwms, function(x) {
        is.matrix(x) &&
            nrow(x) == length(Biostrings::DNA_BASES) &&
            ncol(x) >= 2 * motif_site_flank_size + 2L
    }, logical(1))
    if (!any(valid_pwms)) {
        return(list(vectors = matrix(numeric(), 0, 0), indices = integer(), positions = 1, n = length(pwms)))
    }
    site_cols <- c(motif_site_flank_size + 1, motif_site_flank_size + 2)
    # Remove central CpG positions, then normalize each centered position before
    # averaging its cosine similarity with the corresponding position in another motif.
    valid_pwm_list <- pwms[valid_pwms]
    pwm_vectors <- lapply(valid_pwm_list, function(x) {
        keep_cols <- setdiff(seq_len(ncol(x)), site_cols)
        x <- x[, keep_cols, drop = FALSE] - 0.25
        col_norms <- sqrt(colSums(x^2))
        col_norms[col_norms < 1e-10] <- 1e-10
        x <- sweep(x, 2, col_norms, "/")
        as.vector(x)
    })
    list(
        vectors = do.call(cbind, pwm_vectors),
        indices = which(valid_pwms),
        positions = max(1, ncol(valid_pwm_list[[1]]) - 2),
        n = length(pwms)
    )
}

.extractMotifsSimilarity <- function(dmrs, motif_site_flank_size = 5) {
    motifs <- .prepareMotifSimilarity(dmrs, motif_site_flank_size)
    ret <- matrix(0, nrow = motifs$n, ncol = motifs$n)
    if (length(motifs$indices) > 0L) {
        valid_ret <- crossprod(motifs$vectors) / motifs$positions
        valid_ret[valid_ret > 1] <- 1
        valid_ret[valid_ret < -1] <- -1
        ret[motifs$indices, motifs$indices] <- valid_ret
    }
    ret
}

.extractMotifLinks <- function(dmrs, min_similarity, motif_site_flank_size = 5) {
    motifs <- .prepareMotifSimilarity(dmrs, motif_site_flank_size)
    ids <- motifs$indices
    vectors <- motifs$vectors
    valid <- rep(TRUE, length(ids))
    if (min_similarity <= 0) {
        # Missing PWMs have zero similarity in the dense implementation, so they
        # must still participate when zero similarities pass the threshold.
        ids <- seq_len(motifs$n)
        vectors <- matrix(0, nrow = nrow(motifs$vectors), ncol = motifs$n)
        vectors[, motifs$indices] <- motifs$vectors
        valid <- ids %in% motifs$indices
    }
    index1 <- index2 <- similarities <- list()
    n <- length(ids)
    if (n > 1L) {
        block_starts <- seq.int(1L, n, by = 1024L)
        for (col_start in block_starts) {
            cols <- seq.int(col_start, min(col_start + 1023L, n))
            for (row_start in block_starts[block_starts <= col_start]) {
                rows <- seq.int(row_start, min(row_start + 1023L, n))
                sim <- crossprod(vectors[, rows, drop = FALSE], vectors[, cols, drop = FALSE]) / motifs$positions
                sim[sim > 1] <- 1
                sim[sim < -1] <- -1
                sim[!valid[rows], ] <- 0
                sim[, !valid[cols]] <- 0
                passing <- which(!is.na(sim) & sim >= min_similarity, arr.ind = TRUE)
                from <- ids[rows[passing[, 1L]]]
                to <- ids[cols[passing[, 2L]]]
                keep <- from < to
                if (any(keep)) {
                    i <- length(index1) + 1L
                    index1[[i]] <- from[keep]
                    index2[[i]] <- to[keep]
                    similarities[[i]] <- sim[passing[keep, , drop = FALSE]]
                }
            }
        }
    }
    links <- data.frame(
        index1 = as.integer(unlist(index1, use.names = FALSE)),
        index2 = as.integer(unlist(index2, use.names = FALSE)),
        sim = as.numeric(unlist(similarities, use.names = FALSE))
    )
    # Match the column-major order of which(..., arr.ind = TRUE) on the dense matrix.
    links <- links[order(links$index2, links$index1), , drop = FALSE]
    rownames(links) <- NULL
    links
}


#' Compute Motif-Based DMR Interactions
#'
#' @description Computes motif-based interactions between DMRs based on their
#' motif similarity. Identifies pairs of DMRs with significant motif similarity
#' and returns a data frame of interactions. Assigns directionality based on score, if available.
#' @param dmrs Dataframe or GRanges object containing DMR coordinates and motif information
#' @param genome Character. Genome version to use for sequence extraction. Required for data.frame DMRs; inferred from GRanges seqinfo when available.
#' @param array Character. Array platform type (e.g., "450K", "EPIC"). Required only
#'  when `beta_locs` is not provided and DMR site IDs are array probe IDs.
#' @param min_similarity Numeric. Minimum motifs PWM similarity threshold for considering DMRs are related (default: 0.8)
#' @param beta_locs Data frame. Optional pre-computed genomic locations. If NULL,
#' locations will be retrieved using getSortedGenomicLocs (default: NULL)
#' @param motif_site_flank_size Integer. Number of base pairs to include as flanking regions around each site site (default: 5)
#' @param find_components Logical. Whether to identify connected components of interacting DMRs (default: TRUE)
#' @param min_component_size Integer. Minimum size of connected components to consider (default: 2)
#' @param query_components_with_jaspar Logical. Whether to query connected components average PWMs against JASPAR database (default: TRUE)
#' @param output_prefix Character. Prefix for output files to save interactions
#'  and components (optional). If NULL, results are not saved to file (default: NULL)
#' @param plot_dir Character. Directory to save diagnostic plots (optional). If NULL, no plots are saved (default: NULL)
#' @return A list with:
#' \itemize{
#'   \item interactions: Data frame of motif-based DMR interactions with columns
#'   \code{chr1}, \code{start1}, \code{end1}, \code{chr2}, \code{start2},
#'   \code{end2}, \code{sim}, and when components are requested,
#'   \code{component_id}
#'   \item components: Data frame of discovered motif components
#'   \item dmrs: The input DMRs in the same class as provided, with an added
#'   \code{component_ids} column containing comma-separated component IDs for
#'   each DMR (or \code{NA} when the DMR is not part of a retained component)
#' }
#' @examples
#' # Compute motif-based interactions for DMRs
#' dmrs <- data.frame(
#'     chr = c("chr16", "chr3"),
#'     start = c(53468112, 37459206),
#'     end = c(53468712, 37493431),
#'     start_site = c("cg00000029", "cg00000108"),
#'     start_seed = c("cg00000029", "cg00000108"),
#'     end_site = c("cg13426503", "cg08730726"),
#'     end_seed = c("cg13426503", "cg08730726"),
#'     seeds = c("cg00000029,cg13426503", "cg00000108,cg08730726")
#' )
#' dmrs_with_motifs <- extractDMRMotifs(dmrs, genome = "hg19", array = "450K")
#' interactions <- computeDMRsInteraction(
#'     dmrs_with_motifs,
#'     genome = "hg19",
#'     array = "450K",
#'     query_components_with_jaspar = FALSE
#' )
#' @export
computeDMRsInteraction <- function(
    dmrs,
    genome = NULL,
    array = NULL,
    min_similarity = getOption("CMEnt.min_motif_similarity", 0.8),
    beta_locs = NULL,
    motif_site_flank_size = 5,
    find_components = TRUE,
    min_component_size = 2,
    query_components_with_jaspar = TRUE,
    plot_dir = NULL,
    output_prefix = NULL
) {
    input_is_df <- is.data.frame(dmrs)
    dmrs <- .convertToGRanges(dmrs, genome)
    genome <- .resolveGRangesGenome(dmrs, "DMRs")
    if (isTRUE(find_components) && isTRUE(query_components_with_jaspar)) {
        .assertDependencyRequirements(
            requirements = .jasparDependencyRequirements(),
            context = "computeDMRsInteraction()"
        )
    }
    S4Vectors::mcols(dmrs)$component_ids <- rep(NA_character_, length(dmrs))
    if (length(dmrs) == 0) {
        .log_info("No DMRs provided for interaction analysis.", level = 2)
        return(list(
            interactions = data.frame(),
            components = data.frame(),
            dmrs = if (input_is_df) .convertToDataFrame(dmrs) else dmrs
        ))
    }
    if (!"pwm" %in% colnames(S4Vectors::mcols(dmrs))) {
        .log_info("DMR motifs not precomputed. Extracting motifs...", level = 2)
        .assertDependencyRequirements(
            requirements = .motifDependencyRequirements(
                genome = genome,
                array = array,
                beta_locs = beta_locs,
                context = "computeDMRsInteraction()"
            ),
            context = "computeDMRsInteraction()"
        )
        dmrs <- extractDMRMotifs(dmrs, genome, array, beta_locs = beta_locs, motif_site_flank_size = motif_site_flank_size)
    }
    if (length(dmrs) == 1) {
        .log_info("Only one DMR provided, skipping interaction analysis.", level = 2)
        return(list(
            interactions = data.frame(),
            components = data.frame(),
            dmrs = if (input_is_df) .convertToDataFrame(dmrs) else dmrs
        ))
    }
    motif_links <- .extractMotifLinks(dmrs, min_similarity, motif_site_flank_size)
    if (!is.null(plot_dir)) {
        dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
        sim_melt <- data.frame(DMR1 = motif_links$index1, DMR2 = motif_links$index2, Similarity = motif_links$sim)
        p <- ggplot2::ggplot(sim_melt, ggplot2::aes_string(x = "DMR1", y = "DMR2", fill = "Similarity")) +
            ggplot2::geom_tile() +
            ggplot2::scale_fill_viridis_c() +
            ggplot2::theme_minimal() +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1)) +
            ggplot2::labs(title = "DMR Motif Similarity Heatmap", x = "DMR Index", y = "DMR Index")
        ggplot2::ggsave(filename = file.path(plot_dir, "dmr_motif_similarity_heatmap.png"), plot = p, width = 8, height = 6)
    }
    # Keep only qualifying links; direction follows scores while components use
    # the undirected links, including vertices without any passing similarity.
    interactions_df <- data.frame()
    components_df <- data.frame()
    components <- NULL
    membership_to_component <- rep(NA_integer_, length(dmrs))
    if ((!find_components || min_component_size > 1) && nrow(motif_links) == 0L) {
        .log_info("No motif similarities found above the threshold.", level = 2)
        return(list(
            interactions = interactions_df,
            components = components_df,
            dmrs = if (input_is_df) .convertToDataFrame(dmrs) else dmrs
        ))
    }
    has_score <- methods::is(dmrs, "GRanges") && "score" %in% colnames(S4Vectors::mcols(dmrs))
    if (nrow(motif_links) > 0L) {
        rowcol_df <- as.matrix(motif_links[, c("index1", "index2")])
        dimnames(rowcol_df) <- list(NULL, c("row", "col"))
        sim <- motif_links$sim
        if (has_score) {
            # Equal scores retain both directions, as in the dense implementation.
            rowcol_df <- rbind(rowcol_df, rowcol_df[, 2:1, drop = FALSE])
            sim <- rep(sim, 2L)
            scores <- S4Vectors::mcols(dmrs)$score
            keep <- scores[rowcol_df[, 1]] >= scores[rowcol_df[, 2]]
            rowcol_df <- rowcol_df[keep, , drop = FALSE]
            sim <- sim[keep]
            if (anyNA(rowcol_df)) {
                stop("subscript contains NAs", call. = FALSE)
            }
            ord <- order(rowcol_df[, 2L], rowcol_df[, 1L])
            rowcol_df <- rowcol_df[ord, , drop = FALSE]
            sim <- sim[ord]
        }
        # Index coordinates directly instead of duplicating all DMR metadata for
        # every endpoint of every interaction.
        chr <- as.character(GenomeInfoDb::seqnames(dmrs))
        starts <- GenomicRanges::start(dmrs)
        ends <- GenomicRanges::end(dmrs)
        interactions_df <- data.frame(
            index1 = rowcol_df[, 1],
            chr1 = chr[rowcol_df[, 1]],
            start1 = starts[rowcol_df[, 1]],
            end1 = ends[rowcol_df[, 1]],
            index2 = rowcol_df[, 2],
            chr2 = chr[rowcol_df[, 2]],
            start2 = starts[rowcol_df[, 2]],
            end2 = ends[rowcol_df[, 2]],
            sim = sim
        )
    }

    if (find_components) {
        g1 <- igraph::make_empty_graph(n = length(dmrs), directed = FALSE)
        if (nrow(motif_links) > 0L) {
            g1 <- igraph::add_edges(g1, as.vector(rbind(motif_links$index1, motif_links$index2)))
        }
        components <- igraph::components(g1)
        keep_component_ids <- which(components$csize >= min_component_size)

        if (length(keep_component_ids) == 0) {
            .log_info("No connected components found with size >=", min_component_size, level = 2)
        } else {
            membership_to_component <- match(components$membership, keep_component_ids)
            components_df <- data.frame(
                component_id = seq_along(keep_component_ids),
                size = as.numeric(components$csize[keep_component_ids])
            )
            components_df$indices <- lapply(keep_component_ids, function(i) {
                which(components$membership == i)
            })
            # Find the average PWM for each component
            component_pwms <- S4Vectors::mcols(dmrs)$pwm
            components_df$avg_pwm <- lapply(components_df$indices, function(idxs) {
                pwms <- component_pwms[idxs]
                mat <- Reduce("+", pwms) / length(pwms)
                mat / colSums(mat)
            })
            components_df$consensus_seq <- vapply(components_df$avg_pwm, function(pwm) {
                paste(Biostrings::DNA_BASES[apply(pwm, 2, which.max)], collapse = "")
            }, character(1))
            # Order by component size
            components_df <- components_df[order(-components_df$size), ]
            # After sorting components by size, remap membership IDs as well as
            # the component table so links and DMR metadata refer to the
            # displayed IDs.
            old_component_ids <- components_df$component_id
            components_df$component_id <- seq_len(nrow(components_df))
            id_remap <- rep(NA_integer_, max(old_component_ids))
            id_remap[old_component_ids] <- components_df$component_id
            membership_to_component <- id_remap[membership_to_component]
            largest_component <- max(components_df$size)
            if (largest_component >= ceiling(0.8 * length(dmrs))) {
                .log_info(
                    "Largest motif component spans ",
                    largest_component, "/", length(dmrs),
                    " DMRs. This indicates broad motif similarity; consider a stricter min_similarity.",
                    level = 2
                )
            }
            if (query_components_with_jaspar) {
                # Find similarities to JASPAR motifs
                components_df <- cbind(components_df, comparePWMToJaspar(components_df$avg_pwm))
            }
        }
    }
    if (find_components && nrow(components_df) > 0) {
        component_ids_by_dmr <- vector("list", length(dmrs))
        for (i in seq_len(nrow(components_df))) {
            idxs <- components_df$indices[[i]]
            component_id <- as.character(components_df$component_id[[i]])
            for (idx in idxs) {
                component_ids_by_dmr[[idx]] <- c(component_ids_by_dmr[[idx]], component_id)
            }
        }
        S4Vectors::mcols(dmrs)$component_ids <- vapply(component_ids_by_dmr, function(ids) {
            ids <- unique(ids)
            if (length(ids) == 0) {
                NA_character_
            } else {
                paste(ids, collapse = ",")
            }
        }, character(1))
    }
    if (find_components && nrow(interactions_df) > 0) {
        interactions_df$component_id <- membership_to_component[interactions_df$index1]
    }
    # Serialize list-valued component fields only for tabular export; retain the
    # structured objects in the returned results.
    if (!is.null(output_prefix)) {
        .writeTabularOutputAtomic(
            interactions_df,
            paste0(output_prefix, ".dmr_interactions.tsv")
        )
        .writeTabularOutputAtomic(
            .serializeDMRIntComps(components_df),
            paste0(output_prefix, ".dmr_components.tsv")
        )
    }
    list(
        interactions = interactions_df,
        components = components_df,
        dmrs = if (input_is_df) .convertToDataFrame(dmrs) else dmrs
    )
}
