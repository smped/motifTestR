#' @title Find matches from a PWM cluster within an XStringSet
#'
#' @description
#' Find matches from a PWM cluster within a set of sequences
#'
#' @details
#' This function extends \link{getPwmMatches} by returning a single set of
#' results for set of clustered motifs.
#' This can help remove some of the redundancy in results returned for highly
#' similar PWMs, such as those in the GATA3 family.
#'
#' Taking a set of sequences as an XStringSet, find all matches above the
#' supplied score (i.e. threshold) for a list of Position Weight Matrices
#' (PWMs), which have been clustered together as highly-related motifs.
#' By default, matches are performed using the PWMs as provided and the reverse
#' complement, however this can easily be disabled by setting `rc = FALSE`.
#'
#' The function relies heavily on \link[Biostrings]{matchPWM} and
#' \link[IRanges]{Views} for speed.
#'
#' Where overlapping matches are found for the PWMs within a cluster, only a
#' single match is returned.
#' The motif with the highest relative score (score / maxScore(PWM)) is selected.
#'
#' When choosing to return the best match (`best_only = TRUE`), only the match
#' with the highest relative score is returned for each sequence.
#' Should there be tied scores, the best match can be chosen as either the first,
#' last, most central, all tied matches, or choosing one at random (the default).
#'
#' @param cl A list of Position Weight Matrices, universalmotifs, with each
#' element representing clusters of related matrices
#' @param stringset An XStringSet
#' @param rc logical(1) Also find matches using the reverse complement of PWMs
#' in the cluster
#' @param min_score The minimum score to return a match
#' @param pvalue,qvalue thresholds for returning amatch when using either as the
#' threshold type
#' @param threshold_type See \link[universalmotif]{scan_sequences}. Defaults to
#' "logodds" for approximate compatiblity with earlier versions
#' @param best_only logical(1) Only return the best match
#' @param break_ties Method for breaking ties when only returning the best match
#' Ignored when all matches are returned (the default)
#' @param mc.cores Passed as `nthreads` to  \link[universalmotif]{scan_sequences}
#' @param calc.pvals See \link[universalmotif]{scan_sequences}
#' @param ... Passed to See \link[universalmotif]{scan_sequences}
#'
#' @return
#' Output from getClusterMatches will be a SplitDataFrameList with columns:
#' `seq`, `score`, `direction`, `start`, `end`, `from_centre`, `seq_width`,
#' `motif` and `match`.
#' If setting the threshold_type to be `pvalue` or `qvalue` these colusmn will
#' also be returned
#'
#' The first three columns describe the sequence with matches, the score of
#' the match and whether the match was found using the forward or reverse PWM.
#' The columns `start`, `end` and `width` describe the where the match was found
#' in the sequence, whilst `from_centre` defines the distance between the centre
#' of the match and the centre of the sequence being queried.
#' The motif column denotes which individual motif was found to match in this
#' position, again noting that when matches overlap, only the one with the
#' highest relative score is returned.
#' The final column contains the matching fragment of the sequence as an
#' `XStringSet`.
#'
#' Output from countClusterMatches will be a simple integer vector the same
#' length as the number of clusters
#'
#' @examples
#' # Load example PFMs
#' data("ex_pfm")
#' # Cluster using default settings
#' cl_ids <- clusterMotifs(ex_pfm)
#' ex_cl <- split(ex_pfm, cl_ids)
#' # Add optional names
#' names(ex_cl) <- vapply(ex_cl, \(x) paste(names(x), collapse = "/"), character(1))
#'
#' # Load example sequences
#' data("ar_er_seq")
#' # Get all matches for each cluster
#' getClusterMatches(ex_cl, ar_er_seq)
#' # Or Just count them
#' countClusterMatches(ex_cl, ar_er_seq)
#' # Compare this to individual counts
#' countPwmMatches(ex_pfm, ar_er_seq)
#'
#' @importFrom methods slot is
#' @importClassesFrom universalmotif universalmotif
#' @importFrom universalmotif convert_motifs to_list to_df scan_sequences
#' @importFrom GenomicRanges findOverlaps
#' @importFrom S4Vectors subjectHits queryHits mcols mcols<-
#' @importFrom Seqinfo seqlevels seqlevels<-
#' @importFrom stats setNames
#' @export
#' @rdname getClusterMatches
getClusterMatches <- function(
        cl, stringset, rc = TRUE, min_score = "50%", pvalue = 1e-4,
        qvalue = 0.05, threshold_type = "logodds", best_only = FALSE,
        break_ties = c("all", "random", "first", "last", "central"),
        mc.cores = 1, calc.pvals = NULL, ...
) {

    stopifnot(is.list(cl))
    break_ties <- match.arg(break_ties)
    args <- c(as.list(environment()), list(...))
    args <- args[names(args) != "mc.cores"]
    nm_type <- "integer"
    sq <- seqinfo(stringset)
    if (!is.null(names(stringset))) nm_type <- "character"
    if (!length(cl)) return(list())
    out <- NULL

    ## Check the min_score
    if (!is.null(min_score)){
        if (is.character(min_score)) {
            stopifnot(grepl("%$", min_score))
            min_score <- as.numeric(gsub("%$", "", min_score)) / 100
        }
    }
    thresh <- pvalue
    if (grepl("logodds", threshold_type)) {
        thresh <- min_score
        if (is.null(calc.pvals)) calc.pvals <- FALSE
    } else {
        calc.pvals <- TRUE
    }
    if (threshold_type == "qvalue") thresh <- qvalue
    stopifnot(thresh > 0 & thresh < 1) # Would lead to silly results

    ## Clusters should be a list where each element is a list of motifs
    if (all(vapply(cl, \(x) all(vapply(x, is.matrix, logical(1))), logical(1)))) {
        ## Each element is a list of named matrices
        motif_list <- lapply(cl, \(x) lapply(x, convert_motifs) |> to_df())
        motif_list <- lapply(motif_list, \(x) { x$name <- rownames(x); x })
    } else if (all(vapply(cl, \(x) all(vapply(x, inherits, logical(1), "universalmotif")), logical(1)))) {
        ## Each element is a list of universalmotif lists
        motif_list <- lapply(cl, \(x) to_df(x))
    } else if (all(vapply(cl, inherits, logical(1), "universalmotif_df"))) {
        ## Each element is a universalmotif_df
        motif_list <- cl
    } else {
        stop("Clusters must be lists of matrices or universalmotifs")
    }
    motif_list <- dplyr::bind_rows(motif_list, .id = "cluster") |> to_list()
    cluster_map <- setNames(to_df(motif_list)$cluster, names(motif_list))
    cl_names <- unique(cluster_map)

    ## Maybe we find all matches within the complete set of matrices,
    ## then reduce the ranges within each cluster?
    matches <- scan_sequences(
        motif_list, stringset, threshold = thresh, threshold.type = threshold_type,
        RC = rc, nthreads = mc.cores, calc.pvals = calc.pvals,
        return.granges = TRUE, ...
    )
    seqlevels(matches) <- seqlevels(sq)
    keep_mcols <- c("motif", "sequence.i", "score", "match", "pvalue", "qvalue")
    mcols(matches) <- mcols(matches)[colnames(mcols(matches)) %in% keep_mcols]
    matches$cluster <- factor(cluster_map[matches$motif], cl_names)

    col_to_rank <- ifelse(grepl("value", threshold_type), threshold_type, "score")
    mcols(matches)[["by"]] <- mcols(matches)[[col_to_rank]]
    if (col_to_rank == "score") mcols(matches)[["by"]] <- -mcols(matches)[["by"]]

    matchlist <- splitAsList(matches, matches$cluster)
    matchlist[table(cluster_map)[cl_names] > 1] <- endoapply(
        matchlist[table(cluster_map)[cl_names] > 1],
        \(x) {
            ## Sort to ensure selected matches ar the highest scoring
            x <- sort(
                x, decreasing=FALSE, ignore.strand=FALSE, by = ~sequence.i + by
            )
            new_x <- reduce(x)
            ol <- findOverlaps(new_x, x)
            i <- subjectHits(ol)[!duplicated(queryHits(ol))]
            mcols(new_x) <- mcols(x)[i, ]
            new_x
        }
    )
    matchlist <- sort(matchlist)

    res_df <- as.data.frame(unname(unlist(matchlist)))
    out <- list(
        seq = as(res_df$seqnames, nm_type),
        score = res_df$score,
        direction = factor(
            c("F", "R")[as.integer(res_df$strand)], levels = c("F", "R")
        ),
        start = res_df$start,
        end = res_df$end,
        from_centre = numeric(),
        seq_width = width(stringset)[res_df$sequence.i],
        motif = res_df$motif,
        match = as(res_df$match, is(stringset)[[1]])
    )
    out$from_centre <- (out$start + out$end - out$seq_width) / 2
    if (calc.pvals) {
        out$pvalue <- res_df$pvalue
        out$qvalue <- res_df$qvalue
    }
    split(as(out, "DataFrame"), res_df$cluster)

}
#' @export
#' @rdname getClusterMatches
countClusterMatches <- function(
        cl, stringset, rc = TRUE, min_score = "50%", pvalue = 1e-4,
        qvalue = 0.05, threshold_type = "logodds", best_only = FALSE,
        break_ties = "all", mc.cores = 1, calc.pvals = NULL, ...
) {

    res <- getClusterMatches(
        cl, stringset, rc, min_score, pvalue, qvalue, threshold_type,
        best_only, break_ties, mc.cores, calc.pvals, ...
    )
    vapply(res, nrow, integer(1))

}


#' @importFrom S4Vectors DataFrame
#' @importFrom Biostrings DNAStringSet
#' @keywords internal
.emptyPwmDF <- function(nm_type){
    DataFrame(
        seq = vector(nm_type, 0),
        score = numeric(),
        direction = factor(NULL, levels = c("F", "R")),
        start = integer(),
        end = integer(),
        from_centre = numeric(),
        seq_width = integer(),
        match = DNAStringSet()
    )
}
