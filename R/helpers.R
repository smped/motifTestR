#' @importFrom methods slot is
#' @importClassesFrom universalmotif universalmotif
#' @importFrom universalmotif create_motif convert_type
#' @keywords internal
.checkPWM <- function(motif){
    ## Convert any PPM/PCM matrices to PWM
    ## May break a few things downstream
    if (is.matrix(motif)) {
        nsites <- 100
        if (is.integer(motif)) nsites <- max(matrixStats::colSums2(motif))
        motif <- create_motif(
            motif, nsites = nsites, pseudocount = 1, type = "PPM"
        )
    }
    if (!is(motif, "universalmotif")) stop("Could not determine motif type")
    if (slot(motif, "pseudocount") == 0)
        warning("Zero pseudocounts may lead to a PWM with infinite values")
    pwm <- convert_type(motif, "PWM")
    slot(pwm, "motif")
}


#' @keywords internal
#' @importClassesFrom universalmotif universalmotif
.cleanMotifList <- function(x, nt = c("A", "C", "G", "T")) {
    if (all(vapply(x, is, logical(1), "universalmotif"))) {
        ## Add the name as the motif name, swicthing to altname where required
        n <- length(x)
        nm <- vapply(x, slot, character(1), "name")
        if (length(unique(nm)) < n) {
            message("Found non-unique values in the name slot. Trying altname")
            nm <- unlist(lapply(x, slot, "altname"))
            if (length(unique(nm)) < n) {
                msg <- "Non-unique values in the altname slot. Please resolve"
                stop(msg)
            }
        }
        x <- lapply(x, slot, "motif")
        names(x) <- nm

        # nm <- unlist(lapply(x, slot, "altname")) # Less duplication than name
        # if (all(is.na(nm))) { # Handle the case where altname is empty (NA)
        #     nm <- vapply(x, slot, character(1), "name")
        # }
        # names(x) <- nm
    }
    ## Now check everything is a matrix
    all_mat <- vapply(
        x, \(mat) all(is.matrix(mat), rownames(mat) == nt), logical(1)
    )
    stopifnot(all_mat)
    x
}

#' @keywords internal
.checkMatches <- function(matches) {
    colTypes <- c(
        score = "numeric", direction = "factor",
        start = "integer", end = "integer",
        from_centre = "numeric", seq_width = "integer", match = "DNAStringSet"
    )
    reqdCols <- c("seq", names(colTypes)) # seq can be any type
    msg <- paste(reqdCols, collapse = ",")

    if (is(matches, "DataFrame")) {
        stopifnot(all(reqdCols %in% colnames(matches)))
        types <- vapply(matches, \(x) is(x)[[1]], character(1))
        stopifnot(
            identical(types[names(colTypes)], colTypes)
        )
        if (nrow(matches)) {
            wd <- unique(matches$seq_width)
            stopifnot(length(wd) == 1) # Enforce a fixed width
        }
    } else {
        stopifnot(is(matches, "SplitDataFrameList"))
        hasCols <- vapply(
            matches, \(x) all(reqdCols %in% colnames(x)), logical(1)
        )
        if (any(!hasCols))
            stop("All objects must contain the columns: \n", msg)
        correctTypes <- vapply(
            matches,
            \(x) {
                types <- vapply(x, \(cols) is(cols)[[1]], character(1))
                identical(types[names(colTypes)], colTypes)
            }, logical(1)
        )
        if (any(!correctTypes)) stop("All columns are not of the correct type")
        wd <- vapply(matches, \(x) length(unique(x$seq_width)), integer(1))
        if (any(wd > 1)) stop("All sequences must be of identical width")
    }

    invisible(TRUE)
}

#' @keywords internal
.makeBmBins <- function(matches, binwidth, abs){

    ## Set sequence weights for multiple matches
    reps <- table(as.character(matches$seq)) # Counts reps
    matches$weight <- as.numeric(1 / reps[as.character(matches$seq)]) # 1 / reps

    ## Make the bins
    width <- max(matches$seq_width) # Now enforced to be fixed width
    stopifnot(binwidth < width)
    if (abs) {
        ## Set the dist from centre to be +ve only
        matches$from_centre <- abs(matches$from_centre)
        all_breaks <- c(seq(0, width / 2, by = binwidth), width / 2)
        seq_per_bin <- vapply(
            all_breaks, \(x) sum(matches$seq_width >= x), integer(1)
        )
    } else {
        ## To define bins, make sure the central bin is around zero and that
        ## bins extends symetrically from this point to the widest sequence
        pos_breaks <- c(
            ## Ensure the upper limit is included, even if it leaves a smaller bin
            seq(binwidth / 2, width / 2, by = binwidth), width / 2
        )
        all_breaks <- c(-1 * pos_breaks, pos_breaks)
        pos_bins <- vapply(
            pos_breaks, \(x) sum(matches$seq_width >= x), integer(1)
        )
        seq_per_bin <- c(pos_bins, pos_bins)
    }

    ## Cut into bins
    all_breaks <- unique(sort(all_breaks))
    matches$bin <- cut(matches$from_centre, breaks = all_breaks, include.lowest = TRUE)
    matches
}


