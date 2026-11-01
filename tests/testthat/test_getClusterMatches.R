cl <- list(A = ex_pfm[1], B = ex_pfm[2:3], C = ex_pfm[4:5])

test_that("countClusterMatches returnes expected values", {
    counts <- countClusterMatches(cl, ar_er_seq)
    expect_true(is(counts, "integer"))
    expect_equal(names(counts), c("A", "B", "C"))
    expect_equal(countClusterMatches(cl[0], ar_er_seq), integer(0))

    expect_error(
        countClusterMatches(ex_pfm, ar_er_seq), "Clusters must be.+"
    )

    expect_error(
        countClusterMatches(list("cat"), ar_er_seq), "Clusters must be.+"
    )

})

test_that("getClusterMatches returns expected values", {
    res <- getClusterMatches(cl, ar_er_seq)
    expect_true(is(res, "SplitDataFrameList"))
    expect_true(all(vapply(res, is, integer(1), "DataFrame")))
    expect_equal(names(res), c("A", "B", "C"))
    expect_equal(getClusterMatches(cl[0], ar_er_seq), list())

    names(ar_er_seq) <- paste("Seq", seq_along(ar_er_seq))
    best <- getClusterMatches(cl, ar_er_seq, best_only = TRUE)
    expect_true(is(best, "SplitDataFrameList"))
    expect_true(is(best$A$seq, "character"))

    expect_error(
        getClusterMatches(list("cat"), ar_er_seq), "Clusters must be.+"
    )

    empty <- suppressMessages(getClusterMatches(cl, ar_er_seq[0]))
    expect_true(all(vapply(empty, nrow, integer(1)) == 0))

})
