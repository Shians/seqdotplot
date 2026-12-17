test_that("single-threaded plots can be built", {
    set.seed(1)
    s <- random_seq(300)

    expect_no_error(ggplot2::ggplot_build(seqdotplot(s, s, threads = 1)))
    expect_no_error(
        ggplot2::ggplot_build(seqdotplot(s, s, match_reverse = FALSE, threads = 1))
    )
})

# A 200 bp query, and a 3 kb target holding its reverse complement at 500. With
# 20 bp windows the match runs from (500, 180) to (680, 0) in target, query.
planted_reverse <- function() {
    query <- random_seq(200)
    list(
        target = paste0(random_seq(500), rev_comp(query), random_seq(2300)),
        query = paste0(query, random_seq(800)),
        expected = data.frame(x = as.numeric(500:680), y = as.numeric(180:0))
    )
}

test_that("reverse matches are placed at the start of their window", {
    skip_on_os("windows")
    set.seed(1)
    s <- planted_reverse()

    p <- seqdotplot(s$query, s$target, width = 20, longer_as_x = TRUE, threads = 2)
    expect_equal(hits(p, "reverse"), s$expected)
})

test_that("reverse matches are flipped along the reverse complemented sequence", {
    skip_on_os("windows")
    set.seed(1)
    s <- planted_reverse()

    for (threads in 1:2) {
        p <- seqdotplot(s$target, s$query, width = 20, threads = threads)
        expect_equal(hits(p, "reverse"), s$expected)
    }
})

test_that("matches spanning chunk boundaries are kept", {
    skip_on_os("windows")
    set.seed(1)
    s <- random_seq(3000)

    fwd <- hits(seqdotplot(s, s, threads = 2), "forward")
    expect_equal(fwd$x[fwd$x == fwd$y], 0:2990)
    expect_false(anyDuplicated(fwd) > 0)
})

test_that("step positions are continuous across chunks", {
    skip_on_os("windows")
    set.seed(1)
    s <- random_seq(3000)

    fwd <- hits(seqdotplot(s, s, step = 3, threads = 2), "forward")
    expect_equal(fwd$x[fwd$x == fwd$y], seq(0, 2990, by = 3))
})

test_that("sequences are drawn on the axis carrying their label", {
    skip_on_os("windows")
    set.seed(1)
    s <- planted_reverse()
    target <- s$target
    query <- s$query
    swapped <- data.frame(x = rev(s$expected$y), y = rev(s$expected$x))

    for (threads in 1:2) {
        p <- seqdotplot(query, target, width = 20, threads = threads)
        expect_equal(c(p$labels$x, p$labels$y), c("query", "target"))
        expect_equal(hits(p, "reverse"), swapped)

        p <- seqdotplot(query, target, width = 20, longer_as_x = TRUE, threads = threads)
        expect_equal(c(p$labels$x, p$labels$y), c("target", "query"))
        expect_equal(hits(p, "reverse"), s$expected)
    }
})

test_that("thread count does not change the result", {
    skip_on_os("windows")
    set.seed(1)
    a <- random_seq(2500)
    b <- random_seq(1300)

    for (s in list(list(a, b), list(b, a), list(a, a))) {
        for (step in c(1, 3)) {
            single <- seqdotplot(s[[1]], s[[2]], width = 6, step = step, n_mismatches = 1, threads = 1)
            multi <- seqdotplot(s[[1]], s[[2]], width = 6, step = step, n_mismatches = 1, threads = 2)
            for (orientation in c("forward", "reverse")) {
                expect_gt(nrow(hits(single, orientation)), 0)
                expect_equal(hits(multi, orientation), hits(single, orientation))
            }
        }
    }
})

test_that("case is ignored", {
    set.seed(1)
    s <- random_seq(300)

    upper <- seqdotplot(s, s, threads = 1)
    mixed <- seqdotplot(tolower(s), s, threads = 1)
    for (orientation in c("forward", "reverse")) {
        expect_equal(hits(mixed, orientation), hits(upper, orientation))
    }
})

test_that("N does not match N", {
    set.seed(1)
    left <- random_seq(100)
    right <- random_seq(100)
    s <- paste0(left, strrep("N", 50), right)

    fwd <- hits(seqdotplot(s, s, threads = 1), "forward")
    # only the windows clear of the gap match themselves
    expect_equal(fwd$x[fwd$x == fwd$y], c(0:90, 150:240))

    # a single N uses up one allowed mismatch
    s <- paste0(left, "N", right)
    fwd <- hits(seqdotplot(s, s, n_mismatches = 1, threads = 1), "forward")
    expect_equal(fwd$x[fwd$x == fwd$y], 0:191)
})

test_that("invalid numeric arguments are rejected", {
    s <- "ACGTACGTACGTACGT"

    expect_error(seqdotplot(s, s, n_mismatches = -1), "`n_mismatches` must be")
    expect_error(seqdotplot(s, s, n_mismatches = 10), "`n_mismatches` must be less than `width`")
    expect_error(seqdotplot(s, s, width = 0), "`width` must be")
    expect_error(seqdotplot(s, s, width = 2.5), "`width` must be")
    expect_error(seqdotplot(s, s, threads = NA), "`threads` must be")
    expect_error(seqdotplot(s, s, step = c(1, 2)), "`step` must be")
    # checked last, as it never returned before validation was added
    expect_error(seqdotplot(s, s, step = 0), "`step` must be")
})

test_that("inputs must be single sequences", {
    s <- "ACGTACGTACGTACGT"

    expect_error(seqdotplot(c(s, s), s), "`s1` must be")
    expect_error(seqdotplot(s, NA), "`s2` must be")
    expect_error(seqdotplot("", s), "`s1` must be")
    expect_error(seqdotplot(Biostrings::DNAStringSet(c(s, s)), s), "`s1` must be")

    # Biostrings objects holding one sequence are still accepted
    plain <- hits(seqdotplot(s, s, threads = 1), "forward")
    dna <- Biostrings::DNAString(s)
    set <- Biostrings::DNAStringSet(c(a = s))
    expect_equal(hits(seqdotplot(dna, set, threads = 1), "forward"), plain)
})

test_that("sequences shorter than the window give an empty plot", {
    expect_warning(
        p <- seqdotplot("ACGT", "ACGTACGTACGT", threads = 1),
        "shorter than `width`"
    )
    expect_equal(nrow(p$data), 0)
    expect_no_error(ggplot2::ggplot_build(p))
})

test_that("Windows falls back to a single thread", {
    local_mocked_bindings(is_windows = function() TRUE)
    set.seed(1)
    s <- random_seq(1500)

    expect_warning(p <- seqdotplot(s, s, threads = 2), "not supported on Windows")
    expect_equal(p$data, seqdotplot(s, s, threads = 1)$data)
})

test_that("matches agree with a direct comparison of every window", {
    set.seed(1)
    a <- random_seq(80)
    b <- random_seq(60)
    width <- 8
    windows <- function(s) {
        starts <- seq_len(nchar(s) - width + 1)
        strsplit(substring(s, starts, starts + width - 1), "")
    }

    for (n_mismatches in c(0, 3, 7)) {
        is_match <- outer(
            windows(a), windows(b),
            Vectorize(function(x, y) sum(x != y) <= n_mismatches)
        )
        expected <- which(is_match, arr.ind = TRUE) - 1
        expected <- expected[order(expected[, 1], expected[, 2]), , drop = FALSE]

        p <- seqdotplot(a, b, width = width, n_mismatches = n_mismatches, threads = 1)
        fwd <- hits(p, "forward")
        expect_equal(fwd$x, as.numeric(expected[, 1]))
        expect_equal(fwd$y, as.numeric(expected[, 2]))
    }
})

test_that("forward matches are black with or without reverse matches", {
    set.seed(1)
    s <- random_seq(300)

    for (geom in c("point", "tile")) {
        for (match_reverse in c(TRUE, FALSE)) {
            p <- seqdotplot(s, s, geom = geom, match_reverse = match_reverse, threads = 1)
            colours <- ggplot2::layer_data(p)$colour
            expect_equal(unique(colours[p$data$orientation == "forward"]), "black")
        }
    }
})

test_that("tiles are filled with the colour of their orientation", {
    set.seed(1)
    s <- random_seq(300)

    p <- seqdotplot(s, rev_comp(s), geom = "tile", threads = 1)
    tiles <- ggplot2::layer_data(p)
    expect_setequal(tiles$fill, c("black", "red"))
    expect_equal(tiles$fill, tiles$colour)
})

test_that("failed workers give an error instead of an incomplete plot", {
    skip_on_os("windows")
    set.seed(1)
    s <- random_seq(3000)

    # mclapply also gives its own warnings
    local_mocked_bindings(compute_dotplot_data = function(...) stop("worker problem"))
    expect_error(
        suppressWarnings(seqdotplot(s, s, threads = 2)),
        "parallel matching failed: worker problem"
    )

    # kill only the worker that handles the second chunk
    main_process <- Sys.getpid()
    second_chunk <- substr(s, 1001, 1020)
    local_mocked_bindings(compute_dotplot_data = function(s1, ...) {
        if (startsWith(s1, second_chunk) && Sys.getpid() != main_process) {
            tools::pskill(Sys.getpid(), tools::SIGKILL)
        }
        data.frame(x = 0, y = 0)
    })
    expect_error(
        suppressWarnings(seqdotplot(s, s, threads = 2)),
        "a worker process was killed"
    )
})

test_that("sequences must contain only DNA letters", {
    s <- "ACGTACGTACGTACGT"

    expect_error(seqdotplot("ACGTXXJACGT", s), "`s1` contains invalid characters: X J$")
    expect_error(seqdotplot(s, "ACGTXXJACGT"), "`s2` contains invalid characters: X J$")
    expect_error(
        seqdotplot(s, "ACGUACGUACGU", match_reverse = FALSE),
        "`s2` contains invalid characters: U. Convert RNA to DNA first"
    )

    # ambiguity codes, gaps and lowercase are valid
    expect_no_error(seqdotplot("ACGTMRWSYKVHDBN-acgt", s))
})

test_that("logical arguments must be TRUE or FALSE", {
    s <- "ACGTACGTACGTACGT"

    expect_error(seqdotplot(s, s, match_reverse = NA), "`match_reverse` must be TRUE or FALSE")
    expect_error(seqdotplot(s, s, longer_as_x = "a"), "`longer_as_x` must be TRUE or FALSE")
})

test_that("matches are correct for every window size and step", {
    set.seed(1)
    random_bases <- function(n) {
        sample(c("A", "C", "G", "T", "N"), n, replace = TRUE, prob = c(8, 8, 2, 2, 1))
    }
    a <- random_bases(420)
    b <- random_bases(350)
    mismatch <- outer(a, b, function(x, y) x != y | x == "N")

    # 255 and 256 are either side of the limit of the smallest counter, and steps
    # 4 and 5 are either side of the switch between matching methods
    for (width in c(1, 10, 255, 256)) {
        x <- seq(0, length(a) - width)
        y <- seq(0, length(b) - width)
        counts <- matrix(0, length(x), length(y))
        for (i in seq_len(width)) {
            counts <- counts + mismatch[x + i, y + i]
        }
        n_mismatches <- min(floor(quantile(counts, 0.1)), width - 1)

        for (step in c(1, 3, 4, 5)) {
            is_match <- counts <= n_mismatches &
                outer(x %% step == 0, y %% step == 0)
            expected <- which(is_match, arr.ind = TRUE) - 1
            expected <- expected[order(expected[, 1], expected[, 2]), ]

            p <- seqdotplot(
                paste(a, collapse = ""), paste(b, collapse = ""),
                width = width, step = step, n_mismatches = n_mismatches, threads = 1
            )
            fwd <- hits(p, "forward")
            expect_equal(fwd$x, as.numeric(expected[, 1]))
            expect_equal(fwd$y, as.numeric(expected[, 2]))
        }
    }
})
