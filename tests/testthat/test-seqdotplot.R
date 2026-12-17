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
