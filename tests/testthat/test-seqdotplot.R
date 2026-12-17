test_that("single-threaded plots can be built", {
    set.seed(1)
    s <- random_seq(300)

    expect_no_error(ggplot2::ggplot_build(seqdotplot(s, s, threads = 1)))
    expect_no_error(
        ggplot2::ggplot_build(seqdotplot(s, s, match_reverse = FALSE, threads = 1))
    )
})
