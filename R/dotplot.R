#' Draw sequence dotplot
#'
#' Draws a sequence dotplot with forward and reverse complement matching. The
#' first sequence is represented on the x-axis unless `longer_as_x` is TRUE.
#' Case is ignored, and N counts as a mismatch to every base including N.
#'
#' @param s1 the first sequence.
#' @param s2 the second sequence.
#' @param width the width of the window for comparing matches.
#' @param step the step size to move the window forward.
#' @param n_mismatches the allowed number of mismatches within window.
#' @param geom the geom used to draw the dots.
#' @param longer_as_x if TRUE, the longer sequence will be represented on the
#'  x-axis. If FALSE, the first sequence will be represented on the x-axis.
#' @param threads the number of threads to use. Windows only supports one, so
#'  larger values give a warning there and run on a single thread.
#'
#' @return ggplot2::ggplot object containing the sequence dotplot
#' @export
#'
#' @examples
seqdotplot <- function(
    s1, s2,
    width = 10, step = 1, n_mismatches = 0,
    geom = c("auto", "point", "tile"),
    longer_as_x = FALSE,
    match_reverse = TRUE,
    threads = getOption("mc.cores", 1L)
) {
    check_count(width, "width", min = 1)
    check_count(step, "step", min = 1)
    check_count(n_mismatches, "n_mismatches", min = 0)
    check_count(threads, "threads", min = 1)
    stopifnot(n_mismatches < width)
    geom <- match.arg(geom)
    threads <- usable_threads(threads)

    xlab <- deparse(substitute(s1))
    ylab <- deparse(substitute(s2))

    # ignore case, which often only marks soft-masked repeats
    s1 <- toupper(as_single_sequence(s1, "s1"))
    s2 <- toupper(as_single_sequence(s2, "s2"))

    # s1 is drawn on x and s2 on y, so swap the sequences along with their labels
    if (longer_as_x && nchar(s2) > nchar(s1)) {
        temp <- s1
        s1 <- s2
        s2 <- temp

        temp <- xlab
        xlab <- ylab
        ylab <- temp
    }
    s1_longer <- nchar(s1) > nchar(s2)

    # a multiple of step, so that every chunk starts on the step grid
    chunk_width <- ceiling(1000 / step) * step
    # chunks overlap by width - 1 so that windows spanning a boundary are kept
    str_break <- function(str) {
        starts <- seq(1, nchar(str), chunk_width)
        substring(str, starts, starts + chunk_width + width - 2)
    }

    if (threads == 1 || (nchar(s1) <= chunk_width && nchar(s2) <= chunk_width)) {
        # if single threaded or both strings are short
        dotplot_data_fwd <- compute_dotplot_data(s1, s2, width, step, n_mismatches) |>
            dplyr::mutate(orientation = "forward")
        if (match_reverse) {
            s2 <- s2 |>
                Biostrings::DNAString() |>
                Biostrings::reverseComplement() |>
                as.character()
            dotplot_data_rev <- compute_dotplot_data(s1, s2, width, step, n_mismatches) |>
                dplyr::mutate(y = nchar(s2) - width - .data$y) |>
                dplyr::mutate(orientation = "reverse")
            dotplot_data <- dplyr::bind_rows(dotplot_data_fwd, dotplot_data_rev) |>
                dplyr::arrange(.data$x)
        } else {
            dotplot_data <- dotplot_data_fwd
        }

    } else {
        # otherwise, chunk the longer string and compute dotplot data in parallel
        compute_chunk <- function(s1, s2, width, step, n_mismatches) {
            compute_dotplot_data(s1, s2, width, step, n_mismatches)
        }

        # chunk along the longer string
        chunked_str <- str_break(if (s1_longer) s1 else s2)

        # compute dotplot data for forward matches
        dotplot_data_fwd <- parallel::mclapply(
            chunked_str,
            compute_chunk,
            # args
            s2 = if (s1_longer) s2 else s1,
            width = width,
            step = step,
            n_mismatches = n_mismatches,
            mc.cores = threads
        )

        dotplot_data_fwd <- purrr::map2(
            dotplot_data_fwd,
            seq_along(dotplot_data_fwd),
            function(df, i) {
                df$x <- df$x + (i-1) * chunk_width
                df
            }
        )

        dotplot_data_fwd <- dplyr::bind_rows(dotplot_data_fwd) |>
            dplyr::mutate(orientation = "forward")

        if (match_reverse) {
            # compute dotplot data for reverse complement matches
            s2 <- s2 |>
                Biostrings::DNAString() |>
                Biostrings::reverseComplement() |>
                as.character()

            # chunk along the longer string
            chunked_str <- str_break(if (s1_longer) s1 else s2)

            dotplot_data_rev <- parallel::mclapply(
                chunked_str,
                compute_chunk,
                # args
                s2 = if (s1_longer) s2 else s1,
                width = width,
                step = step,
                n_mismatches = n_mismatches,
                mc.cores = threads
            )

            dotplot_data_rev <- purrr::map2(
                dotplot_data_rev,
                seq_along(dotplot_data_rev),
                function(df, i) {
                    df$x <- df$x + (i-1) * chunk_width
                    df
                }
            )

            # s2 was reverse complemented, so convert its positions back to the
            # original strand. It is on y if s1 was chunked, otherwise on x.
            dotplot_data_rev <- dplyr::bind_rows(dotplot_data_rev)
            if (s1_longer) {
                dotplot_data_rev$y <- nchar(s2) - width - dotplot_data_rev$y
            } else {
                dotplot_data_rev$x <- nchar(s2) - width - dotplot_data_rev$x
            }
            dotplot_data_rev <- dotplot_data_rev |>
                dplyr::mutate(orientation = "reverse")

            dotplot_data <- dplyr::bind_rows(dotplot_data_fwd, dotplot_data_rev) |>
            dplyr::arrange(.data$x)
        } else {
            dotplot_data <- dotplot_data_fwd
        }

        # the chunked string was computed as x, so if that was s2 swap back
        if (!s1_longer) {
            dotplot_data <- dotplot_data |>
                dplyr::rename(x = "y", y = "x") |>
                dplyr::arrange(.data$x)
        }
    }

    if (geom == "auto") {
        if (nchar(s1) > 2000 || nchar(s2) > 2000) {
            geom <- "point"
        } else {
            geom <- "tile"
        }
    }

    p <- ggplot2::ggplot(dotplot_data, ggplot2::aes(x = .data$x, y = .data$y, col = .data$orientation))

    if (geom == "point") {
        p <- p + ggplot2::geom_point(shape = 15, size = 0.1)
    } else if (geom == "tile") {
        p <- p + ggplot2::geom_tile()
    }

    if (match_reverse) {
        p + ggplot2::scale_x_continuous(expand = c(0, 0), position = "top") +
            ggplot2::scale_y_reverse(expand = c(0, 0)) +
            ggplot2::theme_classic() +
            ggplot2::scale_colour_manual(values = c("forward" = "black", "reverse" = "red")) +
            ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size=3))) +
            ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black", fill=NA)) +
            ggplot2::xlab(xlab) +
            ggplot2::ylab(ylab)
    } else {
        p + ggplot2::scale_x_continuous(expand = c(0, 0), position = "top") +
            ggplot2::scale_y_reverse(expand = c(0, 0)) +
            ggplot2::theme_classic() +
            ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size=3))) +
            ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black", fill=NA)) +
            ggplot2::xlab(xlab) +
            ggplot2::ylab(ylab)
    }
}

# error unless x is a single whole number of at least min
check_count <- function(x, name, min) {
    valid <- is.numeric(x) && length(x) == 1 && is.finite(x) &&
        x == round(x) && x >= min
    if (!valid) {
        stop("`", name, "` must be a single whole number >= ", min, call. = FALSE)
    }
}

# convert x to a string, erroring unless it holds exactly one non-empty sequence
as_single_sequence <- function(x, name) {
    x <- unname(as.character(x))
    if (length(x) != 1 || is.na(x) || !nzchar(x)) {
        stop("`", name, "` must be a single non-empty sequence", call. = FALSE)
    }
    x
}

is_windows <- function() {
    .Platform$OS.type == "windows"
}

# parallel::mclapply() relies on forking, which Windows does not support
usable_threads <- function(threads) {
    if (threads > 1 && is_windows()) {
        warning("multiple threads are not supported on Windows, using 1", call. = FALSE)
        return(1)
    }
    threads
}
