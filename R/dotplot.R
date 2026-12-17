#' Draw sequence dotplot
#'
#' Compares every window of one sequence against every window of another and
#' draws a dot where they match, on either the forward or the reverse complement
#' strand.
#'
#' @param s1,s2 The DNA sequences to compare. Each a single non-empty string, or an
#'   object that `as.character()` converts to one, such as a
#'   [Biostrings::DNAString]. `s1` is drawn on the x-axis and `s2` on the y-axis
#'   unless `longer_as_x` swaps them. The axes are labelled with the expressions
#'   passed as arguments.
#' @param width A whole number >= 1. The window size in bases.
#' @param step A whole number >= 1. The distance in bases between the starts of
#'   successive windows, in both sequences.
#' @param n_mismatches A whole number >= 0 and less than `width`. The most
#'   mismatches allowed in a matching window.
#' @param geom A string. `"point"` draws small fixed-size points and `"tile"`
#'   draws tiles that scale with the plot. `"auto"`, the default, uses points if
#'   either sequence is longer than 2000 bases and tiles otherwise.
#' @param longer_as_x A logical scalar. If `TRUE`, the longer sequence is drawn
#'   on the x-axis. If `FALSE`, the default, `s1` is.
#' @param match_reverse A logical scalar. If `TRUE`, the default, matches to the
#'   reverse complement are also drawn, in red.
#' @param threads A whole number >= 1. The number of threads to use. Windows only
#'   supports one, so larger values give a warning there and run on a single
#'   thread.
#'
#' @return A [ggplot2::ggplot] object. Its data has one row per match, with the
#'   0-based window start positions `x` and `y`, and `orientation`, either
#'   `"forward"` or `"reverse"`. Reverse matches are positioned on the original
#'   strand of both sequences.
#'
#' @details Sequences may contain any letter in [Biostrings::DNA_ALPHABET], and
#'   anything else is an error. RNA must be converted to DNA first.
#'
#'   Case is ignored. N counts as a mismatch to every base, including
#'   another N. If either sequence is shorter than `width`, the plot is empty
#'   and a warning is given.
#'
#' @examples
#' set.seed(1)
#' bases <- sample(c("A", "C", "G", "T"), 300, replace = TRUE)
#' original <- paste(bases, collapse = "")
#' seqdotplot(original, original)
#'
#' # an inversion of bases 101 to 200 appears as a reverse match
#' complement <- c(A = "T", C = "G", G = "C", T = "A")
#' bases[101:200] <- rev(complement[bases[101:200]])
#' inverted <- paste(bases, collapse = "")
#' seqdotplot(original, inverted)
#'
#' @export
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
    check_flag(longer_as_x, "longer_as_x")
    check_flag(match_reverse, "match_reverse")
    if (n_mismatches >= width) {
        stop("`n_mismatches` must be less than `width`", call. = FALSE)
    }
    geom <- match.arg(geom)
    threads <- usable_threads(threads)

    xlab <- deparse(substitute(s1))
    ylab <- deparse(substitute(s2))

    # ignore case, which often only marks soft-masked repeats
    s1 <- toupper(as_single_sequence(s1, "s1"))
    s2 <- toupper(as_single_sequence(s2, "s2"))
    check_dna(s1, "s1")
    check_dna(s2, "s2")
    if (min(nchar(s1), nchar(s2)) < width) {
        warning(
            "a sequence is shorter than `width`, so there are no windows to compare",
            call. = FALSE
        )
    }

    # s1 is drawn on x and s2 on y, so swap the sequences along with their labels
    if (longer_as_x && nchar(s2) > nchar(s1)) {
        temp <- s1
        s1 <- s2
        s2 <- temp

        temp <- xlab
        xlab <- ylab
        ylab <- temp
    }

    dotplot_data <- find_matches(s1, s2, width, step, n_mismatches, threads) |>
        dplyr::mutate(orientation = "forward")

    if (match_reverse) {
        # a window at y on the reverse complement of s2 starts at
        # nchar(s2) - width - y on s2 itself
        reverse_data <- s1 |>
            find_matches(reverse_complement(s2), width, step, n_mismatches, threads) |>
            dplyr::mutate(y = nchar(s2) - width - .data$y) |>
            dplyr::mutate(orientation = "reverse")
        dotplot_data <- dplyr::bind_rows(dotplot_data, reverse_data)
    }
    dotplot_data <- dplyr::arrange(dotplot_data, .data$x)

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
        p <- p + ggplot2::geom_tile(ggplot2::aes(fill = .data$orientation))
    }

    p +
        ggplot2::scale_x_continuous(expand = c(0, 0), position = "top") +
        ggplot2::scale_y_reverse(expand = c(0, 0)) +
        ggplot2::scale_colour_manual(
            values = c("forward" = "black", "reverse" = "red"),
            aesthetics = c("colour", "fill")
        ) +
        ggplot2::theme_classic() +
        ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3))) +
        ggplot2::theme(panel.border = ggplot2::element_rect(colour = "black", fill = NA)) +
        ggplot2::xlab(xlab) +
        ggplot2::ylab(ylab)
}

# 0-based start positions of matching windows, as x in s1 and y in s2
find_matches <- function(s1, s2, width, step, n_mismatches, threads) {
    # work is split along s1, so make that the longer sequence
    if (nchar(s2) > nchar(s1)) {
        matches <- find_matches(s2, s1, width, step, n_mismatches, threads)
        return(data.frame(x = matches$y, y = matches$x))
    }

    # a multiple of step, so that every chunk starts on the step grid
    chunk_width <- ceiling(1000 / step) * step
    if (threads == 1 || nchar(s1) <= chunk_width) {
        return(compute_dotplot_data(s1, s2, width, step, n_mismatches))
    }

    chunk_starts <- seq(0, nchar(s1) - 1, by = chunk_width)
    chunk_matches <- parallel::mclapply(
        chunk_starts,
        function(start) {
            # overlap the next chunk by width - 1 bases to keep the windows
            # spanning the boundary
            chunk <- substr(s1, start + 1, start + chunk_width + width - 1)
            matches <- compute_dotplot_data(chunk, s2, width, step, n_mismatches)
            matches$x <- matches$x + start
            matches
        },
        mc.cores = threads
    )
    check_workers(chunk_matches)
    dplyr::bind_rows(chunk_matches)
}

reverse_complement <- function(s) {
    s |>
        Biostrings::DNAString() |>
        Biostrings::reverseComplement() |>
        as.character()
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

# error if any chunk is missing, as the plot would silently lack its matches
check_workers <- function(chunk_matches) {
    failed <- !vapply(chunk_matches, is.data.frame, logical(1))
    if (!any(failed)) {
        return(invisible())
    }

    first <- chunk_matches[[which(failed)[1]]]
    # a killed worker returns NULL rather than an error
    reason <- if (is.null(first)) {
        "a worker process was killed, possibly by running out of memory"
    } else {
        conditionMessage(attr(first, "condition"))
    }
    stop("parallel matching failed: ", reason, ". Try fewer `threads`.", call. = FALSE)
}

# error unless the uppercase string x contains only DNA letters
check_dna <- function(x, name) {
    invalid <- setdiff(strsplit(x, "")[[1]], Biostrings::DNA_ALPHABET)
    if (length(invalid) > 0) {
        stop(
            "`", name, "` contains invalid characters: ",
            paste(invalid, collapse = " "),
            if ("U" %in% invalid) ". Convert RNA to DNA first",
            call. = FALSE
        )
    }
}

check_flag <- function(x, name) {
    if (!isTRUE(x) && !isFALSE(x)) {
        stop("`", name, "` must be TRUE or FALSE", call. = FALSE)
    }
}
