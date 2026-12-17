random_seq <- function(n) {
    paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
}

rev_comp <- function(s) {
    as.character(Biostrings::reverseComplement(Biostrings::DNAString(s)))
}

# sorted x/y positions of the matches in one orientation
hits <- function(p, orientation) {
    d <- p$data[p$data$orientation == orientation, c("x", "y")]
    d <- d[order(d$x, d$y), ]
    data.frame(x = as.numeric(d$x), y = as.numeric(d$y))
}
