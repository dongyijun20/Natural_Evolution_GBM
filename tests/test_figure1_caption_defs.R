lines <- readLines("code_figure/Figure1.R")
use <- grep("caption_mes <- sprintf", lines)
stopifnot(length(use) == 1L)
before <- lines[seq_len(use[[1]] - 1L)]
stopifnot(any(grepl("^n_pairs\\s*<-", before)))
fmt_start <- which(grepl("^fmt_p\\s*<-\\s*function", before))
stopifnot(length(fmt_start) >= 1L)
fmt_start <- max(fmt_start)
rest <- before[fmt_start:length(before)]
end_rel <- which(rest == "}")[1]
stopifnot(!is.na(end_rel))
fmt_src <- paste(rest[seq_len(end_rel)], collapse = "\n")
eval(parse(text = fmt_src))
stopifnot(identical(fmt_p(NA_real_), "p = NA"))
stopifnot(identical(fmt_p(0), "p < 2.2e-16"))
stopifnot(identical(fmt_p(1e-4), "p = 1.00e-04"))
stopifnot(identical(fmt_p(0.04), "p = 0.04"))
n_assign <- before[grepl("^n_pairs\\s*<-", before)]
stopifnot(length(n_assign) == 1L)
stopifnot(grepl("dplyr::n_distinct\\(df_scores\\$patient\\)", n_assign))
cat("figure1 caption definitions ok\n")
