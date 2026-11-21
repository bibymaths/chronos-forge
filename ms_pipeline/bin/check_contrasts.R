# check_contrasts.R — shared contrasts.csv reader/validator, sourced by
# msstats_compare.R and msstatsptm_compare.R (base R only).
#
# Every row must satisfy: Name == "<num_time>_vs_<den_time>", where num_time /
# den_time are the time tokens (last "_"-separated token) of Numerator /
# Denominator. This keeps the downstream contrast label (Name) consistent with
# the conditions actually compared.

read_checked_contrasts <- function(path) {
  df <- read.csv(path, colClasses = "character")
  need <- setdiff(c("Name", "Numerator", "Denominator"), colnames(df))
  if (length(need) > 0) {
    stop("contrasts file is missing column(s): ", paste(need, collapse = ", "))
  }
  time_token <- function(x) {
    parts <- strsplit(x, "_", fixed = TRUE)[[1]]
    if (length(parts) == 0) "" else parts[length(parts)]
  }
  for (i in seq_len(nrow(df))) {
    sides <- strsplit(df$Name[i], "_vs_", fixed = TRUE)[[1]]
    tokens <- c(time_token(df$Numerator[i]), time_token(df$Denominator[i]))
    if (length(sides) != 2L || !identical(sides, tokens)) {
      stop("contrasts row ", i, ": Name '", df$Name[i],
           "' does not match the time tokens of Numerator/Denominator ('",
           df$Numerator[i], "' -> ", tokens[1], ", '", df$Denominator[i], "' -> ",
           tokens[2], "); expected Name '", tokens[1], "_vs_", tokens[2], "'")
    }
  }
  df
}
