# 94_claims/matching_text.R
# Character-level matching statistic used by the historical wording check.
# A long repeated character sequence should not determine the starting
# location of a match. In strings of at least 200 characters, omit symbols
# occurring more than floor(length / 100) + 1 times from the initial lookup.
index_sentence <- function(text) {
  code <- utf8ToInt(text)
  at <- split(seq_along(code), code)
  if (length(code) >= 200) at <- at[lengths(at) <= length(code) %/% 100L + 1L]
  list(code = code, at = at)
}

# Find the longest contiguous match of the two indicated spans. In a tie
# prefer the earliest start in the statement, then the earliest start in
# the sentence. Extend through common characters once the seed is fixed.
longest_run <- function(a, b, from_a, to_a, from_b, to_b) {
  start_a <- from_a
  start_b <- from_b
  size <- 0L
  previous <- integer(to_b + 1L)
  for (i in from_a:to_a) {
    at <- b$at[[a$key[i]]]
    possible <- at[at >= from_b & at <= to_b]
    current <- integer(to_b + 1L)
    if (length(possible)) {
      length_here <- previous[possible] + 1L
      current[possible + 1L] <- length_here
      best <- which.max(length_here)
      if (length_here[best] > size) {
        size <- length_here[best]
        start_a <- i - size + 1L
        start_b <- possible[best] - size + 1L
      }
    }
    previous <- current
  }
  while (start_a > from_a && start_b > from_b && a$code[start_a - 1L] == b$code[start_b - 1L]) {
    start_a <- start_a - 1L
    start_b <- start_b - 1L
    size <- size + 1L
  }
  while (start_a + size <= to_a && start_b + size <= to_b &&
         a$code[start_a + size] == b$code[start_b + size]) size <- size + 1L
  c(first = start_a, second = start_b, size = size)
}

# Recurse to the left and right of the chosen contiguous match. Each
# character contributes at most once to the similarity numerator.
matching_characters <- function(a, b, from_a = 1L, to_a = length(a$code),
                                from_b = 1L, to_b = length(b$code)) {
  if (from_a > to_a || from_b > to_b) return(0L)
  match <- longest_run(a, b, from_a, to_a, from_b, to_b)
  i <- match[[1]]
  j <- match[[2]]
  n <- match[[3]]
  if (!n) return(0L)
  before <- matching_characters(a, b, from_a, i - 1L, from_b, j - 1L)
  after <- matching_characters(a, b, i + n, to_a, j + n, to_b)
  before + n + after
}
