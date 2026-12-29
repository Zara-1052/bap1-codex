# 94_claims/publication_links.R
# Recover the link checks on each dated manuscript. Resolve local paths
# in the stored tree. No external target is contacted.
source("94_claims/archive.R")
link_patterns <- c(
  initial = "!?\\[[^\\]]*\\]\\(([^)\\s]+)\\)",
  reviewer = "\\]\\(([^)\\s]+)\\)",
  revised = "!?\\[(?:[^\\[\\]]|\\[[^\\]]*\\])*\\]\\(([^()\\s]+(?:\\([^()]*\\))?[^()\\s]*)\\)",
  final = "\\]\\(([^)]+)\\)")
relative_target <- function(file, path) {
  if (!nzchar(path)) return(file)
  pieces <- strsplit(file.path(dirname(file), path), "/", fixed = TRUE)[[1]]
  resolved <- character()
  for (part in pieces) {
    if (part %in% c("", ".")) next
    if (part == "..") resolved <- head(resolved, -1L) else resolved <- c(resolved, part)
  }
  paste(resolved, collapse = "/")
}
# The revised documentation check ignored code blocks and disambiguated
# repeated section titles. The first audit used a simpler heading slug.
prose_mask <- function(text) {
  fence <- startsWith(trimws(text, which = "left"), "```")
  !fence & cumsum(fence) %% 2L == 0
}
heading_labels <- function(text, extended) {
  if (!extended) {
    heads <- sub("^#+\\s+", "", grep("^#+\\s+", text, value = TRUE, perl = TRUE), perl = TRUE)
    labels <- gsub("[^\\p{L}\\p{N}_ -]", "", tolower(trimws(heads)), perl = TRUE)
    return(gsub(" ", "-", labels, fixed = TRUE))
  }
  text <- text[prose_mask(text)]
  heads <- grep("^#{1,6}\\s+", text, value = TRUE, perl = TRUE)
  heads <- sub("^#{1,6}\\s+(.*?)\\s*#*\\s*$", "\\1", heads, perl = TRUE)
  heads <- gsub("`", "", heads, fixed = TRUE)
  heads <- gsub("\\[([^\\]]*)\\]\\([^)]*\\)", "\\1", heads, perl = TRUE)
  stems <- gsub("[^\\p{L}\\p{N}_ -]", "", tolower(trimws(heads)), perl = TRUE)
  stems <- gsub(" ", "-", stems, fixed = TRUE)
  number <- ave(seq_along(stems), stems, FUN = seq_along) - 1L
  labels <- ifelse(number > 0, paste0(stems, "-", number), stems)
  anchors <- regmatches(text, gregexpr('<a\\s+(?:name|id)="[^"]+"', text, perl = TRUE))
  c(labels, sub('^.*="([^"]+)"$', "\\1", unlist(anchors)))
}
document_targets <- function(file, prefix, method, tree) {
  text <- archive_lines(prefix, file)
  extended <- method == "revised"
  if (extended) text[!prose_mask(text)] <- ""
  pattern <- link_patterns[[method]]
  matches <- regmatches(text, gregexpr(pattern, text, perl = TRUE))
  indices <- rep(seq_along(text), lengths(matches))
  targets <- sub(pattern, "\\1", unlist(matches), perl = TRUE)
  details <- lapply(seq_along(indices), function(i) {
    target <- targets[i]
    origin <- data.frame(file, line = indices[i], target)
    if (grepl("^(https?|mailto):", target)) {
      return(cbind(origin, status = if (method == "initial") "external_not_checked" else "external",
                   resolved = "not fetched"))
    }
    path <- sub("#.*", "", target)
    anchor <- if (grepl("#", target, fixed = TRUE)) sub("^[^#]*#", "", target) else ""
    location <- relative_target(file, path)
    resolved <- file.path(research_root, location)
    status <- if (location %in% tree) "ok" else "MISSING"
    if (status == "ok" && nzchar(anchor) && method != "reviewer") {
      if (endsWith(location, ".md")) {
        headings <- heading_labels(archive_lines(prefix, location), extended)
        if (!anchor %in% headings) {
          status <- if (extended) "BAD-ANCHOR" else "ANCHOR_MISSING"
        } else if (extended) status <- "ok-anchor"
        resolved <- paste0(resolved, "#", anchor)
      } else if (extended) status <- "anchor-on-non-md"
    }
    cbind(origin, status, resolved)
  })
  do.call(rbind, details)
}
check_documents <- function(prefix, method, files) {
  tree <- git_read(c("ls-tree", "-r", "-t", "--name-only", original_version(prefix)))
  links <- lapply(files, document_targets, prefix = prefix, method = method, tree = tree)
  do.call(rbind, links)
}
