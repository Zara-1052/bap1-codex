# Compare individual lag preferences before averaging them by
# distance, using an isolated copy of the historical grid code and
# the successful program reading the retained contacts.
source("verification/contacts/compare.R")
source("shared/formats.R")
reticulate::source_python("verification/contacts/replay_29n.py")
folder <- private_neighbors(normalizePath(".."),Sys.getenv("BAP1_WORK","/data2/codex/work"),
                             Sys.getenv("BAP1_REPOS","/data2/codex/repos"))
observed <- readRDS("29_contacts/tables/neighbor_choices.rds")
source <- source_preferences()
stopifnot(identical(names(observed),names(source)))
checks <- list()
for (name in names(source)) {
  x <- observed[[name]]
  y <- source[[name]]
  y$strong <- y$usable & y$replicated & abs(y$observed)>=1/3
  columns <- lapply(names(y),function(field) {
    a <- x[[field]]
    b <- y[[field]]
    stopifnot(identical(dim(a),dim(b)),!anyNA(a),!anyNA(b))
    error <- abs(a-b)
    data.table(map=name,field,n=length(a),different=sum(a!=b),max_abs=max(error),
               first=if (any(error>0)) which(error>0)[1] else NA_integer_)
  })
  checks[[name]] <- rbindlist(columns)
}
summary <- rbindlist(checks)
print(summary[,.(n=sum(n),different=sum(different),max_abs=max(max_abs)),by=field])
write_precise(summary,"verification/contacts/29n02.tsv")
if (any(summary$different)) {
  print(summary[different>0][1])
  stop("Inspect first changed preference or eligibility")
}
