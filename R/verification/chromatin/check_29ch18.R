source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
reference <- "../reviews/opus_audit/chromhmm/results"
out <- "29_chromhmm/tables"
verify <- file.path(dirname(reference),"verify/results")
# Check each point against the source's rounded estimates. Then
# rederive both displayed traces from the original per-sample
# position means. A check of the plot includes all 4,000 coordinates.
source_points <- old("state_genotype_scale.tsv")[region=="deeptools_windows" &
       panel %in% c("1I","1L","2C","4E","4F","4J")]
points <- new("display/plot_scale_points.tsv")
values <- dcast(points,panel~definition,value.var="estimate")
compare_printed("29ch18_target",values,source_points[,.(panel,lab_pooled,depth_pooled)],
   "panel","%.4f",quantities=c("lab_pooled","depth_pooled"))
stopifnot(identical(values[sign(lab_pooled)!=sign(depth_pooled),panel],"1L"))
profile <- new("display/plot_matrix_profiles.tsv")
stopifnot(nrow(profile)==4000L)
for (name in c("Earlier","Later")) {
   matrix <- if (name=="Earlier") "matrix_addison_h2ak119ub_state3_bivalent.rds" else "matrix_Bullarda__h2ak119ub_state3_bivalent.rds"
   m <- readRDS(file.path(out,"heatmaps",matrix))
   for (group in c("Control","Mutant")) {
     labels <- grepl(if (group=="Control") "Ctrl" else "Mut",colnames(m$profile))
     selected <- profile[version==name & genotype==group]
     z <- m$profile[,labels]%*%rep(1/sum(labels),sum(labels))
     stopifnot(max(abs(z-selected$signal))<1e-12,identical(selected$distance,seq(-4995L,4995L,by=10L)))
   }
}
cat("Twelve effects at six cited panel labels and all four 1,000-point profiles checked\n")
