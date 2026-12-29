# Rscript verification/external/check_88m1718.R
# Compare both plotted releases, the numerical statement in synthesis,
# and the minimal R-only directory. See the source replay for original
# read-only checks and the upstream site and sum comparison files.
source("verification/external/mature_compare.R")
figures <- file.path(mature_root,"figures")
dots <- read_tsv(file.path(figures,"symbols.tsv"))
estimates <- read_tsv(file.path(figures,"estimates.tsv"))
labels <- read_tsv(file.path(figures,"labels.tsv"))
checks <- list()
for (stage in c("complete","older")) {
  old <- read_tsv(file.path(replayed,"audit",stage,"points.tsv"))
  records <- list()
  for (p in 0:1) {
    records[[length(records)+1L]] <- data.frame(panel=p,x=0:1,y=4.6)
    if (p==1L) records[[length(records)+1L]] <- data.frame(panel=p,x=0,y=0:1)
    for (i in which(estimates$panel==p)) {
      d <- estimates[i,]
      records[[length(records)+1L]] <- data.frame(panel=p,x=c(d$lo,d$hi,d$mean),y=d$height)
      selected <- dots[dots$profile==d$profile & dots$metric==d$metric,]
      if (nrow(selected)) {
        offset <- if (stage=="complete") selected$y else selected$earlier_y
        records[[length(records)+1L]] <- data.frame(panel=p,x=selected$x,y=offset)
      }
    }
  }
  checks[[stage]] <- compare_tables(do.call(rbind,records),old,stage,numeric_fields=c("x","y"),atol=2e-9)
}
stopifnot(all(labels$change[match(c("KR","Ac"),labels$arm)]==c(-1,-3)))
for (version in c("normal_gap","earlier")) {
  pdf <- file.path(figures,paste0(version,".pdf"))
  stopifnot(file.info(pdf)$size>10000,any(grepl("Pages: +1$",system2("pdfinfo",pdf,stdout=TRUE))))
}
# Rebuild the synthesis verifier's checks from individual points.
s <- read_mature("figure_samples")
stopifnot(max(abs(s$Ac-s$KR-s$core))<1e-10,max(abs(s$core-s$outer-s$D))<1e-10)
a <- aggregate(s[c("core","D")],s["profile"],mean)
value <- function(name,column) a[[column]][a$profile==name]
extent <- read_mature("extended_bounds")
brief <- data.frame(metric=c("adult M core","adult C core","adult spatial","maximum exchange","P12 spatial"),
     observed=c(value("adult_M","core"),value("adult_C","core"),value("adult_M","D")-value("adult_C","D"),
                extent$mean[extent$profile=="maximum_exchange"],value("P12_M","D")-value("P12_C","D")),
     report=c(15.54,.52,13.36,2.35,2.01))
print(brief)
stopifnot(all(abs(brief$observed-brief$report)<.006))
write_precise(brief,"verification/external/88m_statements.tsv")

# Record every changed sign, including the algebraic zero residuals
# where the slope and intercept were fitted to the same cells.
signs <- list()
tested <- 0L
for (folder in c(audit,paired)) for (path in list.files(file.path(folder,"raw"),full.names=TRUE)) {
  name <- sub("[.]parquet$","",basename(path))
  if (!file.exists(mature_file(name))) next
  old <- read_parquet(path)
  if (!all(c("mean","lo","hi") %in% names(old))) next
  x <- read_tsv(mature_file(name))
  keys <- union(names(old)[vapply(old,is.character,TRUE)],intersect(c("threshold","mature"),names(old)))
  label <- function(t) do.call(paste,c(t[keys],list(sep="|")))
  j <- match(label(x),label(old))
  stopifnot(!anyNA(j),!anyDuplicated(j))
  tested <- tested+nrow(x)
  for (field in c("mean","lo","hi")) {
    before <- old[[field]][j]
    current <- x[[field]]
    changed <- which(sign(before)!=sign(current))
    if (length(changed)) {
      z <- x[changed,]
      stopifnot(name=="younger_predictions",all(z$metric=="residual"),
            all(z$arm %in% c("KR","R_gain")),all(z$band=="core" | (z$fit=="core_outer" & z$band=="outer")),
            max(abs(c(before[changed],current[changed])))<1e-12)
      signs[[field]] <- data.frame(key=label(z),field,previous=before[changed],current=current[changed])
    }
  }
}
write_precise(do.call(rbind,signs),"verification/external/88m_zero_residuals.tsv")
cat(tested,"interval rows checked,",sum(vapply(signs,nrow,1L)),"sign changes, all fitted identities\n")

# Stage only the 15 analysis tables and the integer draw matrix.
# The isolated base-R run cannot load an R helper from this tree.
inputs <- c("extended_levels.tsv","figure_samples.tsv","figure_values.tsv","extended_changes.tsv",
     "extended_bounds.tsv","extended_sums.tsv.gz","cg_assignments.tsv.gz","cg_bounds.tsv",
     "cac_assignments.tsv.gz","cac_bounds.tsv","conditional_assignments.tsv","conditional.tsv",
     "figure_windows.rds","figure_weights.rds","figure_ids.tsv","chromosome_draws.rds")
stage <- tempfile(pattern="maturation_",tmpdir=Sys.getenv("TMPDIR"))
dir.create(file.path(stage,mature_tables),recursive=TRUE)
file <- file.path(mature_root,"section_88m18_portable_checks.R")
stopifnot(file.copy(file,file.path(stage,file)))
stopifnot(all(file.copy(file.path(mature_tables,inputs),file.path(stage,mature_tables))))
cat(length(inputs),"input files,",sum(file.size(file.path(mature_tables,inputs))),"bytes\n")
root <- getwd()
setwd(stage)
status <- system2(file.path(R.home("bin"),"Rscript"),file)
setwd(root)
stopifnot(status==0L)
save_comparison(do.call(rbind,checks),"verification/external/88m1718.tsv")
