# 45_acquisition/section_45b_age_changes.R
# Is normal gain or loss more attenuated after Bap1 deletion?
# Unit: a clean, occupied 500 bp tile, assigned using control pools only.
# Inputs: 45a windows and sample offsets.
# Outputs: 45_acquisition/tables/{age_roles.tsv,trajectory_chrom.tsv.gz,trajectory_totals.rds}.
# Working directory: research/R
# Rscript 45_acquisition/section_45b_age_changes.R

source("45_acquisition/trajectories.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
pools <- read.delim(file.path(tables,"libraries.tsv"))
autosomes <- paste0("chr",1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)

# 1. The two discovery controls per stage never enter evaluation on the
# same split. Every pool will have two appearances in the evaluation role.
roles <- list()
for (e in 1:2) for (a in 1:2) {
  groups <- age_roles(e,a,pools)
  ids <- c(groups$screen,as.vector(t(groups$test)))
  roles[[paste(e,a)]] <- data.frame(early=e,late=a,pools[ids, ],
    role=rep(c("discovery","evaluation"),c(4,8)),row.names=NULL)
}
map <- dplyr::bind_rows(roles)
stopifnot(all(table(map$sample_id[map$role=="evaluation"])==2L))
print(head(map,12))
write_precise(map,file.path(tables,"age_roles.tsv"))

# 2. Examine chromosome 19. A positive screen is an increase over normal
# development. The interaction subtracts the control age change from the
# mutant age change in the other pools, in percentage points.
tiles <- read_500("chr19")
clean <- tiles[tiles$clean, ]
score <- trajectory_values(clean,1,1,pools)
first_gain <- which(clean$n >= 5 & score$screen >= 20)[1]
print(clean[first_gain,c("chrom","start","end","n","s30_11")])
print(score[first_gain,c("screen_early","screen_adult","screen","total_normal",
                         "total_mut_age","total_interaction","total_P12","total_adult")])

# 3. Keep sums and counts by chromosome for each definition. The main
# screen uses at least five CpGs and a 20-point gain or loss. Additional
# comparisons use 10 or 30 points, and control-only low segments from 44.
analyse_chr <- function(chr) {
  x <- read_500(chr)
  x <- x[x$clean, ]
  pieces <- list()
  for (e in 1:2) for (a in 1:2) {
    values <- trajectory_values(x,e,a,pools)
    groups <- trajectory_sets(x,values,e,a)
    pieces[[paste(e,a)]] <- chromosome_totals(x,values,e,a,groups)
    cat(chr,e,a,"selected",sum(groups$primary$gain20),"gains and",sum(groups$primary$loss20),"losses\n")
  }
  dplyr::bind_rows(pieces)
}
summary <- parallel::mclapply(autosomes,analyse_chr,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(summary,is.data.frame,TRUE))
if (length(failed)) stop(autosomes[failed[1]]," ",summary[[failed[1]]])
totals <- dplyr::bind_rows(summary)
stopifnot(!anyDuplicated(totals[c("chrom","early","late","panel","group","unit")]))
saveRDS(totals,file.path(tables,"trajectory_totals.rds"))
write_precise(totals,file.path(tables,"trajectory_chrom.tsv.gz"))
cat(nrow(totals),"chromosome-specific sums in",tables,"\n")
