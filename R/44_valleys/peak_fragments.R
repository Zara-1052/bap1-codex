# 44_valleys/peak_fragments.R
# A subpopulation of peaks can carry several overlapping measurements.
# Read each summit, then extract one CPM value for each library and window.
filters <- c("proper","q30","unique","short","nucleosomal","long")
windows <- c(core=401L,near=1001L,flank=3000L)

# The outer count includes the near window. Remove those inner counts
# before normalizing, leaving the two arms at 501 to 2,000 bp.
peak_rates <- function(samples,sites,chosen,method) {
  values <- array(NA_real_,c(length(chosen),3L,nrow(samples)),
                  dimnames=list(NULL,names(windows),samples$sample))
  for (j in seq_len(nrow(samples))) {
    counts <- readRDS(samples$count_file[j])
    for (field in c("panel","row","chrom","center"))
      stopifnot(all(counts[[field]]==sites[[field]]))
    columns <- paste0(method,"_",c(200,500,2000))
    n <- as.matrix(counts[chosen,columns])
    stopifnot(all(n[,1]<=n[,2] & n[,2]<=n[,3]),samples[[method]][j]>0)
    n[,3] <- n[,3]-n[,2]
    values[,,j] <- n*(1e6/samples[[method]][j])
  }
  values
}

# Recover the two disjoint sets of summits selected by each assignment.
# Keep zero-weight positions when estimating the weighted means.
summit_comparisons <- function(sites,tables) {
  all_weights <- readRDS(file.path(tables,"conditional_weights.rds"))
  map <- readRDS(file.path(tables,"fate_assignments.rds"))
  keep <- all_weights$subset=="early_only" &
          all_weights$model %in% c("observed","DNA","DNA_Ub","all_changes")
  w <- all_weights[keep, ]
  sets <- split(w,paste(w$early,w$late,w$model))
  for (z in sets) {
    i <- z$x_index+1L
    state <- map[map$early==z$early[1] & map$late==z$late[1] & map$cut==30, ]
    stopifnot(all(sites$panel[i]=="ring"),!anyDuplicated(i),all(state$center==sites$center),
              all(state$state[i] %in% c("retained_part","no_remnant")),
              all(sites$ring_direction[i[z$gain_weight>0]]=="gain"),
              all(sites$ring_direction[i[z$below_weight>0]]=="other"),
              abs(sum(z$gain_weight)-1)<1e-10,abs(sum(z$below_weight)-1)<1e-10)
  }
  sets
}
