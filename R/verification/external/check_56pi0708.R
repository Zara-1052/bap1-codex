# Rscript verification/external/check_56pi0708.R
source("56_pilot/allocation_changes.R")
source("verification/external/direction_checks.R")
stage <- "pilot_allocation"
cells <- readRDS(file.path(pilot_folder,"allocation_cells.rds"))
sites <- cells$support[allocation_key]
sites$screen <- as.integer(sites$screen)
sites$size <- cells$support$n_sites
sites$sha <- vapply(seq_len(nrow(sites)),function(i) {
  z <- cells$results[[i]]$data
  stopifnot(length(z$site)==sites$size[i])
  if (sites$class_name[i]=="adjusted") direction_hash(z$site-1L) else direction_hash(z$site-1L,z$sign)
},"")
expected <- read_tsv(file.path(direction_checks,stage,"sites.tsv"))
checks <- list(sites=compare_tables(sites,expected,"pilot allocation sites",allocation_key))
checks$issues <- direction_file("pilot_allocation_issues",stage,allocation_key,folder=pilot_folder)
# Require integer counts to agree exactly. Cross-implementation
# convergence of the logistic score is tested at the original GLM
# threshold, 1e-7 on its estimates and intervals. Direct fractions
# and motif weights come from products and sums, allow 1e-9.
raw <- "pilot_allocation_by_split"
summary <- "pilot_allocation"
for (name in c(raw,summary)) {
  key <- if (name==raw) c(allocation_key,"term") else c(setdiff(allocation_key,"screen"),"term","summary")
  a <- read_tsv(file.path(pilot_folder,paste0(name,".tsv.gz")))
  b <- read_parquet(file.path(direction_checks,stage,paste0(name,".parquet")))
  if (name==raw) b$screen <- as.integer(b$screen)
  model <- function(z) z$class_name=="log2_odds"
  integer_terms <- c("n","n_motifs","matched_mass")
  fields <- if (name==raw) c("observed","n_discordant") else c("value","lo","hi","split_low","split_high")
  for (glm in c(TRUE,FALSE)) {
    test <- paste(name,if (glm) "adjusted" else "direct")
    checks[[test]] <- compare_tables(a[model(a)==glm,],b[model(b)==glm,],test,key,fields,if (glm) 1e-7 else 1e-9)
  }
  treatment <- if (name==raw) "observed" else c("value","split_low","split_high")
  join <- dplyr::inner_join(a,b,by=key,suffix=c("_r","_py"),relationship="one-to-one")
  stopifnot(nrow(join)==nrow(a))
  for (tag in fields) {
    r <- join[[paste0(tag,"_r")]]
    p <- join[[paste0(tag,"_py")]]
    if (tag %in% treatment) {
      k <- join$term %in% integer_terms
      stopifnot(all(r[k]==p[k]))
    }
    i <- which(sign(r)!=sign(p))
    if (length(i)) print(head(data.frame(join[i,key],tag,r=r[i],p=p[i])))
    stopifnot(!length(i))
  }
}
save_comparison(do.call(rbind,checks),"verification/external/56pi0708.tsv")
