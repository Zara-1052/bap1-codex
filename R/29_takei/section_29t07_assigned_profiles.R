# 29_takei/section_29t07_assigned_profiles.R
# Does removing unclustered spots recover every published fraction?
# Unit is one DNA spot accepted by the authors' final allele-cluster label.
# Inputs are 29t01–03, 29t06 rule checks and the original field Parquets.
# Outputs are tables/assigned_0.rds (pooled), assigned_1.rds, assigned_2.rds,
# assigned_markers.tsv, assigned_edges.tsv and assigned_files.tsv.
# Working directory is research/R
# Rscript 29_takei/section_29t07_assigned_profiles.R

library(data.table)
setDTthreads(2L)
source("29_takei/assigned_spots.R")
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
out <- "29_takei/tables"
fields <- fread(file.path(out,"fields.tsv"))
singlets <- readRDS(file.path(out,"singlets.rds"))
loci <- readRDS(file.path(out,"loci.rds"))
bins <- readRDS(file.path(out,"bins.rds"))
grid <- profile_grid(bins)
published <- readRDS(file.path(out,"median.rds"))
fraction <- readRDS(file.path(out,"fraction.rds"))
evidence <- fread(file.path(out,"fraction_rules.tsv"))[test=="assigned"]
stopifnot(setequal(evidence$cell_type,ensemble),all(evidence$max_abs==0),
          identical(grid$cell_type,published$cell_type),identical(grid$bin_id,published$bin_id),
          identical(grid$cell_type,fraction$cell_type),identical(grid$bin_id,fraction$bin_id))

# 29t07.1  Recalculate per-cell weights after the spot exclusion ----
# The 29t06 results motivate retaining positive final allele assignments.
# Compute both strict and inclusive intensity thresholds with the same
# selected spots. Sum hits within a replicate before forming proportions.
animals <- list(NULL,NULL)
for (i in seq_len(nrow(fields))) {
  path <- file.path(study,"spots",fields$file[i])
  r <- fields$rep[i]
  f <- fields$fov[i]
  block <- assigned_field(path,singlets[rep==r & fov==f],loci,bins,nrow(grid))
  animals[[r]] <- if (is.null(animals[[r]])) block else animals[[r]]+block
}
pooled <- animals[[1L]]+animals[[2L]]
stopifnot(all(pooled[,"spots"]==published$edge_total))

# 29t07.2  Distinguish strict from inclusive thresholds using ties ----
# Each marker fraction implies an integer number of high spots. The
# same argument applies to distances below a given number of micrometres.
markers_by_type <- edges_by_type <- list()
for (cell in unname(ensemble)) {
  i <- which(grid$cell_type==cell)
  n <- pooled[i,"spots"]
  markers_by_type[[cell]] <- rbindlist(lapply(channels,function(k) {
    target <- fraction[[k]][i]*n
    stopifnot(all(abs(target-round(target))<1e-7))
    ties <- pooled[i,paste0("ties__",k)]
    strict <- pooled[i,paste0("above__",k)]-round(target)
    inclusive <- strict+ties
    data.table(cell=cell,marker=k,n=length(i),spots=sum(n),ties=sum(ties),
               strict=sum(strict==0),inclusive=sum(inclusive==0),
               max_abs_strict=max(abs(strict)),max_abs_inclusive=max(abs(inclusive)),
               strict_error=sum(abs(strict)),inclusive_error=sum(abs(inclusive)))
  }))
  edges_by_type[[cell]] <- rbindlist(lapply(distances,function(k) {
    target <- published[[paste0("edge_frac_",k)]][i]*n
    stopifnot(all(abs(target-round(target))<1e-7))
    ties <- pooled[i,paste0("equal_",k)]
    strict <- pooled[i,paste0("under_",k)]-round(target)
    inclusive <- strict+ties
    data.table(cell=cell,threshold=k,n=length(i),spots=sum(n),ties=sum(ties),
               strict=sum(strict==0),inclusive=sum(inclusive==0),
               max_abs_strict=max(abs(strict)),max_abs_inclusive=max(abs(inclusive)))
  }))
}
intensity <- rbindlist(markers_by_type)
geometry <- rbindlist(edges_by_type)
write_precise(intensity,file.path(out,"assigned_markers.tsv"))
write_precise(geometry,file.path(out,"assigned_edges.tsv"))
print(intensity[,.(total=sum(n),ties=sum(ties),strict=sum(strict),inclusive=sum(inclusive)),by=cell])
print(geometry[,.(total=sum(n),ties=sum(ties),strict=sum(strict),inclusive=sum(inclusive)),by=cell])
if (all(intensity$strict==intensity$n)) {
  rule <- "strict"
} else if (all(intensity$inclusive==intensity$n)) {
  rule <- "inclusive"
} else {
  print(intensity[strict!=n | inclusive!=n][1:5])
  stop("Neither intensity threshold recovers every published numerator")
}

# 29t07.3  Keep the replicate profiles separate alongside the pooled data ----
catalog <- list()
for (r in c(1L,2L,0L)) {
  counts <- if (r==0L) pooled else animals[[r]]
  profile <- assigned_profile(grid,counts,rule)
  path <- file.path(out,paste0("assigned_",r,".rds"))
  saveRDS(profile,path)
  catalog[[r+1L]] <- data.table(rep=r,rule=rule,rows=nrow(profile),spots=sum(profile$spots),
                                path=path,sha=sha256(path))
}
print(rbindlist(catalog))
write_precise(rbindlist(catalog),file.path(out,"assigned_files.tsv"))

