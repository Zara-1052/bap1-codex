# 81_joint_sites/section_81f_pilot_cytosines.R
# Can each male pilot pair be compared with the deep tracks at identical positions?
# Unit: a matched CAC or CC in a fixed spatial band for one pairing and assay.
# Inputs: 66d2 single-mouse sites, 81a combined positions, 81d selected intervals.
# Outputs: 81_joint_sites/pilot/chr*.rds, positions.tsv and example.tsv
# Working directory: research/R
# Rscript 81_joint_sites/section_81f_pilot_cytosines.R

source("81_joint_sites/pilot_positions.R")
panel <- read_panel_map()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
folder <- Sys.getenv("BAP1_PILOT_OUT",pilot_directory)
targets <- strsplit(Sys.getenv("BAP1_PILOT_CHROMS",paste(autosomes,collapse=",")),",",fixed=TRUE)[[1]]
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
stopifnot(all(targets %in% autosomes),!anyDuplicated(targets))

# 1. The leading zero in 02 means ctrl_3139. Mutant 2 here is
# mut_3391. The 0123 definition requires simultaneous observations
# in all four animals, for each chemistry separately.
print(lapply(pilot_pairs,function(j) pilot_ids[j]))
print(lapply(pilot_codes,function(j) context_labels[j+1L]))

# 2. Match by chromosome, context and exact position. Each chromosome
# is processed independently to bound the memory used by the tracks.
parts <- parallel::mclapply(targets,pilot_chromosome,panel=panel,folder=folder,
                           mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(targets[bad[1]]," ",parts[[bad[1]]])
positions <- dplyr::bind_rows(parts)
print(aggregate(n~method+context+pair,positions,sum))
write_precise(positions,file.path(folder,"positions.tsv"))

# 3. Inspect the first core with two or more CAC observations in
# every pilot and the deep tracks. Counts and sums are retained
# separately. A zero count does not imply zero protection.
x <- readRDS(file.path(folder,paste0(targets[1],".rds")))
i <- which(x$context=="CAC" & x$zone=="core" & x$pair=="0123" & x$method=="emseq" & x$n>=2)
if (length(i)) {
  example <- x[x$row==x$row[i[1]] & x$zone=="core" & x$context=="CAC", ]
  example$deep_difference <- with(example,(deep_mut-deep_ctrl)/ifelse(n>0,n,NA_real_))
  print(example)
  write_precise(example,file.path(folder,"example.tsv"))
}
cat("Saved paired pilot and combined signals in",folder,"\n")
