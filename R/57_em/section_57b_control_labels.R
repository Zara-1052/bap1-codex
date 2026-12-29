# 57_em/section_57b_control_labels.R
# Can we reassign a strand measurement to a normal trajectory using controls alone?
# Unit: one of the 211,420 sampled dyads and its 500 bp tile.
# Inputs: randomly drawn sites from 56a, 45a tiles and library assignments.
# Outputs: 57_em/tables/reference_labels.tsv.gz
# Working directory: research/R
# Rscript 57_em/section_57b_control_labels.R

source("45_acquisition/trajectories.R")
source("shared/precision.R")
samples <- read.delim("45_acquisition/tables/libraries.tsv")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
table_path <- "57_em/tables/reference_labels.tsv.gz"
panel <- readRDS("56_direction/tables/em_panel.rds")
request <- read.delim("56_direction/tables/sites.tsv.gz")
targets <- data.frame(chrom=panel$chrom,base=panel$pos0+1L,
                      tail=as.integer(panel$tail),background=as.integer(panel$background))
stopifnot(identical(targets$chrom,request$chrom),all(targets$base==request$base),
          !anyDuplicated(request),identical(samples$offset,0:15))
controls <- samples[samples$condition=="control", ]
columns <- paste0("total",controls$offset)
print(controls)

# 1. Keep positions outside the regulatory grid as well. A background
# draw can include one of these sites even when the wide mask is false.
control_labels <- function(chr) {
  x <- targets[targets$chrom==chr, ]
  tiles <- read_500(chr)
  start <- (x$base-1L)%/%500L*500L
  i <- match(start,tiles$start)
  bad <- which(is.na(i) | !tiles$clean[i] | tiles$n[i]<5L)
  if (length(bad)) stop("Missing or ineligible tile for ",chr," ",x$base[bad[1]])
  stopifnot(!anyDuplicated(tiles$start),all(tiles$chrom[i]==chr))
  y <- as.data.frame(tiles)[i,c("n","wide",columns)]
  cat(chr,nrow(x),"sites,",sum(!y$wide),"outside wide mask\n")
  data.frame(y,x,row.names=NULL)
}
parts <- parallel::mclapply(unique(targets$chrom),control_labels,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(parts[[bad[1]]])
control <- do.call(rbind,parts)
stopifnot(identical(control$chrom,targets$chrom),all(control$base==targets$base))

# 2. In screen 12, P12 control suffix 1 and adult control batch 2
# define the normal shift. Measurement uses adult batch 1. These
# checks require only the pool means and coordinates, not the enzyme scores.
shift <- with(control,(total9+total11)/2-(total0+total2)/2)
gain <- with(control,tail==1 & wide & shift>=20)
loss <- with(control,tail==1 & wide & shift<= -20)
stable <- with(control,background==1 & wide & abs(shift)<=5)
print(table(control$wide,control$tail,control$background))
print(head(control[gain, ]))
cat("Screen 12",sum(gain),"gains,",sum(loss),"losses,",sum(stable),"stable\n")
write_precise(control,table_path)
cat("Saved",nrow(control),"control labels to",table_path,"\n")
