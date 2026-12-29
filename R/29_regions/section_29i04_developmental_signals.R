# 29_regions/section_29i04_developmental_signals.R
# How do public H3K27me3 trajectories and laboratory responses differ at the same intervals?
# Unit    a summit, on one or both sides, at up to seven distances
# Inputs  29i03 public and laboratory tile matrices, sample pairs and chromosome-specific reference medians
# Outputs 29_regions/tables/derived/ one full-precision table per distance plus the row key and support totals
# From research/R in mariner_env run
# Rscript 29_regions/section_29i04_developmental_signals.R

library(data.table)
setDTthreads(1L)
source("29_regions/regional_measurements.R")
out <- file.path(regional_root,"derived")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- region_index()
data <- region_data(d,c(public_signals,lab_tracks))
medians <- reference_vector(d)

# 29i04.1  Follow P7 and P21 IP-to-input enrichment at the central 5 kb ----
# A library's signal is relative to its own median. The 0.1 offset
# enters after division by that median. Use separate input units
# for the IP pairs that actually have separate input measurements.
center <- pool_tiles(data,"center")
local <- relative_chip(center,medians)
before <- input_units(local,"P7","corrected")
after <- input_units(local,"P21","corrected")
example <- data.table(landmark=d$landmark,eligible=center$valid,P7=ordered_mean(before),P21=ordered_mean(after))
example[,change:=P21-P7]
print(example[1:5])
print(head(before))

# 29i04.2  Keep right-minus-left separate from center-versus-flank ----
# For public marks the gap is flank minus center. For laboratory
# marks the focal response is center minus flank. Left and right
# are genomic directions, irrespective of the nearby gene strand.
per_side <- function(panel) {
  public <- public_signals_by_age(panel,medians)
  lab <- lab_signals_by_age(panel)
  result <- cbind(public,lab)
  stopifnot(!anyDuplicated(names(result)),!any(is.infinite(as.matrix(result))))
  result
}
prefix_columns <- function(x,prefix) setnames(copy(x),paste0(prefix,names(x)))
central <- per_side(center)
stopifnot(identical(central$P21mP7,example$change))
summary <- list()
for (zone in ranges$region) {
  combined <- pool_tiles(data,zone)
  both <- if (zone=="center") central else per_side(combined)
  values <- prefix_columns(both,paste0(zone,"_"))
  if (zone %in% c("zero","center")) {
    n_left <- n_right <- NA_integer_
  } else {
    r <- pool_tiles(data,zone,"right")
    l <- pool_tiles(data,zone,"left")
    right <- per_side(r)
    left <- per_side(l)
    n_left <- sum(l$valid)
    n_right <- sum(r$valid)
    side <- as.data.table(as.matrix(right)-as.matrix(left))
    gap <- as.matrix(both)-as.matrix(central)
    lab <- !startsWith(colnames(gap),"P")
    gap[,lab] <- -gap[,lab]
    colnames(gap) <- paste0(zone,ifelse(lab,"_focal_","_gap_"),colnames(gap))
    values <- cbind(values,prefix_columns(right,paste0(zone,"_right_")),
                   prefix_columns(left,paste0(zone,"_left_")),prefix_columns(side,paste0(zone,"_side_")),
                   as.data.table(gap))
  }
  stopifnot(!anyDuplicated(names(values)),nrow(values)==nrow(d))
  saveRDS(values,file.path(out,paste0(zone,".rds")))
  summary[[zone]] <- data.table(n=nrow(values),fields=ncol(values),valid=sum(combined$valid),
                               left=n_left,right=n_right)
  cat(zone,ncol(values),"measurement fields\n")
}
coverage <- rbindlist(summary,idcol="region")
print(coverage)
write_precise(coverage,file.path(regional_root,"regional_fields.tsv"))

# 29i04.3  Recheck the older definition before interpreting new distances ----
# Both releases evaluate the center and the paired outer flanks.
# The original regional grid stored the unnormalized side averages
# as float32, which can leave very small differences after pooling.
old <- readRDS(file.path(public_root,"external_me3.rds"))
old <- old[match(d$landmark,landmark)]
stopifnot(identical(old$landmark,d$landmark))
for (zone in c("center","outer")) {
  suffix <- if (zone=="center") "L" else "flank"
  levels <- readRDS(file.path(out,paste0(zone,".rds")))
  for (age in ages) {
    previous <- old[[paste(age,suffix,"pair",sep="_")]]
    current <- levels[[paste(zone,age,sep="_")]]
    stopifnot(identical(is.na(current),is.na(previous)),
        all(abs(current-previous)<=1e-6+1e-5*abs(previous),na.rm=TRUE))
  }
}
cat("Saved",sum(coverage$fields),"regional measures plus",ncol(d),"key fields in",out,"\n")
