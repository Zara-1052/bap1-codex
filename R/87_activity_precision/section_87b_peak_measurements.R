# 87_activity_precision/section_87b_peak_measurements.R
# Can the same peak support a DNA comparison conditional on independent control pools?
# Unit: one control H3K27ac peak with an ATAC midpoint and all three DNA bands.
# Inputs: 81d support, 81e chromatin signals and 45a pool order.
# Outputs: 87_activity_precision/measurements/peaks.rds and
#          tables/{peak_roles,peak_example}.tsv
# Working directory: research/R
# Rscript 87_activity_precision/section_87b_peak_measurements.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/date_measurements.R")
dir.create(activity_tables,recursive=TRUE,showWarnings=FALSE)
dir.create(activity_inputs,recursive=TRUE,showWarnings=FALSE)
panel <- read_panel_map()
masks <- panel_masks()
libraries <- read.delim("45_acquisition/tables/libraries.tsv")
meta <- activity_libraries()
stopifnot(identical(masks$row,panel$row),all(libraries$offset==0:15))
data.table::setDTthreads(1L)

# 1. Use every eligible element before applying large-change labels.
# Record the full list of IDs and the positions used to recover each
# of the original band profiles. IDs, row numbers and refs must agree.
sites <- panel[masks$main, ]
i <- match(sites$id,panel$id)
stopifnot(all(sites$panel=="element"),all(sites$ref==panel$row[i]),
          all(sites$row==sites$ref),!anyDuplicated(sites$ref),!anyNA(i))
marks <- panel_marks("full")
stopifnot(identical(marks$row,panel$row))
whole <- read_chromatin(marks[i, ],meta)
strata <- transmute(sites,logwidth=log_values(width,"e"),prom,island,
                    npeak=log_values(active25,"1p"),natac=log_values(n_atac,"1p"))
print(head(sites[c("chrom","start","end","ref","center","n_atac","prom","island")]))
print(table(sites$distal))

# 2. Each batch has two pool differences. Use their genotype means
# and also the full adult comparison. The released percentages were
# stored and averaged in single precision at this stage.
pools <- list(T=0:3,batch1=c(0L,2L),batch2=c(1L,3L))
roles <- bind_rows(lapply(1:2,function(held) {
  outcome <- pools[[held+1L]]
  adjust <- pools[[4L-held]]
  stopifnot(!length(intersect(outcome,adjust)))
  data.frame(held,role=rep(c("adult outcome","baseline P12","baseline adult"),c(4L,2L,2L)),
             libraries[1L+c(outcome+8L,outcome+12L,adjust,adjust+8L), ])
}))
print(roles)
write_precise(roles,file.path(activity_tables,"peak_roles.tsv"))
pool_average <- function(d,cols) {
  total <- Reduce(function(a,b) float32(a+b),d[cols])
  float32(total/length(cols))
}
values <- controls <- list()
for (zone in band_labels) {
  d <- panel_dna(zone)[i, ]
  stopifnot(all(d$row==sites$row),all(d$nref>0))
  strata[[paste0(zone,"_cpg")]] <- log_values(d$nref,"1p")
  strata[[paste0(zone,"_gc")]] <- (d$nG+d$nC)/d$width
  strata[[paste0(zone,"_observed")]] <- d$nCG/d$nref
  strata[[paste0(zone,"_visible")]] <- d$readable/d$width
  for (k in c("CAC","CC"))
    values[[paste(k,zone,sep="_")]] <- float32(d[[paste0(k,"_mut")]]-d[[paste0(k,"_ctrl")]])
  for (label in names(pools)) {
    suffix <- pools[[label]]
    ctrl <- pool_average(d,paste0("T",8L+suffix))
    mut <- pool_average(d,paste0("T",12L+suffix))
    values[[paste(label,zone,sep="_")]] <- float32(mut-ctrl)
    if (label=="T") next
    batch <- sub("^batch","",label)
    for (age in c("P","B")) for (k in c("T","H")) {
      offset <- if (age=="P") 0L else 8L
      nm <- paste(paste0(age,batch),k,zone,sep="_")
      level <- pool_average(d,paste0(k,offset+suffix))
      controls[[nm]] <- level
      if (k=="T") controls[[paste0(nm,"2")]] <- float32(level^2)
    }
  }
}

# 3. Core minus outer asks whether the change is stronger at the
# center of a peak than in its own 3–12.5 kb surroundings.
for (k in c("CAC","CC","T","batch1","batch2"))
  values[[paste0(k,"_shape")]] <- float32(values[[paste0(k,"_core")]]-values[[paste0(k,"_outer")]])
outcomes <- as.data.frame(values)
adjust <- as.data.frame(controls)
print(head(outcomes[c("T_core","T_outer","T_shape","batch1_shape","batch2_shape")]))
write_precise(head(data.frame(sites[c("id","ref")],outcomes,adjust),10L),file.path(activity_tables,"peak_example.tsv"))
saveRDS(list(sites=sites,blocks=whole,outcomes=outcomes,controls=strata,other_age=adjust),
        file.path(activity_inputs,"peaks.rds"))
cat(nrow(sites),"peaks and",ncol(adjust),"separate control fields saved in",activity_inputs,"\n")
