# 25_ring1b/section_25ah_independent_reference.R
# Can the same RING1B response be detected with references chosen outside the tested pair?
# Unit    One RING1B full peak and its H2AK119ub summit class.
# Inputs  25x3 direct counts, 25ae peak coordinates, K119ub laboratory summits.
# Outputs 25_ring1b/tables/support/ independent tests and summit-coordinate sensitivity.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25ah_independent_reference.R

library(data.table)
setDTthreads(1L)
source("25_ring1b/peak_responses.R")
root <- "25_ring1b/tables"
out <- file.path(root,"support")
input <- readRDS(file.path(root,"measurements.rds"))
peaks <- readRDS(file.path(out,"peak_effects.rds"))
file <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                  "mariner_hi-c/peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
ub <- fread(file,na.strings=c("","NA"))
stopifnot(identical(peaks$key,input$peaks$peak))
ub[,direction:=call_by_fdr(FDR,Fold)]
ub[,midpoint:=(Summit_Start+Summit_End)%/%2L]
print(ub[is.na(midpoint),.N,by=Peak_Chr])

# 25ah.1  Reverse the direction of the summit-to-peak question ----
# Use H2AK119ub summit centres inside each RING1B full interval.
# Both interval and summit coordinates were one-based in the lab
# files. The historical verifier subtracted one from the interval
# start but kept the one-based summit value in its zero-based lookup.
# Retain that version and move the summit to the correct base too.
assign_direction <- function(offset) {
  labels <- rep("none",nrow(peaks))
  counts <- matrix(0L,nrow(peaks),3L,dimnames=list(NULL,c("other","loss","gain")))
  for (chr in unique(peaks$Peak_Chr)) {
    rows <- which(peaks$Peak_Chr==chr)
    left <- peaks$Peak_Start[rows]-1L
    end <- peaks$Peak_End[rows]
    for (state in colnames(counts)) {
      point <- sort(ub[Peak_Chr==chr & direction==state & !is.na(midpoint),midpoint]-offset)
      n <- findInterval(end-1L,point)-findInterval(left-1L,point)
      counts[rows,state] <- n
      # Where several centres qualify, gains take precedence over
      # losses and losses take precedence over other tested sites.
      labels[rows[n>0L]] <- state
    }
  }
  list(label=labels,n=counts)
}
classes <- list(historical=assign_direction(0L),corrected=assign_direction(1L))
differences <- data.table(peak=peaks$key,historical=classes$historical$label,
                          corrected=classes$corrected$label,
                          n_before=rowSums(classes$historical$n),n_after=rowSums(classes$corrected$n))
print(table(differences$historical,differences$corrected))
write_precise(differences[historical!=corrected | n_before!=n_after],file.path(out,"ub_reassignment.tsv"))

# 25ah.2  Use other libraries for stratification ----
# Unlike 25af, this review normalized by the sum of peak counts.
# Use the April pair for August intensity strata, and the August
# mean for April. Estimate the median shift using sites without
# a differential H2AK119ub summit, independent of the RING1B call.
tests <- copy(named_pairs)
tests[1:4,pair:=paste(pair,paste0(num,"-",den))]
effects <- projection <- profiles <- list()
for (method in names(input$bam)) {
  counts <- input$bam[[method]]
  lc <- log_cpm(counts,colSums(counts))
  mean6 <- rowMeans(lc[,first_six])
  august <- decile(mean6)
  april <- decile((lc[,"ctrl4"]+lc[,"mut4"])/2)
  for (version in names(classes)) {
    label <- classes[[version]]$label
    reference <- label %in% c("other","none")
    changes <- pair_changes(lc,april,reference,tests)
    axis <- remove_shift(lc[,"mut4"]-lc[,"ctrl4"],august,reference)
    changes[,4] <- axis
    test_id <- paste(method,version)
    profiles[[test_id]] <- list(change=changes,april=april,august=august,reference=reference)
    effects[[test_id]] <- rbindlist(lapply(colnames(changes),function(name) {
      group <- data.table(version,counts=method,contrast=name)
      for (direction in c("gain","loss","other","none")) {
        selected <- label==direction
        group[,(paste0("n_",direction)):=sum(selected)]
        group[,(paste0("mean_",direction)):=mean(changes[selected,name])]
      }
      group[,gain_minus_other:=mean_gain-mean_other]
      group
    }))

    # 25ah.3  Do the individual libraries align with the held-out pair? ----
    # The reference for centering each August library now uses the
    # independent April deciles. Keep the gain-only subset separate.
    projection[[test_id]] <- rbindlist(lapply(first_six,function(id) {
      dev <- remove_shift(lc[,id]-mean6,april,reference)
      g <- label=="gain"
      data.table(version,counts=method,library=id,corr_with_p4_axis=cor(dev,axis),
                 corr_with_p4_axis_ubgain_only=cor(dev[g],axis[g]))
    }))
  }
}
effects <- rbindlist(effects)
projection <- rbindlist(projection)
print(effects[grepl("^p[1-4]",contrast),.(version,counts,contrast,n_gain,mean_gain,mean_loss)])
print(projection[version=="corrected"])
write_precise(effects,file.path(out,"independent_sites.tsv"))
write_precise(projection,file.path(out,"independent_projection.tsv"))
saveRDS(list(peak=peaks$key,summits=ub,classes=classes,profiles=profiles),file.path(out,"independent_inputs.rds"))
cat("Saved the historical and one-base-corrected references in",out,"\n")
