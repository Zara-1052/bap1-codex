# 29_polycomb/section_29b8_distance_scan.R
# How far does the association with the local H3K27me3 response extend?
# Unit    a local measurement and a flanking average at one of nine distances
# Inputs  29b1–b3 signal panels, 29b6 overlapping training populations
# Outputs 29_polycomb/tables/screen/screen_distance.tsv and flank availability
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b8_distance_scan.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/landmark_tables.R")
out <- "29_polycomb/tables/screen"
labels <- fread(file.path(out,"screen_labels.tsv.gz"))
sites <- landmark_set()
stopifnot(identical(sites$landmark,labels$landmark),!any(sites$held))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29b8.1  Match local and flanking measurements at the same summit ----
# Keep 11–50 kb separately even though its tiles are also represented
# in two finer bins. The alternative split pairs use disjoint me3 tracks.
fields <- c("me3_a_d","me3_b_d","me3_d","me3_c","e_me3_c","ub_d","ac_d","atac_d",
            "k36me2_c","k36me3_c","sum_d","hmc_d")
pairs <- rbind(data.table(local="me3_d",remote=fields),
               data.table(local=c("me3_a_d","me3_b_d","ub_d","ac_d","atac_d"),
                          remote=c("me3_b_d","me3_a_d","ub_d","ac_d","atac_d")))
groups <- setdiff(names(labels),c("landmark","chrom","center"))
print(pairs)

# 29b8.2  Exclude insufficient coverage before testing each correlation ----
# Require a finite observation for both variables. In particular the
# subset with a measured DNA change can vary with distance and group.
at_distance <- function(i) {
  limits <- ring_boundaries[i]
  ring <- flank_table(limits$ring,fields=fields)
  match_rows <- match(sites$landmark,ring$landmark)
  stopifnot(!anyNA(match_rows))
  neighborhood <- ring[match_rows]
  values <- lapply(groups,function(key) {
    usable <- labels[[key]] & neighborhood$adequate
    rows <- lapply(seq_len(nrow(pairs)),function(k) {
      x <- sites[[pairs$local[k]]]
      y <- neighborhood[[pairs$remote[k]]]
      keep <- usable & is.finite(x) & is.finite(y)
      data.table(a=limits$low,b=limits$high,group=key,local=pairs$local[k],remote=pairs$remote[k],
                 n=sum(keep),r=cor(x[keep],y[keep]),rho=cor(x[keep],y[keep],method="spearman"))
    })
    rbindlist(rows)
  })
  cat(limits$ring,sum(neighborhood$adequate),"eligible training sites\n")
  list(estimates=rbindlist(values),
       support=data.table(landmark=sites$landmark,adequate=neighborhood$adequate))
}
pieces <- parallel::mclapply(seq_len(nrow(ring_boundaries)),at_distance,
                             mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.list,TRUE))
if (length(bad)) stop(ring_boundaries$ring[bad[1]]," ",pieces[[bad[1]]])
names(pieces) <- ring_boundaries$ring
effects <- rbindlist(lapply(pieces,"[[","estimates"))
support <- rbindlist(lapply(pieces,"[[","support"),idcol="ring")
print(effects[group=="gain_ac" & local=="me3_d" & remote=="me3_d"])
write_precise(effects,file.path(out,"screen_distance.tsv"))
fwrite(support,file.path(out,"distance_support.tsv.gz"),sep="\t")
cat("Saved",nrow(effects),"distance comparisons in",out,"\n")
