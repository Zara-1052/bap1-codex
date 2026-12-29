# 29_sides/section_29s08_heterogeneity.R
# How often do independent pairs agree on the sign of the local H3K27me3 change?
# Unit    one site signed by H3K36me2 selection, each age and allocation of the six K36 pairs
# Inputs  29s07 historical 10-digit nominations, 29s05 template CPMs and 29i03 plotted H3K27me3
# Outputs 29_sides/tables/ occurrence, worked examples, site-by-split changes and repeatability
# From research/R in mariner_env run
# Rscript 29_sides/section_29s08_heterogeneity.R

library(data.table)
setDTthreads(1L)
source("29_sides/site_directions.R")
out <- side_root
d <- side_key()
site <- as.data.table(tsv_decimal(file.path(out,"side_nomination_10g.tsv.gz")))
sets <- split(site,by=c("region","split"),sorted=TRUE)
modes <- c("plot","map30","unique","mono")

# 29s08.1  Compare two disjoint halves of the H3K27me3 panel ----
# A negative value means the flank with the larger adult H3K36me2
# response has a smaller H3K27me3 response. A zero in either half
# prevents classifying a site as consistently positive or negative.
assess_split <- function(z,mode,panel) {
  band <- z$region[1L]
  i <- match(z$landmark,d$landmark)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  values <- panel$values[[band]]
  change <- historical_log(panel$pseudo+values$right[i,])-historical_log(panel$pseudo+values$left[i,])
  signed <- change*z$orientation
  early <- site_direction(signed[,1:8])
  adult <- site_direction(signed[,9:16])
  stronger <- sum(adult$d<early$d)
  key <- z[1L,.(region,split,example)]
  report <- rbind(cbind(age="early",occurrence(z,early)),cbind(age="adult",occurrence(z,adult)))
  report <- cbind(key,mode=mode,report,n_stronger_adult_all_selected=stronger)
  record <- cbind(z,mode=mode,early[,.(early_d=d,early_A=A,early_B=B)],
                  adult[,.(adult_d=d,adult_A=A,adult_B=B)])
  list(report=report,records=record)
}
panel <- me3_panel("plot",d)
demo <- site[example==TRUE & region=="outer"]
print(assess_split(demo,"plot",panel)$report[,.(age,subset,n,signed_negative,negative_halves,positive_halves)])

# 29s08.2  Compare all signed changes to those confirmed by held K36 pairs ----
# The same summit can enter several splits. Keep the split summaries
# and also count how often each summit reappears in either direction.
for (method in c("plot","raw")) {
  parameters <- if (method=="plot") "plot" else setdiff(modes,"plot")
  prefix <- file.path(out,paste0("side_",method))
  reports <- examples <- repeatability <- list()
  for (mode in parameters) {
    panel <- me3_panel(mode,d)
    estimates <- lapply(sets,assess_split,mode=mode,panel=panel)
    reports[[mode]] <- rbindlist(lapply(estimates,"[[","report"))
    records <- rbindlist(lapply(estimates,"[[","records"))
    examples[[mode]] <- records[example==TRUE]
    if (mode %in% c("plot","map30")) {
      repeatability[[mode]] <- records[,.(n=.N,higher_right=sum(orientation>0),
            consistent=sum(adult_A<0 & adult_B<0),opposite=sum(adult_A>0 & adult_B>0),
            average=mean(adult_d)),by=.(mode,region,landmark)]
    }
    saveRDS(records[,.(region,split,landmark,early_d,early_A,early_B,adult_d,adult_A,adult_B)],
            file.path(out,paste0("direction_",mode,".rds")))
    print(reports[[mode]][example==TRUE & subset=="all",
         .(mode,age,region,n,signed_negative,signed_zero,negative_halves,positive_halves,weighted_mean)])
  }
  write_precise(rbindlist(reports),paste0(prefix,"_occurrence.tsv.gz"))
  write_precise(rbindlist(examples),paste0(prefix,"_example.tsv.gz"))
  write_precise(rbindlist(repeatability),paste0(prefix,"_repeatability.tsv.gz"))
  cat("Saved",prefix,"direction tables\n")
}
