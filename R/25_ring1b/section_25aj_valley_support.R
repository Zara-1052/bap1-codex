# 25_ring1b/section_25aj_valley_support.R
# Does pair support alter the DNA effect at summits that leave a low-modification region?
# Unit    RING1B summit under one of four control screening assignments at threshold 30.
# Inputs  25ai support, 44g fate assignments and 46k complementary DNA values.
# Outputs 25_ring1b/tables/support/ valley estimates, support populations and per-split measurements.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25aj_valley_support.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "25_ring1b/tables/support"
pr <- as.data.table(readRDS("46_ring_dna/tables/properties.rds"))[panel=="ring"]
fate <- as.data.table(readRDS("44_valleys/tables/fate_assignments.rds"))[panel=="ring" & cut==30L]
support <- readRDS(file.path(out,"summit_support.rds"))[panel=="ring"]
peak <- support[,.(row,del_support,del_support_strict,undel_support,in_cre)]
stopifnot(!anyDuplicated(pr$row),!anyDuplicated(peak$row),all(pr$row %in% peak$row))
ring <- merge(pr[,.(row,chrom,center,ring_direction,core_adult_total_B1_d,core_adult_total_B2_d,
                      core_P12_total_B1_d,core_P12_total_B2_d)],peak,by="row",all.x=TRUE)

# 25aj.1  Trace the early-only label into the complementary pools ----
# At the 30% cutoff, a retained segment that no longer covers
# the summit and a segment with no remnant both count as early only.
# Subtract the P12 genotype effect from the adult genotype effect.
split_panel <- function(e,l) {
  state <- fate[early==e & late==l,.(row,chrom,center,state)]
  stopifnot(!anyDuplicated(state$row),setequal(state$row,ring$row))
  x <- merge(ring,state,by=c("row","chrom","center"))
  stopifnot(nrow(x)==nrow(ring))
  x[,early_only:=state %in% c("retained_part","no_remnant")]
  x[,adult:=x[[paste0("core_adult_total_B",3L-l,"_d")]]]
  x[,P12:=x[[paste0("core_P12_total_B",3L-e,"_d")]]]
  x[,interaction:=adult-P12]
  x
}
example <- split_panel(1L,1L)
print(head(example[ring_direction=="gain" & early_only==TRUE,
                   .(row,chrom,center,adult,P12,interaction,del_support)]))

# 25aj.2  Preserve the full denominator of each comparison ----
# A summit enters its assigned set regardless of whether its fate
# was early only. The first mean uses just that subset. The second
# uses all summits from the same RING1B support class.
results <- members <- list()
for (e in 1:2) for (l in 1:2) {
  x <- split_panel(e,l)
  gain <- x$ring_direction=="gain"
  sets <- list(R_gain=gain,R_gain_del_support=gain & x$del_support,
    R_gain_not_del_support=gain & !x$del_support,R_gain_del_support_strict=gain & x$del_support_strict,
    R_below=x$ring_direction=="other")
  key <- paste(e,l,sep="_")
  members[[key]] <- list(measurements=x,groups=sets)
  results[[key]] <- rbindlist(lapply(names(sets),function(label) {
    select <- sets[[label]]
    early_only <- select & x$early_only
    data.table(early=e,late=l,set=label,n=sum(select),n_early_only=sum(early_only),
      frac_early_only=mean(x$early_only[select]),interaction_early_only=mean(x$interaction[early_only]),
      interaction_all=mean(x$interaction[select]))
  }))
}
by_screen <- rbindlist(results)
average <- by_screen[,lapply(.SD,mean),by=set,.SDcols=4:8]
print(average)
saveRDS(members,file.path(out,"valley_inputs.rds"))
write_precise(by_screen,file.path(out,"valley_by_support.tsv"))
write_precise(average,file.path(out,"valley_average.tsv"))
cat("Saved held-out interactions and supporting summit IDs in",out,"\n")
