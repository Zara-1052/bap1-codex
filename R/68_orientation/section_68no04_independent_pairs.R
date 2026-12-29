# 68_orientation/section_68no04_independent_pairs.R
# Can the sign contrast be recovered by matching the count rows directly?
# Unit: an eligible site in an exact word and two chemistry intervals, on chromosomes 5–19.
# Inputs: 68ns02 raw counts and 53d preferences.
# Outputs: tables/balance_direct.tsv, balance_bounds.tsv and direct_sites.tsv.gz.
# Working directory: research/R
# Rscript 68_orientation/section_68no04_independent_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("68_orientation/direct_balance.R")
d <- tail_sites()
profile <- read_preferences()
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))

# 1. Use forward minus reverse for the actual word. Combine runs at
# the count level. The strict comparison imposes depth and failure
# requirements even in the mouse used only for matching.
delta <- profile$profiles["forward",,]-profile$profiles["reverse",,]
a <- delta[d$words+1L,"A"]
t <- delta[d$words+1L,"TM"]
flags <- list(both=abs(a)>=1 & sign(a)*t>=.5,opposed=abs(a)>=1 & sign(a)*t<= -.5,Astrong=abs(a)>=2)
depth <- d$raw[,,,1]+d$raw[,,,2]+d$raw[,,,3]
stopifnot(min(depth)>=5)
levels <- list(rates_from_counts(d$raw,1L,a<0),rates_from_counts(d$raw,3L,a<0))
strict <- rowSums(depth<8)==0 & profile$profiles["primary",d$words+1L,"extra_cg"]<0 &
    !profile$risk[d$words+1L] & levels[[1]]$low_failure & levels[[2]]$low_failure
print(table(strict))
tests <- expand.grid(key=age_screens,mouse=1:2,stringsAsFactors=FALSE)

# 2. Match the other animal in ten-point bins, repeat with stricter
# quality, then deliberately match the measured animal in five-point bins.
# Preserve every eligible and excluded row for the first aligned example.
check_screen <- function(j) {
  key <- tests$key[j]
  k <- tests$mouse[j]
  gain <- d$masks[,paste0("gain_",key)]
  loss <- d$masks[,paste0("loss_",key)]
  eligible <- (gain | loss) & d$chrom>=5
  effects <- bounds <- list()
  for (label in names(flags)) for (test in c("other10","strict","self5")) {
    if (label=="Astrong" && test!="other10") next
    i <- which(eligible & flags[[label]] & (test!="strict" | strict))
    raw <- match_frame(d,i,loss,levels[[k]],levels[[3-k]],test)
    assigned <- attach_weights(raw)
    if (j==1L && label=="both" && test=="other10") {
      write_precise(assigned,file.path(orientation_tables,"direct_sites.tsv.gz"))
    }
    supported <- assigned %>% filter(shared>0) %>%
      mutate(fails_min_hi=(1-fail_hi/100)*T_hi,fails_min_lo=(1-fail_lo/100)*T_lo,
        all_excluded_min_hi=(1-missing_hi/100)*T_hi,all_excluded_min_lo=(1-missing_lo/100)*T_lo)
    values <- direct_means(supported,assigned)
    gap <- values$T_gap[1]-values$T_gap[2]
    info <- data.frame(sample=mouse_ids[k],split=key,subset=label,method=test)
    effects[[length(effects)+1L]] <- data.frame(info[rep(1,2),],values,row.names=NULL)
    bounds[[length(bounds)+1L]] <- data.frame(info,gap,as.list(gap_bounds(supported)))
  }
  cat(mouse_ids[k],key,"direct contrasts complete\n")
  list(effects=bind_rows(effects),bounds=bind_rows(bounds))
}
parts <- parallel::mclapply(seq_len(nrow(tests)),check_screen,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.list,TRUE))
if (length(bad)) stop(tests$key[bad[1]]," ",parts[[bad[1]]])
effects <- bind_rows(lapply(parts,"[[","effects"))
bounds <- bind_rows(lapply(parts,"[[","bounds"))
print(effects %>% filter(sample=="CBM2",split=="11",method=="other10") %>%
    select(subset,arm,n,base,target_weight,motifs,T_gap,T_gt_n,T_lt_n,T_eq_n))
print(bounds %>% group_by(subset,method) %>% summarise(across(gap:all_excluded_free_max,mean),.groups="drop"))
write_precise(effects,file.path(orientation_tables,"balance_direct.tsv"))
write_precise(bounds,file.path(orientation_tables,"balance_bounds.tsv"))
cat("Saved direct estimates and failure bounds in",orientation_tables,"\n")
