# 97_chromatin_discussion/section_97c17_call_units.R
# Do mate counting and duplicate retention affect the same peaks in the same way?
# Unit    One chromosome and closed interval in a complete P12 H2AK119ub or adult RING1B DiffBind fit.
# Inputs  91k3 native DiffBind reports, using MAPQ 15 and original consensus procedure.
# Outputs 97_chromatin_discussion/tables/diffbind_{changes.tsv,sites.tsv.gz}.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c17_call_units.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

folder <- "91_alignment/tables/diffbind"
threshold <- .05
read_report <- function(name) {
  report <- read.delim(file.path(folder,paste0(name,"_report.tsv.gz")))
  stopifnot(!anyDuplicated(report[c("seqnames","start","end")]),
            all(report$end-report$start+1L==report$width))
  report %>% transmute(seqnames,start,end,width,Fold,FDR,called=is.finite(FDR) & FDR<threshold)
}

# 1. In 91k3 the logical summits=TRUE runs the read counter.
# FALSE switches to paired counting. A numeric request for summit
# half-width 200 would have a different meaning. Inspect the widths
# of intervals actually tested under these logical settings.
original <- read_report("p12_sumTRUE_q15")
fragments <- read_report("p12_sumFALSE_q15")
print(summary(original$width))
print(head(filter(original,called)))
print(table(fragments$called,sign(fragments$Fold)))

# 2. Compare the union before restricting to shared positions.
# Every 91k3 fit obtained its own dispersion estimates and BH
# correction. An interval is absent or nonsignificant, or it
# passes the cutoff with an explicit direction.
compare_calls <- function(a,b,name) {
  x <- full_join(a,b,by=c("seqnames","start","end","width"),suffix=c("_original","_new"),
                 relationship="one-to-one")
  x %>% mutate(comparison=name,
     original_state=case_when(is.na(called_original) ~ "absent",!called_original ~ "no call",
                        Fold_original>0 ~ "up",TRUE ~ "down"),
     new_state=case_when(is.na(called_new) ~ "absent",!called_new ~ "no call",
                        Fold_new>0 ~ "up",TRUE ~ "down"))
}
p12 <- compare_calls(original,fragments,"P12_fragment")
print(with(p12,table(original_state,new_state)))
print(head(filter(p12,new_state=="absent")))

# 3. In adult RING1B the quoted reduction removes duplicate
# templates before counting overlapping reads on each mate.
# Separate this from changing the counting unit, or doing both.
ring <- read_report("ring1b_sumTRUE_q15")
clean <- read_report("ring1b_sumTRUE_q15_dedup")
paired <- read_report("ring1b_sumFALSE_q15")
both <- read_report("ring1b_sumFALSE_q15_dedup")
records <- bind_rows(p12,compare_calls(ring,clean,"RING1B_dedup"),
      compare_calls(ring,paired,"RING1B_fragment"),compare_calls(ring,both,"RING1B_both"))
effects <- records %>% group_by(comparison) %>% summarise(
   before_rows=sum(!is.na(called_original)),new_rows=sum(!is.na(called_new)),
   original_401=sum(width==401 & !is.na(called_original)),new_401=sum(width==401 & !is.na(called_new)),
   before=sum(called_original,na.rm=TRUE),after=sum(called_new,na.rm=TRUE),
   up=sum(new_state=="up"),down=sum(new_state=="down"),
   lost=sum(called_original & !coalesce(called_new,FALSE),na.rm=TRUE),
   gained=sum(!coalesce(called_original,FALSE) & called_new,na.rm=TRUE),
   opposite=sum(called_original & called_new & original_state!=new_state,na.rm=TRUE),
   .groups="drop") %>% mutate(percent_fewer=100*(before-after)/before)
stopifnot(all(effects$after==effects$before-effects$lost+effects$gained))
print(as.data.frame(effects))
write_precise(effects,file.path(out,"diffbind_changes.tsv"))
write_precise(records,file.path(out,"diffbind_sites.tsv.gz"))
cat("Saved full-width calls and changes in",out,"\n")

