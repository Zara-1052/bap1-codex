# 85_window_prediction/section_85a_window_history.R
# Can normal tissue identify where adult modified CG will change?
# Unit: one mm10 500 bp window observed during at least one large normal change.
# Inputs: 45ae full history, 59h raw H2AK119ub, 80b masks and 81c DNA.
# Outputs: 85_window_prediction/tables/{context_dna.rds,observed.tsv.gz}
# Working directory: research/R
# Rscript 85_window_prediction/section_85a_window_history.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/window_inputs.R")
dir.create(window_tables,recursive=TRUE,showWarnings=FALSE)
history <- readRDS("45_acquisition/tables/full_panel.rds")
raw <- readRDS("59_masking/tables/paired_ub_6_genome.rds")
windows <- region_key() %>% filter(panel=="window")
sites <- as.data.frame(history[history_fields])
key <- c("chrom","start","end")
stopifnot(!anyDuplicated(sites[key]),all(sites[key]==windows[key]),
          all(sites[1:2]==raw[1:2]),all(windows$ref==seq_len(nrow(sites))-1L))
data.table::setDTthreads(1L)

# 1. Keep the two identifiers separate. 'site' indexes the 45ae
# candidate grid, 'row' the later list containing multiple kinds of anchors.
sites[c("row","clean","island","prom")] <- windows[c("row","clean","island","prom")]
sites$site <- windows$ref
sites$chr_n <- as.integer(sub("^chr","",sites$chrom))
stopifnot(all(sites$flag_both==(sites$flag_k4 & sites$flag_ring)))
sites$Ub_hi <- raw$lab_logFC>.5 & raw$lab_coverage>=18
sites$Ub_size <- raw$lab_logFC
sites$Ub_level <- log_values(raw$lab_ctrl+.25)
sites$arm <- with(sites,case_when(flag_both & !flag_ac_loss~"KR",
              !flag_both & flag_ac_loss~"Ac",flag_both & flag_ac_loss~"overlap",TRUE~"other"))
print(with(sites,table(arm,Ub_hi)))
print(head(sites[c("chrom","start","site","row","flag_k4","flag_ring","flag_ac_loss","arm")]))

# 2. Require at least one CG and one CAC in each of the three bands.
# The reference CG ratio divides the observed count by C times G / 500.
# H values in the prediction table are restricted to control pools.
for (z in dna_bands) {
  measurements <- readRDS(file.path(joint_root,"zones",paste0(z,".rds")))
  d <- measurements[sites$row+1L, ]
  stopifnot(identical(sites$row,d$row))
  sites[[paste0(z,"_ok")]] <- d$nCG>0 & d$nCAC>0
  if (z=="core") {
    stopifnot(all(sites$n==d$nCG),all(d$width==500L))
    sites$oe <- 500*d$nref/(d$nC*d$nG)
  }
  sites[[paste0(z,"_dCAC")]] <- float32(d$CAC_mut-d$CAC_ctrl)
  for (i in 0:15) {
    sites[[paste0(z,"_T",i)]] <- d[[paste0("T",i)]]
    if (i%%8L<4L) sites[[paste0(z,"_H",i)]] <- d[[paste0("H",i)]]
  }
}

# 3. Control gains and mutant marker labels have not restricted the
# panel yet. A chromosome is assigned by its number modulo five. Thus
# the first test set here is chr5, chr10 and chr15.
sites$ok <- with(sites,clean & core_ok & mid_ok & outer_ok)
screen <- sites[c("site","row","chrom","start","clean","core_ok","mid_ok","outer_ok","ok",
                  "gain11","gain22","Ub_hi","arm")]
excluded <- filter(screen,!ok)
print(head(excluded))
print(table(kept=screen$ok,arm=screen$arm))
selected <- filter(sites,ok) %>% mutate(x_fold=chr_n%%5L)
stopifnot(all(is.finite(selected$oe)))
print(count(filter(selected,gain11,Ub_hi),arm))
write_precise(screen,file.path(window_tables,"observed.tsv.gz"))
saveRDS(selected,file.path(window_tables,"context_dna.rds"))
cat(nrow(selected),"retained windows and",nrow(excluded),"excluded in",window_tables,"\n")
