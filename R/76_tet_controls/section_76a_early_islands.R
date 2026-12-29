# 76_tet_controls/section_76a_early_islands.R
# Can we choose a low-modification comparison without seeing adult TKO values?
# Unit: a clean CpG island, gene, valley or accessible element.
# Inputs: 03a islands, 70b tracks, 71c anchors and 72d gene groups.
# Outputs: 76_tet_controls/tables/{early_screen,bodies,anchors}.tsv.gz,
# technical_regions.rds and quality_regions.rds
# Working directory: research/R
# Rscript 76_tet_controls/section_76a_early_islands.R

suppressPackageStartupMessages(library(dplyr))
source("75_shared_regions/comparable_dyads.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
out <- "76_tet_controls/tables"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
islands <- data.table::fread("03_regions/tables/islands.tsv.gz",data.table=FALSE)
islands$id <- seq_len(nrow(islands))-1L
genes <- gene_panel()
elements <- pc_elements()
body_names <- c("long_both","long_neither","shared_active","Hox","DMV","shorter_both")
anchor_names <- c("pc_late","pc_early","pc_both","pc_late_p7_0","pc_late_p7_2","pc_late_p7_0_distal",
            "gc_late_pc_late","frank_late_pc_late","frank_early","frank_late","atac_loss")
minimum <- 20L
maximum <- .10

# 1. Select gene groups and clean islands before viewing any raw
# response. Keep the original source row so that a repeated symbol
# or a region in two related groups can be identified.
groups <- selected_genes()$primary
ids <- intersect(names(groups),body_names)
bodies <- body_windows(genes,groups,ids) %>% select(chrom,start,end,group,id)
candidates <- islands %>% filter(clean) %>% transmute(chrom,start,end,group="early_low_CGI",id)
print(count(islands,clean))
all <- bind_rows(bodies,candidates)
all$region <- seq_len(nrow(all))-1L
open <- element_groups(elements)
anchors <- bind_rows(lapply(intersect(names(open),anchor_names),function(name) {
  i <- which(open[[name]])
  data.frame(chrom=elements$chrom[i],center=elements$center[i],group=name,id=i-1L)
}))
print(count(anchors,group))
write_precise(anchors,file.path(out,"anchors.tsv.gz"))
write_precise(all,file.path(out,"bodies.tsv.gz"))

# 2. Require measurement of the same strand at P0 and P7. The
# common strand is chosen without an adult measurement or the lab
# profile. The source summed M and H at stored single precision,
# then added the two strand totals before dividing by their count.
early_state <- function(chr) {
  pc <- pc_dna(chr)
  ok <- strand_intersection(pc$raw,c("p0","p7"))
  n <- rowSums(ok)
  measured <- which(n>0L)
  early <- function(stage) {
    total <- float32(pc$raw[,,stage,"m"]+pc$raw[,,stage,"h"])
    total[!ok] <- 0
    float32(total[,1]+total[,2])[measured]/n[measured]
  }
  s <- cbind(p0=early("p0"),p7=early("p7"))
  q <- all[all$chrom==chr, ]
  values <- region_totals(pc$pos[measured],s,q$start,q$end)
  present <- values$n
  low <- present>=minimum & values$sums[,1]<=maximum*present & values$sums[,2]<=maximum*present
  data.frame(q,n=present,values$sums,low,selected=q$group!="early_low_CGI" | low)
}
blocks <- parallel::mclapply(chromosomes,early_state,mc.cores=workers,mc.preschedule=FALSE)
failed <- !vapply(blocks,is.data.frame,TRUE)
if (any(failed)) stop(chromosomes[which(failed)[1]]," ",blocks[which(failed)[1]])
screen <- bind_rows(blocks) %>% arrange(region)
stopifnot(identical(screen$region,all$region))
print(count(screen,group,selected))
print(screen %>% filter(group=="early_low_CGI",n>=minimum) %>%
        mutate(p0_fraction=p0/n,p7_fraction=p7/n,margin=maximum-pmax(p0_fraction,p7_fraction)) %>%
        arrange(abs(margin)) %>% select(chrom,start,end,n,p0_fraction,p7_fraction,selected) %>% head())
write_precise(screen,file.path(out,"early_screen.tsv.gz"))

# 3. The low screen only filters islands. It does not guarantee
# absence of a true biological effect. The later quality rescan
# deliberately retained fewer groups, none of the islands among them.
technical <- list(bodies=all[screen$selected, ],anchors=anchors)
quality <- list(bodies=filter(bodies,group %in% c("long_both","long_neither","shorter_both","Hox")),
        anchors=filter(anchors,group %in% c("pc_late","pc_early","pc_both","pc_late_p7_0",
                                             "gc_late_pc_late","frank_late","atac_loss")))
saveRDS(technical,file.path(out,"technical_regions.rds"))
saveRDS(quality,file.path(out,"quality_regions.rds"))
cat(sum(screen$selected & screen$group=="early_low_CGI"),"early-low islands. Saved under",out,"\n")
