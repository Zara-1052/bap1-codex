# Verify all plotted quantities and ranges against original graph data.
# Allow 1e-11 absolute and 1e-13 relative for three- and five-tile
# rolling windows, using the historical decimal input convention.
source("verification/contacts/compare.R")
out <- "29_contacts/tables"
archive <- "../investigations/polycomb/results"
prior <- function(file) fread(file.path(archive,file),na.strings="NA")
map <- readRDS(file.path(out,"zic_map.rds"))
tests <- list()
track <- prior("zic_signal_display.tsv.gz")
tests$tracks <- check_columns(map$panel,track,"five genomic tracks",tolerance=1e-11,exact="center")
limits <- lapply(seq_along(map$tracks),function(i) {
  use <- track[mark==map$tracks[i] & center>=90605000 & center<=92065000]
  raw <- range(c(map$ticks[[i]],use$display_value),na.rm=TRUE)
  raw+diff(raw)*c(-.045,.045)
})
tests$scales <- check_columns(data.frame(t(do.call(cbind,map$ranges))),
                              data.frame(t(do.call(cbind,limits))),"display limits",tolerance=1e-11)
profiles <- prior("zic_profile_display.tsv")
a <- fread(file.path(out,"zic_profile_display.tsv"),na.strings="NA")
tests$profile <- check_columns(a,profiles,"six rolling profiles",tolerance=1e-11,relative=1e-13,exact="start")
long <- melt(profiles,id.vars="start",variable.name="sample",variable.factor=FALSE)
long[,level:=log2(1+value)]
long[,genotype:=substr(sample,1L,ifelse(startsWith(sample,"ctrl"),4L,3L))]
long[,mb:=(start+2500L)/1e6]
means <- long[,.(n=.N,level=mean(level)),by=.(mb,genotype)]
tests$log <- check_columns(map$contacts,long,"transformed O/E",c("sample","start"),
                           c("genotype","level","mb"),tolerance=1e-11,exact="mb")
tests$mean <- check_columns(map$mean_tracks,means,"mean transformed O/E",c("genotype","mb"),
                            tolerance=1e-11,exact="n")
genes <- prior("zic_region_genes.tsv")[match(map$genes$name,name)]
tests$genes <- check_columns(map$genes,genes,"gene order and strands")
interactions <- unique(prior("zic_riegman.tsv"),by="PIF_ID")[pif_start<=92065000 & pif_end>=90605000]
tests$p7 <- check_columns(map$p7,interactions,"P7 fragments",fields=names(map$p7))
published <- prior("zic_regions_p7.tsv")[match(c("P7_90698","P7_91130","P7_91957"),region)]
tests$regions <- check_columns(map$bands,published[,.(region,left=start/1e6,right=end/1e6)],"cluster highlights")
choices <- prior("zic_contact_choices.tsv")
tests$choices <- check_columns(map$choices,choices,"12 ratios",tolerance=1e-11)
points <- prior("zic_contact_effects.tsv")[age=="adult" & scheme=="ice" & flank==1 &
          anchor=="Zic_TSS" & estimand=="log_oe" & startsWith(partner,"P7_")][order(partner)]
tests$points <- check_columns(map$points,points,"eight individual differences",tolerance=2e-9)
stopifnot(all(points$low>=-3.35 & points$high<=.8),identical(map$points$selected,points$partner %in% published$region))
plot_names <- file.path("29_contacts/figures",paste0("zic_map.",c("pdf","svg","png")))
stopifnot(all(file.size(plot_names)>10000))
labels <- readLines(plot_names[2],warn=FALSE)
for (text in c("Zic1","Gm28703","Gm29478","Gm31409","91.96","H2AK119ub","RING1B","H3K27ac",
                "H3K27me3","Modified CG","P13","-0.17","-0.53","90.698","92.045","95% Welch"))
  if (!any(grepl(text,labels,fixed=TRUE))) stop("Missing label ",text)
write_comparisons(tests,"29z2021.tsv")
