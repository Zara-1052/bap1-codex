# 65_histones/05_placement/section_65x4_coordinate_effects.R
# Does recovering the first base of each H2AK119ub peak change the sign
# of excess overlap or a plotted placement interval?
# Unit    An ordered peak-set comparison or a staged query.
# Inputs  65w7, 65w4 and 65x in each coordinate variant, 65x3 labels.
# Outputs 65_histones/05_placement/coordinates/{support.tsv.gz,changes.tsv,
#         summary.tsv,expected_counts.tsv,placement.pdf}.
# From research/R in cleave run
# Rscript 65_histones/05_placement/section_65x4_coordinate_effects.R

suppressPackageStartupMessages(library(ggplot2))
source("shared/precision.R")
folder <- "65_histones/05_placement"
out <- file.path(folder,"coordinates")
raw <- file.path(folder,"tables")
variants <- c("adult_full","ub_reports")
families <- c("S1G_candidate_fullpeak","H2AZ_fullpeak","H2AZ_summit")
data.table::setDTthreads(1L)
sets <- read.delim(file.path(folder,"figures/expected_counts.tsv"))
id <- c("study","geometry","query","target")

# 1. Track each retained query by original coordinate, even when it
# newly touches an excluded base or fits a changed space exactly.
support <- function(variant,family) {
  geometry <- sub("^.*_","",family)
  study <- sub("_(summit|fullpeak)$","",family)
  file <- paste0(family,"_supported.tsv.gz")
  x <- read.delim(file.path(raw,file))
  y <- read.delim(file.path(out,variant,file))
  group <- sub("_(up|dn)$","",x$query)
  shifted <- if (variant=="adult_full") {
    group %in% c("GenoLate","glK119ub") & geometry=="fullpeak"
  } else group %in% c("Dev","GenoEarly","GenoLate","glK119ub")
  key <- function(d,start) paste(d$query,d$chrom,start,d$end,sep=":")
  before <- key(x,x$start-as.integer(shifted))
  after <- key(y,y$start)
  # Several summits can have the same coordinates. Keep every copy.
  copies <- function(k) paste(k,ave(seq_along(k),k,FUN=seq_along),sep=":")
  m <- match(copies(before),copies(after))
  stopifnot(sum(!is.na(m))==nrow(y),all(y$width[m[!is.na(m)]]==
                  (x$width+shifted)[!is.na(m)]))
  data.frame(variant,study,geometry,x[c("query","chrom","start","end","index")],
             bed_start=x$start-as.integer(shifted),newly_masked=is.na(m),
             old_inside=x$inside,new_inside=y$inside[m])
}
queries <- do.call(rbind,lapply(variants,function(v)
    do.call(rbind,lapply(families,function(name) support(v,name)))))
affected <- with(queries,newly_masked | old_inside!=new_inside)
print(head(queries[affected,]))
print(with(queries[affected,],table(variant,query)))
write_precise(queries,file.path(out,"support.tsv.gz"))

# 2. At the changed coordinates recompute the two expectations on the
# same supported set. The old prefix expectation is a diagnostic. There
# are no new historical observations, permutation stars or P values.
pairs <- function(path) {
  d <- do.call(rbind,lapply(families,function(family)
    read.delim(file.path(path,paste0(family,"_pairs.tsv")))))
  names(d)[match(c("archived_n","archived_hits"),names(d))] <- c("unmasked","all_pairs")
  d$legal_excess <- d$pairs-d$legal_expected
  d$prefix_excess <- d$pairs-d$prefix_expected
  d
}
archive <- pairs(raw)
effects <- function(variant) {
  revised <- pairs(file.path(out,variant))
  stopifnot(identical(archive[id],revised[id]))
  x <- data.frame(variant,revised)
  for (field in setdiff(names(revised),c(id,"different_group")))
    x[[paste0("old_",field)]] <- archive[[field]]
  x$change_in_pairs <- x$pairs-archive$pairs
  x$change_in_expectation <- x$legal_expected-archive$legal_expected
  x$changed_sign <- sign(x$legal_excess)!=sign(archive$legal_excess)
  x$changed_reversal <- x$reverses!=archive$reverses
  x$changed_floor <- x$informative!=archive$informative
  x
}
d <- do.call(rbind,lapply(variants,effects))
loss <- subset(d,query=="Dev_dn" & target=="GenoLate_dn")
print(loss[c("variant","query","target","pairs","legal_expected",
             "change_in_pairs","change_in_expectation")])
write_precise(d,file.path(out,"changes.tsv"))
different <- subset(d,different_group)
summary <- aggregate(cbind(cells=rep(1L,nrow(different)),changed_pairs=change_in_pairs!=0,
       changed_legal=change_in_expectation!=0,changed_sign,changed_reversal,
       changed_floor,reverses,informative,reversed_above_floor=reverses & informative)~
       variant+study+geometry,different,sum)
print(summary)
write_precise(summary,file.path(out,"summary.tsv"))

# 3. Inspect the seven original comparisons with a common placement rule.
# Show the change in expected and observed pairs on a small scale. Save
# the complete revised counts and new 512-draw intervals alongside them.
example_rows <- function(variant) {
  x <- d[d$variant==variant,]
  examples <- merge(sets[c(id,"label","order","low","high")],x,by=id)
  draws <- read.delim(file.path(out,variant,"simulated.tsv"))
  names(examples)[match(c("low","high"),names(examples))] <- c("old_low","old_high")
  examples <- merge(examples,draws[c("study","query","target","pairs","low","high")],
                    by=c("study","query","target","pairs"))
  stopifnot(nrow(examples)==7L)
  examples
}
data <- do.call(rbind,lapply(variants,example_rows))
data$caption <- ifelse(data$variant=="adult_full","Adult full peaks only","All verified H2AK119ub starts")
data$label <- factor(data$label,sets$label[order(sets$order)])
print(data[c("variant","query","target","pairs","legal_expected","low","high")])
write_precise(data,file.path(out,"expected_counts.tsv"))
plot <- ggplot(data,aes(y=label))+
  geom_vline(xintercept=0,colour="#95AEB7",linewidth=.5)+
  geom_segment(aes(x=change_in_pairs,xend=change_in_expectation,yend=label),colour="#A9B9BE")+
  geom_point(aes(x=change_in_pairs,colour="Observed",shape="Observed"),size=3.3)+
  geom_point(aes(x=change_in_expectation,colour="Expected",shape="Expected"),size=3.4)+
  facet_wrap(~caption,nrow=1)+
  scale_colour_manual(values=c("Observed"="#163347","Expected"="#117471"))+
  scale_shape_manual(values=c("Observed"=16,"Expected"=17))+
  labs(title="Restoring the first base preserves the seven observed pair counts",
       subtitle="Each arrow points from the relocated query to its fixed target. Ub denotes H2AK119ub.",
       x="Change in overlapping pairs after restoring the first base",y=NULL,colour=NULL,shape=NULL,
       caption="The expectation uses legal integer starts in both versions. Counts refer to supported query peaks.")+
  theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
     axis.text=element_text(colour="#163347"),legend.position="bottom",strip.text=element_text(face="bold"),
     plot.title=element_text(face="bold",size=15),plot.caption=element_text(hjust=0),
     plot.margin=margin(14,16,12,12))
ggsave(file.path(out,"placement.pdf"),plot,width=11.2,height=5.4,device=cairo_pdf,bg="white")
cat("Saved",nrow(d),"ordered comparisons and 14 plotted examples in",out,"\n")
