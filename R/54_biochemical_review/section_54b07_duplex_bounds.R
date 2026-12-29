# 54_biochemical_review/section_54b07_duplex_bounds.R
# Does a narrower evoC strand gap imply fewer molecules with a single modified strand?
# Unit    Strand percentages averaged over eight assignment screens, conditional on correct classification.
# Inputs  58g by-screen and pooled evoC rates for high DNMT3A preference gaps at gains.
# Outputs tables/evoc_screens.tsv, margins.tsv, feasibility.tsv and hypothetical.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b07_duplex_bounds.R

suppressPackageStartupMessages(library(dplyr))
source("54_biochemical_review/strand_margins.R")
evoc <- "58_evoc/tables"
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
groups <- c("gain","gain_KR","gain_Aclow")
rules <- c("all1","all3")
populations <- c("adult_ctrl","adult_mut","P12_ctrl","P12_mut")
readouts <- c("T","M","H","untyped")

# 1. The genomic measurements do not link opposite strands of an
# individual molecule. Use their observed marginal percentages instead.
# Keep sites with one or three calls per side in every evoC pool.
by_screen <- read.delim(file.path(evoc,"rates_by_screen.tsv.gz"))
overall <- read.delim(file.path(evoc,"rates.tsv.gz"))
screens <- by_screen %>%
   filter(method=="strong",group %in% groups,rule %in% rules,
          effect %in% populations,chemical %in% readouts) %>%
   select(group,rule,state=effect,screen,sex,sites,chemical,favored,other) %>%
   arrange(screen,sex)
keys <- c("group","rule","state","chemical")
stopifnot(nrow(screens)==3*2*4*4*8,!anyDuplicated(screens[c(keys,"screen","sex")]))
print(filter(screens,group=="gain",rule=="all1",state=="adult_ctrl",chemical=="T"))

# Eight assignments reuse biological pools. Give each assignment
# equal weight, irrespective of how many sites its screen selects.
margins <- screens %>% group_by(group,rule,state,chemical) %>%
    summarise(n_min=min(sites),n_max=max(sites),assignments=n(),
              favored=mean(favored),other=mean(other),.groups="drop")
reported <- overall %>%
    filter(method=="strong",group %in% groups,rule %in% rules,
           effect %in% populations,chemical %in% readouts,side %in% c("favored","other")) %>%
    select(group,rule,state=effect,chemical,side,value) %>%
    tidyr::pivot_wider(names_from=side,values_from=value)
unmatched <- anti_join(margins,reported,by=keys)
joint <- left_join(margins,reported,by=keys,relationship="one-to-one",suffix=c("","_summary"))
stopifnot(nrow(unmatched)==0,all(margins$assignments==8),
          max(abs(joint$favored-joint$favored_summary))<1e-10,
          max(abs(joint$other-joint$other_summary))<1e-10)

# 2. If f and o are 77% and 69%, at least 8% have just one
# modified side. The two sets can overlap anywhere between 46% and
# 69%. Use the exact observed margins for the first example.
strand_percent <- function(d) {
  stopifnot(nrow(d)==4L,setequal(d$chemical,readouts))
  p <- as.matrix(d[match(readouts,d$chemical),c("favored","other")])
  rownames(p) <- readouts
  stopifnot(all(p>0 & p<100),max(abs(p["T",]-colSums(p[-1,])))<1e-10)
  p
}
example <- filter(margins,group=="gain",rule=="all1",state=="adult_ctrl")
p <- strand_percent(example)
print(p)
f <- p["T","favored"]
o <- p["T","other"]
overlap <- c(min=max(0,f+o-100),max=min(f,o))
print(overlap)
print(c(min_discordance=abs(f-o),max_discordance=min(f+o,200-f-o)))
# The low and high examples preserve both measured strand compositions.
# Each is a hypothetical allocation, conditional on these aggregate data.
print(joint_example(p,"low"))
print(joint_example(p,"high"))

# 3. Repeat the same construction in every group and at each age.
# State-specific lower bounds also account for M opposite H. These
# bounds and examples describe possibilities, without sampling intervals.
records <- split(margins,interaction(margins$group,margins$rule,margins$state,drop=TRUE))
bounds <- examples <- list()
for (d in records) {
  tag <- d[1,c("group","rule","state")]
  p <- strand_percent(d)
  b <- discordance_bounds(p)
  bounds[[length(bounds)+1L]] <- data.frame(tag,n_min=min(d$n_min),n_max=max(d$n_max),b)
  for (label in c("low","high")) {
    matrix <- joint_example(p,label)
    observed <- sum(matrix[-1,1])+sum(matrix[1,-1])
    expected <- if (label=="low") b$min_binary else b$max_binary
    stopifnot(abs(observed-expected)<1e-10)
    cells <- as.data.frame(as.table(matrix),responseName="possible_percent",stringsAsFactors=FALSE)
    examples[[length(examples)+1L]] <- data.frame(tag[rep(1,nrow(cells)),],
          binary_discordance=label,cells)
  }
}
feasibility <- bind_rows(bounds)
hypothetical <- bind_rows(examples)
print(filter(feasibility,rule=="all1",grepl("^adult",state)))
write_precise(screens,file.path(tables,"evoc_screens.tsv"))
write_precise(margins,file.path(tables,"margins.tsv"))
write_precise(feasibility,file.path(tables,"feasibility.tsv"))
write_precise(hypothetical,file.path(tables,"hypothetical.tsv"))
cat(nrow(feasibility),"sets of bounds and",nrow(hypothetical),"joint cells saved in",tables,"\n")
