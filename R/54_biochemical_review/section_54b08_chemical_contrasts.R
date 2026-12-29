# 54_biochemical_review/section_54b08_chemical_contrasts.R
# Does 5mCG account for the same share of the gap change in both chromatin groups?
# Unit    A favored-minus-other gap in adult pools at the same CpGs, then the genotype difference.
# Inputs  58g assignments with chromosome omissions, 58g coverage and 57j adult EM tables.
# Outputs tables/adult_contrasts.tsv, chemistry_by_assignment.tsv, adult_support.tsv and adult_em.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b08_chemical_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
evoc <- "58_evoc/tables"
em <- "57_em/figures"
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
assignments <- readRDS(file.path(evoc,"rate_omissions.rds"))
coverage <- read.delim(file.path(evoc,"rates_support.tsv.gz"))
groups <- c("gain","gain_KR","gain_Aclow")
rules <- c("all1","joint1")
components <- c("T","M","H","untyped")
omissions <- c("full",paste0("chr",1:19))

# 1. In EM the strand with higher DNMT3A preference might lose
# protection, or its partner might gain. Inspect the two sides separately.
# These comparisons use strongly oriented sites covered in all pools.
measured <- read.delim(file.path(em,"figure_strands.tsv")) %>%
  filter(rule=="all3",method=="strong",group %in% groups,
         measure %in% c("high_change","low_change","gap_change"))
print(measured[c("group","measure","estimate","min_n","max_n")])
# The continuous slope instead uses coverage in each library and all
# orientations. Examine its sign in each pair without merging the units.
slopes <- read.delim(file.path(em,"figure_coefficients.tsv")) %>%
  filter(group=="gain",response=="strand_T",coverage=="each1",
         term=="A",effect=="mut_minus_ctrl")
print(slopes[c("M1","M2","F1","F2")])
adult_em <- bind_rows(
  transmute(measured,group,measure,rule,unit="points",estimate,min_n,max_n,M1,M2,F1,F2),
  transmute(slopes,group,measure="DNMT3A slope change",rule=coverage,unit="points per SD",
            estimate=value,min_n,max_n,M1,M2,F1,F2))

# 2. evoC distinguishes the methyl and hydroxymethyl components.
# Inspect both observed sides in one assignment before subtracting.
# Use the same site inclusion rule on both sides of every comparison.
support <- coverage %>% filter(group %in% groups,rule %in% rules,method=="strong")
first <- assignments[["11F"]][["gain all1 strong"]]
pertinent <- with(first$tags,effect %in% c("adult_ctrl","adult_mut") &
                  side %in% c("favored","other") & chemical %in% components)
example <- data.frame(first$tags[pertinent,],percent=first$values[1,pertinent]) %>%
   tidyr::pivot_wider(names_from=side,values_from=percent) %>%
   mutate(gap_pp=favored-other)
print(example)
print(support %>% group_by(group,rule) %>%
        summarise(min_sites=min(sites),max_sites=max(sites),.groups="drop"))

# 3. Repeat the subtraction for each assignment and for each omission.
# The gap change is (favored − other) in mutant minus the same in control.
# The sign of M − T/2 tells us whether the M change is more negative
# than half the total. Compute it before taking an interval.
change <- function(record,assays) {
  value <- function(state,which_side,chemistry) {
    i <- with(record$tags,which(effect==state & side==which_side & chemical==chemistry))
    if (length(i)!=1L) stop("Check the assignment for ",state," ",chemistry)
    record$values[,i]
  }
  x <- lapply(assays,function(k) {
    ctrl <- value("adult_ctrl","favored",k)-value("adult_ctrl","other",k)
    mut <- value("adult_mut","favored",k)-value("adult_mut","other",k)
    mut-ctrl
  })
  names(x) <- assays
  stopifnot(max(abs(x$T-x$M-x$H-x$untyped))<1e-9)
  x$M_minus_halfT <- x$M-.5*x$T
  if ("EM" %in% assays) x$evoC_minus_EM <- x$T-x$EM
  as.matrix(as.data.frame(x))
}
records <- list()
for (id in names(assignments)) for (rule in rules) {
  assays <- if (rule=="joint1") c(components,"EM") else components
  q <- setNames(lapply(groups,function(name) {
    label <- paste(name,rule,"strong")
    change(assignments[[id]][[label]],assays)
  }),groups)
  # KR includes jointly higher H3K4me3 and RING1B. Ac-low indicates
  # lower H3K27ac. These two groups exclude sites satisfying both.
  q$gain_KR_minus_gain_Aclow <- q$gain_KR-q$gain_Aclow
  for (group in names(q)) {
    records[[length(records)+1L]] <- data.frame(id,rule,group,omission=omissions,q[[group]])
  }
}
by_assignment <- bind_rows(records) %>%
   tidyr::pivot_longer(-c(id,rule,group,omission),names_to="chemical",values_to="change_pp") %>%
   filter(!is.na(change_pp))

# 4. Eight screens share four adult pairs. Use genomic jackknife
# intervals, keeping a common omission across screens and groups.
means <- by_assignment %>% group_by(group,rule,chemical,omission) %>%
    summarise(n=n(),estimate=mean(change_pp),.groups="drop")
stopifnot(all(means$n==8L))
contrasts <- means %>% group_by(group,rule,chemical) %>%
   summarise(value=estimate[omission=="full"],deleted=n()-1L,
             se=sqrt(18/19*sum((estimate[omission!="full"]-mean(estimate[omission!="full"]))^2)),
             lo=value-qt(.975,18)*se,hi=value+qt(.975,18)*se,.groups="drop")
stopifnot(all(contrasts$deleted==19L))
print(filter(contrasts,rule=="all1",chemical %in% c("M","H","M_minus_halfT")))
print(filter(contrasts,rule=="joint1",group=="gain",chemical=="evoC_minus_EM"))
write_precise(adult_em,file.path(tables,"adult_em.tsv"))
write_precise(support,file.path(tables,"adult_support.tsv"))
write_precise(by_assignment,file.path(tables,"chemistry_by_assignment.tsv"))
write_precise(contrasts,file.path(tables,"adult_contrasts.tsv"))
cat("Saved",nrow(contrasts),"estimates in",tables,
    "\nThe shared EM and evoC adults count once for biological replication.\n")
