# Rscript verification/external/check_57x08.R
suppressPackageStartupMessages(library(dplyr))
source("verification/external/em_review.R")
selected <- readRDS(file.path(review_folder,"control_words.rds"))
id <- bind_rows(lapply(selected,"[[","key"))
membership <- lapply(selected,function(s) cbind(s$i-1L,s$reference,s$direction))
keys <- c("population","reference","arm")
# Require the actual sites, strand, common word mass and support.
# Means formed from weighted sums allow 1e-9 absolute. Effective sizes
# are sums across cells and allow a further 1e-11 relative.
checks <- list(review_members("controls",id,keys[1:2],membership),
    em_test("plasmid_overlap","controls",c("screen","group"),1e-12,0,c("eligible","exact","either_orientation")),
    em_test("plasmid_contexts","controls","base0",1e-12,0,c("word","code","reverse_code")))
checks <- c(checks,review_tests("controls","controls",keys,
      c("words","mass","gain_eligible","gain_matched","reference_eligible","reference_matched"),
      signs=character()))

# There should be no actual difference in either sequence predictor
# under exact word balance. Isolate every printed sign on this zero.
observed <- read_tsv(file.path(review_folder,"controls.tsv"))
archived <- read_parquet(file.path(em_iterations,"controls/controls.parquet"))
label <- function(x) do.call(paste,x[c(keys,"metric")])
archived <- archived[match(label(observed),label(archived)),]
fixed <- observed$metric %in% c("A","TET") & observed$arm=="difference"
changes <- bind_rows(lapply(c("value","chr_lo","chr_hi","omit_min","omit_max",pair_labels),function(field) {
  a <- observed[[field]]
  b <- archived[[field]]
  i <- which(sign(a)!=sign(b))
  stopifnot(all(fixed[i]),max(abs(a[fixed]),abs(b[fixed]))<1e-10)
  if (length(i)) data.frame(observed[i,c(keys,"metric")],field,current=a[i],previous=b[i])
}))
write_precise(changes,"verification/external/57x08_roundoff.tsv")
cat(nrow(changes),"signs at exactly matched sequence means and their limits\n")

# Independent grouped reconstruction for high 5mCG controls in M1.
# Use separate aggregation by word before applying the smaller arm size.
em <- readRDS("57_em/tables/paired.rds")
s <- selected[[which(id$reference=="high_M80" & id$population=="strong_A" &
                    id$pair=="M1" & id$screen=="12")]]
j <- s$i
t <- readRDS("57_em/tables/reference_P39.rds")
n <- t$evo[j,c(11L,15L),3]+t$evo[j,c(11L,15L),4]
M <- 100*t$evo[j,c(11L,15L),1]/n
H <- 100*t$evo[j,c(11L,15L),2]/n
X <- readRDS("57_em/tables/design.rds")[j,]
v <- em$percent[j,c(1,5),]
gap <- (v[,,1]-v[,,2])*s$direction
depth <- em$depth[j,c(1,5),]
ratio <- log2(depth[,,1]/depth[,,2])*s$direction
measurements <- data.frame(chrom=t$chrom[j],word=em$panel$code[j],other=s$reference,
   gap_C=gap[,1],gap_M=gap[,2],change=gap[,2]-gap[,1],mean_C=rowMeans(v[,1,]),mean_M=rowMeans(v[,2,]),
   depth_shift=ratio[,2]-ratio[,1],evo_M_C=M[,1],evo_M_M=M[,2],evo_H_C=H[,1],evo_H_M=H[,2],
   A=abs(X[,"A"]),TET=X[,"TM"]*s$direction)
screens <- read_tsv(file.path(review_folder,"controls_screens.tsv.gz"))
values <- readRDS(file.path(review_folder,"controls_omissions.rds"))
use <- which(screens$pair=="M1" & screens$screen==12 & screens$population=="strong_A" &
             screens$reference=="high_M80")
for (k in c(0,4,19)) {
  groups <- measurements %>% filter(chrom!=k) %>% group_by(word,other) %>%
      summarise(across(gap_C:TET,mean),n=n(),.groups="drop") %>% group_by(word) %>%
      filter(n()==2) %>% mutate(weight=min(n)) %>% ungroup()
  for (arm in c("gain","reference")) {
    u <- filter(groups,other==(arm=="reference"))
    estimates <- vapply(u[names(measurements)[-(1:3)]],weighted.mean,0.0,w=u$weight)
    result <- values[[use[screens$arm[use]==arm]]]
    stopifnot(max(abs(estimates-result[k+1,names(estimates)]))<1e-8)
  }
  cat("Verified grouped means after omission",k,"\n")
}
save_comparison(do.call(rbind,checks),"verification/external/57x08.tsv")
