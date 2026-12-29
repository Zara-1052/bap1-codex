# verification/rna/check_97ex0103.R
# Rscript verification/rna/check_97ex0103.R from research/R in mariner_env
# Preserve the 57be/58df bounds. Regression fits from QR may differ from
# the normal equations by 1e-9 pp/SD. For 12-digit text allow 5.1e-12
# relative plus 2e-12 absolute for arithmetic averaging. The site order,
# strand assignment, masks, coverage, tags and all counts must be exact.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
d <- "97_explanations/tables"
read <- function(x) read.delim(file.path(d,paste0(x,".tsv")))
em <- "../investigations/em_strands/results"
evoc <- "../investigations/evoc_strands/results"
e <- function(f) read.delim(file.path(em,f))
v <- function(f) read.delim(file.path(evoc,f))
checks <- list()

# 1. Key each pool by every contributor and match all count fields.
record <- read.delim("../investigations/cohorts/results/deep_EM_evoC.tsv")
cohort <- record %>% transmute(tag,condition,sex,batch,pair=paste0(sex,batch),
                                evoC=sample,EM=em_sample,library,pilot)
checks$tags <- compare_tables(read("adult_contributors"),cohort,"mouse assignments","tag")
g <- read.delim("../reviews/opus_audit/genotype_sweep_dna_hic_rna/genotype_dna_hic_rna.tsv",quote="")
controls <- filter(g,label=="control") %>% transmute(assay,stage,library,cre_marker,
   flag=nzchar(flag),call,has_marker_measurement=nzchar(cre_marker))
checks$markers <- compare_tables(read("control_markers")[names(controls)],controls,
                  "control labels",c("assay","stage","library"))
total <- read("library_sums")
old <- v("libraries.tsv")
ref <- bind_rows(lapply(unique(total$field),function(f) data.frame(
   sample=old$sample,field=f,sites=old$reconciled,strand_sums=old[[f]],merged_sums=old[[f]])))
checks$sums <- compare_tables(total,ref,"five merged fields",c("sample","field"))

# 2. Compare each paired regression to its source calculation. Account
# for every stated fit and its effective sample size.
q <- v("independent_fits.tsv")
key <- c("sample","group","screen","sex","rule","field")
primary <- semi_join(v("measurements.tsv.gz"),q,by=key)
old <- q %>% dplyr::select(all_of(key),age,genotype,available,qr=A) %>%
   left_join(primary %>% dplyr::select(all_of(key),observations=available,equations=A),by=key)
now <- read("fit_pairs")
checks$fits <- compare_tables(now,old,"both estimates",key,c("qr","equations"),1e-9,5.1e-12)
checks$correspondence <- compare_tables(now[c(key,"qr")],transform(now,qr=equations)[c(key,"qr")],
      "two routes in R",key,"qr",1e-9)
measure <- e("pools.tsv.gz") %>% filter(group %in% c("gain","stable"),coverage=="each1",response=="strand_T") %>%
   dplyr::select(group,sample,screen,pair,eligible,measured,A)
checks$screens <- compare_tables(read("em_screens")[names(measure)],measure,"EM fits",
   c("group","sample","screen","pair"),"A",1e-9,5.1e-12)
positions <- read.delim(file.path(d,"first_em_sites.tsv.gz"))
design <- c("A","B","TM","D1","shift_A","shift_TM")
label <- e("reference_labels.tsv.gz")
partition <- which(as.logical(label$wide) & label$tail==1 &
                  (label$total9+label$total11-label$total0-label$total2)/2>=20)
observed <- readRDS("57_em/tables/paired.rds")
take <- partition[rowSums(observed$depth[partition,"ctrl_M1",]>0)==2]
stopifnot(identical(positions$chrom,label$chrom[take]),all(positions$pos0+1==label$base[take]),
   all(positions$plus==observed$percent[take,"ctrl_M1",1] | abs(positions$plus-observed$percent[take,"ctrl_M1",1])<1e-12),
   max(abs(positions$minus-observed$percent[take,"ctrl_M1",2]))<1e-12)
model <- lm.fit(as.matrix(positions[c("intercept",design)]),positions$difference)
one <- subset(e("R_fits.tsv"),sample=="ctrl_M1" & screen==12 & group=="gain" & coverage=="each1")
checks$example <- compare_tables(as.data.frame(t(model$coefficients[design])),one[design],"first QR",NULL,design,1e-10)
ref <- e("effects.tsv.gz") %>% filter(group %in% c("gain","stable"),coverage=="each1",term=="A",response=="strand_T")
for (row in c("ctrl","mut","mut_minus_ctrl")) {
  x <- subset(ref,effect==row)
  column <- c(ctrl="control",mut="mutant",mut_minus_ctrl="change")[[row]]
  paired <- read("em_pairs")
  values <- bind_rows(lapply(c("M1","M2","F1","F2"),function(p)
    data.frame(group=x$group,pair=p,value=x[[p]])))
  y <- data.frame(paired[c("group","pair")],value=paired[[column]])
  checks[[row]] <- compare_tables(y,values,paste("EM pairs",row),c("group","pair"),"value",1e-9,5.1e-12)
}
slope <- read("em_slopes")
checks$intervals <- compare_tables(slope[c("group","change","low","high")],
  transmute(filter(ref,effect=="mut_minus_ctrl"),group,change=value,low=pool_lo,high=pool_hi),
  "EM intervals","group",c("change","low","high"),1e-9,5.1e-12)
source <- subset(ref,effect=="ctrl")[c("group","value")]
names(source)[2] <- "control"
source <- merge(source,subset(ref,effect=="mut")[c("group","value")],by="group")
source$attenuation_pct <- 100*(1-source$value/source$control)
checks$fraction <- compare_tables(slope[c("group","attenuation_pct")],source[c("group","attenuation_pct")],
  "EM attenuation","group","attenuation_pct",1e-7,5.1e-12)
z <- read("evoc_slopes")
ref <- subset(v("estimates.tsv.gz"),term=="A" & group=="gain" & field %in% z$field & rule %in% z$rule)
age <- bind_rows(lapply(setdiff(names(z),c("field","rule")),function(term)
   data.frame(z[c("rule","field")],contrast=term,value=z[[term]])))
checks$chemistry <- compare_tables(age,ref[names(age)],"evoC slopes",c("field","contrast","rule"),"value",1e-9,5.1e-12)
stopifnot(all(sign(age$value)==sign(ref$value[match(do.call(paste,age[1:3]),do.call(paste,ref[names(age)[1:3]]))])))

# 3. Check the complete all3 memberships, individual orientations,
# within-screen correlations and single-nucleus discordance counts.
sides <- read("em_preferred")
old <- e("sides_observed.tsv.gz") %>% filter(group=="gain",method=="strong",rule=="all3")
checks$sides <- compare_tables(sides,old[names(sides)],"favored side",c("screen","pair"),
   setdiff(names(sides),c("screen","pair","sites")),2e-12,5.1e-12)
selected <- read.delim(file.path(d,"em_preferred_sites.tsv.gz"))
targets <- readRDS("57_em/tables/side_targets.rds")
selection <- bind_rows(lapply(1:nrow(sides),function(i) {
  screen <- as.character(sides$screen[i])
  pair <- sides$pair[i]
  target <- targets[[screen]][["gain strong all3"]]
  data.frame(screen=sides$screen[i],pair,panel_index=target$rows-1,direction=target$sign)
}))
actual <- transform(selected,direction=sign(A))
checks$sites <- compare_tables(actual[names(selection)],selection,"preferred dyads",c("screen","pair","panel_index"))
corr <- read("strand_agreement")
ref <- read.delim("../reviews/audit_primary/agreement_sites.tsv")
checks$cor <- compare_tables(corr,ref[names(corr)],"agreement",c("depth","screen"),c("r","evoC","EM"),2e-12,5.1e-12)
ref <- read.delim("../investigations/direction/results/discordant_granule_counts.tsv.gz") %>%
   filter(class_name=="both",rule=="one_pair",omit==0)
halves <- read("atlas_halves")
ref$half <- suppressWarnings(as.integer(ref$animal))
checks$halves <- compare_tables(halves,subset(ref,animal!="joint")[names(halves)],"individual atlas counts",
   c("screen","group","half"))
freq <- read("atlas_orientations")
direct <- filter(ref,animal=="joint") %>% mutate(discordant=high_only+low_only,favored_pct=100*high_only/discordant)
checks$atlas <- compare_tables(freq,direct[names(freq)],"atlas proportions",c("screen","group"),"favored_pct",2e-12)
save_comparison(bind_rows(checks),"verification/rna/97ex0103.tsv")
