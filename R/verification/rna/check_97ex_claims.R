# verification/rna/check_97ex_claims.R
# Rscript verification/rna/check_97ex_claims.R from research/R in mariner_env
# Compare the three notes to calculations, retaining displayed precision
# separately. Qualifiers such as "approximately" do not define a test
# tolerance. Record the actual two contrasts behind each approximation.
source("shared/precision.R")
source("shared/geo_records.R")
out <- "verification/rna"
root <- "97_explanations"
paths <- c(introduction="../discussion/astra-introduction.md",
          interpretation="../discussion/astra-interpretation.md",
          proposal="../discussion/DNTM3A1-experiment.md")
text <- lapply(paths,readLines,encoding="UTF-8")
read <- function(name) read.delim(file.path(root,"tables",paste0(name,".tsv")))
intro <- "introduction"
strand <- "interpretation"
proposal <- "proposal"
as_count <- function(x) format(x,big.mark=",",trim=TRUE,scientific=FALSE)
word <- function(x) c("one","two","three","four","five","six","seven","eight")[x]
number <- function(x,digits=2,sign=TRUE) {
  format <- if (sign) "%+.*f" else "%.*f"
  sub("^-","−",sprintf(format,as.integer(digits),x))
}
pct <- function(x,digits=2,sign=FALSE) paste0(number(x,digits,sign),"%")
clean <- function(x) trimws(gsub("*","",x,fixed=TRUE))
results <- list()
compare <- function(id,line,item,token,actual,section,kind="matched",col=NA_integer_) {
  selected <- text[[id]][line]
  if (!is.na(col)) {
     cells <- strsplit(selected,"|",fixed=TRUE)[[1]][-1L]
     selected <- clean(cells[col])
     exists <- identical(unname(token),selected)
  } else {
     exists <- grepl(token,clean(selected),fixed=TRUE)
  }
  if (length(token)!=1L || !exists || anyNA(actual)) {
    print(list(id=id,line=line,selected=selected,token=token,actual=actual))
    stop("Display differs")
  }
  z <- paste(sprintf("%.17g",as.double(actual)),collapse=" / ")
  results[[length(results)+1L]] <<- data.frame(source=basename(paths[id]),line,col,item,
       display=token,unrounded=z,section,kind,row.names=NULL)
}
cell <- function(id,line,col,item,token,actual,section,kind="matched")
  compare(id,line,item,token,actual,section,kind,col)

# 1. The 88m external comparison and the 81h spatial profile differ
# in window eligibility and in the positions inside a window.
spatial <- read("spatial_means")
common <- subset(spatial,population=="common" & band=="core")
order <- c("KR","Ac")
common <- common[match(order,common$arm),]
for (arm in 1:2) {
   fields <- c("P12_C","P12_M","adult_C","adult_M")
   for (i in 1:4) {
      value <- common[[fields[i]]][arm]
      cell(intro,63+i,1+arm,paste(order[arm],fields[i]),pct(value),value,"05")
   }
   value <- common$ub_log2[arm]
   cell(intro,68,1+arm,paste(order[arm],"H2AK119ub"),paste(number(value,3),"log₂"),value,"05")
}
gap <- read("profile_contrast")
compare(intro,74,"Ac minus KR in adult mutant",number(gap$mutant_gap,1,FALSE),gap$mutant_gap,"06")
compare(intro,84,"external sources",paste(word(gap$sources),"other studies"),gap$sources,"06")
compare(intro,88,"external profiles",paste(word(gap$profiles),"external profiles"),gap$profiles,"06")
compare(intro,88,"maximum absolute external gap",number(gap$max_external,2,FALSE),gap$max_external,"06")
for (j in 1:2) {
   x <- spatial[spatial$population=="spatial" & spatial$arm==order[j],]
   for (i in 1:3) {
      band <- c("core","mid","outer")[i]
      v <- x$adult[x$band==band]
      cell(intro,103+j,1+i,paste(order[j],band),number(v),v,"05")
   }
   if (j==1L) compare(intro,113,"KR whole 25 kb",number(x$adult[x$band=="region"]),x$adult[x$band=="region"],"05")
}
positions <- read.delim(file.path(root,"tables/spatial_positions.tsv.gz"))
for (label in c("core","mid","outer","region")) {
  width <- unique(positions$width[positions$band==label])
  token <- c(core="500 bp",mid="1–2 kb",outer="3–12.5 kb",region="25 kb")[[label]]
  stopifnot(width==c(core=500,mid=2000,outer=19000,region=25000)[label])
  compare(intro,ifelse(label=="region",113,102),paste(label,"bp"),token,width,"05")
}
windows <- read("window_means")
sensitive <- subset(windows,population=="additional")
normal <- subset(windows,population=="calibrated")
stopifnot(all(sensitive$adult<0),sum(normal$adult<0)==1L)
compare(intro,127,"Ac changes sign on extended support","can change the signs",
       c(normal$adult[normal$arm=="Ac"],sensitive$adult[sensitive$arm=="Ac"]),"04","sensitivity")
compare(intro,324,"adult spatial effect",number(gap$observed,2,FALSE),gap$observed,"06")
compare(intro,324,"maximum normal exchange",number(gap$allowed,2,FALSE),gap$allowed,"06")

# 2. Distinguish M+H and T including untyped calls. Amounts in genes
# and peaks differ from the two arms of a common gene.
changes <- read("amount_summary")
for (j in 1:2) {
  d <- changes[changes$unit==c("genes","peaks")[j],]
  compare(intro,159,d$unit,as_count(d$intervals),d$intervals,"08")
  for (i in 1:4) {
    field <- c("M","H","T","F")[i]
    v <- d[[field]]
    cell(intro,160+i,1+j,paste(d$unit,field),number(v),v,"08")
  }
}
stopifnot(all(abs(changes$T-changes$S)>1e-6))
compare(intro,166,"untyped change","unresolved",changes$untyped,"08","denominator")
paired <- read("same_gene_effects")
whole <- subset(paired,test=="all")
compare(intro,199,"paired genes",as_count(whole$n),whole$n,"09")
for (i in 1:3) for (j in 1:2) {
  label <- paste(c("M","H","T")[i],c("in","out")[j],sep="_")
  value <- whole[[label]]
  cell(intro,202+i,1+j,label,number(value),value,"09")
}
restricted <- subset(paired,test %in% c("ATAC","outside_ATAC"))
matched <- subset(paired,test=="THearly")
compare(intro,215,"control chemistry comparison","Matching those properties",
        matched$gap_H,"09","DNA match only")
compare(intro,215,"separate ATAC restrictions","accessibility",
        restricted$gap_H,"09","separate restrictions, no joint match")

# 3. Distinct donor, ranking, compartment and measurement definitions.
r <- read("regional_correlations")
pilot_n <- unique(r$regions[r$method=="Pearson"])
compare(intro,235,"shared pilot bins","approximately 85,000",pilot_n,"11","approximate total")
compare(intro,235,"width","25 kb",25,"11")
for (k in 1:4) {
   name <- c("emseq_CAC","P13_change","adult_ub_response","adult_change")[k]
   fields <- if (k<=2) c("F_T","F_share") else c("adult_T","adult_share")
   for (i in 1:2) {
     v <- r$correlation[r$predictor==name & r$outcome==fields[i]]
     cell(intro,c(243,244,252,253)[k],1+i,paste(name,fields[i]),number(v,3,FALSE),v,"11")
   }
}
stopifnot(all(r$regions[r$method=="Spearman"]!=pilot_n))
chromatin <- read("ub_mean")
gradient <- read("ub_activity")
compare(intro,291,"adult acetylation deciles","graded",range(gradient$ub),"13","overall trend, one adjacent reversal")
compare(intro,293,"early acetylation deciles","P12",range(gradient$early),"13","overall trend, one adjacent reversal")
compare(intro,295,"positive collections",paste(word(chromatin$positive),"adult collection dates"),chromatin$dates,"13")
compare(intro,295,"relative share",number(chromatin$relative),chromatin$relative,"13")
compare(intro,440,"shift downward",number(-chromatin$offset,2,FALSE),chromatin$offset,"13","measured date offset")

# The high gene mean and the comparison of high and low positions
# inside these genes use separate denominators and different weights.
high <- subset(read("activity_means"),label=="between_high")
genes <- unique(high$genes)
compare(intro,309,"P20 high genes",as_count(genes),genes,"10")
for (i in 1:2) for (j in 1:2) {
  v <- high$H[high$stage==c("P12","adult")[j] & high$condition==c("control","mutant")[i]]
  cell(intro,312+i,1+j,"all positions in highest fifth",pct(v),v,"10")
}
fraction <- read("activity_fraction")
compare(intro,316,"ratio of age changes",pct(fraction$pct_of_control,0),fraction$pct_of_control,"10")
adult <- subset(read("activity_changes"),stage=="adult")
local <- subset(adult,label %in% c("local_high","local_low"))
compare(strand,208,"high genes",as_count(genes),genes,"10")
stopifnot(adult$H[adult$label=="between_gap"]<0,adult$H[adult$label=="local_gap"]>0)
compare(strand,210,"between and local H changes","widens",adult$H[match(c("between_gap","local_gap"),adult$label)],"10","direction")
for (label in c("local_high","local_low")) {
   v <- local$H[local$label==label]
   compare(strand,212,label,number(-v,2,FALSE),v,"10")
}
stopifnot(adult$F[adult$label=="local_gap"]<0)
compare(strand,212,"larger share loss","larger decline",local$F,"10","direction")
compare(intro,518,"high minus low 5hmCG change","lose less",local$H,"10","direction")

# 4. The 430-window contact group loses three windows from the
# multimodal calculation. Keep the full denominator in the record.
contact <- read("contact_changes")
preferences <- read("contact_preferences")
compare(intro,336,"contact anchors",as_count(contact$selected),contact$selected,"12")
for (i in 1:2) for (j in 1:2) {
   v <- preferences$pct[preferences$age==c("P13","adult")[j] & preferences$band==c("long","trans")[i]]
   cell(intro,339+i,1+j,"distant contact preference",pct(v,1),v,"12")
}
stopifnot(all(preferences$separated),all(preferences$controls==preferences$mutants))
compare(intro,340,"long-range threshold","3 Mb",3000000,"12")
compare(intro,343,"all measurements separated","Every mutant library",sum(preferences$separated),"12","direction")
compare(intro,347,"libraries per age and genotype",paste(word(unique(preferences$controls)),"libraries"),unique(preferences$controls),"12")
compare(intro,349,"adult T at shared sites",number(contact$total),c(contact$total,contact$measured),"12","427 DNA windows")
p <- read("peak_contrasts")
center <- subset(p,band=="core")
mid <- subset(p,band=="mid")
for (i in 1:4) {
  term <- c("neither","U","A","both")[i]
  cell(intro,362+i,2,term,number(center[[term]]),center[[term]],"07")
}
compare(intro,374,"H2AK119ub gain in both backgrounds","1–2 kb",c(mid$U_vs_neither,mid$both_vs_A),"07","direction")
ac <- c(center$A_vs_neither,center$both_vs_U)
ub <- c(mid$U_vs_neither,mid$both_vs_A)
compare(strand,232,"two A contrasts",number(mean(ac),1,FALSE),ac,"07","approximate common scale")
compare(strand,232,"two U contrasts",number(mean(ub),1),ub,"07","approximate common scale")
stopifnot(all(ac>0),all(ub>0),center$U_vs_neither<0,center$both_vs_A<0)
compare(strand,232,"two U contrasts at the center","closer to zero",c(center$U_vs_neither,center$both_vs_A),"07","relative size")

# 5. These are gene-level Wald results with the full independently
# filtered DESeq2 family. The workbook estimates are separate.
tet <- read.delim("97_rna_discussion/tables/tet_refits.tsv")
for (i in 1:3) {
  gene <- paste0("Tet",i)
  x <- subset(tet,stage=="adult" & route=="retained" & gene_symbol==gene)
  stopifnot(nrow(x)==1,!x$called,x$lfc>0,x$lo<0,x$hi>0)
  cell(intro,419+i,1,"gene",gene,i,"97r08")
  cell(intro,419+i,2,"mutant minus control",number(x$lfc,3),x$lfc,"97r08")
  cell(intro,419+i,3,"BH",number(x$q,3,FALSE),x$q,"97r08")
}
compare(strand,155,"adult Tet direction","no evidence for a general decrease",
  subset(tet,stage=="adult" & route=="retained" & gene_symbol!="Dnmt1")$lfc,"97r08","direction")
correlation <- subset(read("strand_agreement"),depth==1)
compare(intro,456,"mean within-screen correlation",number(mean(correlation$r),3,FALSE),mean(correlation$r),"03")
donors <- read("adult_contributors")
pools <- read("adult_pairs")
n <- nrow(donors)
pilots <- sum(!is.na(donors$pilot))
per_group <- as.numeric(unique(table(pools$condition)))
per_pool <- unique(pools$mice)
compare(intro,476,"adult donors",paste(n,"mice"),n,"01")
compare(intro,477,"pools",paste(word(per_group),"measured pools"),per_group,"01")
compare(intro,477,"mice per pool",paste(word(per_pool),"mice"),per_pool,"01")
compare(intro,478,"shared adult donors",paste(n,"mice"),n,"01")
compare(intro,479,"pilot overlap",paste(word(pilots),"pilot mice"),pilots,"01")
controls <- read("control_markers")
separate <- subset(controls,assay!="nuclear_RNA")
stopifnot(!any(separate$flag))
compare(intro,484,"controls without a direct marker assay","Cre-positive",sum(!separate$has_marker_measurement),
        "01","no documented positive, incomplete marker data")
compare(strand,285,"shared donors",paste(n,"mice"),n,"01")
compare(strand,285,"pools",paste(word(per_group),"pools"),per_group,"01")
compare(strand,285,"matched comparisons",paste(word(length(unique(pools$pair))),"matched"),length(unique(pools$pair)),"01")
compare(strand,285,"female pairs","both female pairs",length(unique(pools$pair[pools$sex=="F"])),"01")
sums <- read("library_sums")
fits <- read("fit_pairs")
compare(strand,281,"dyads per library",as_count(unique(sums$sites)),unique(sums$sites),"01")
compare(strand,281,"number of libraries",paste(length(unique(sums$sample)),"libraries"),length(unique(sums$sample)),"01")
compare(strand,281,"matched QR fits",paste(nrow(fits),"fits"),nrow(fits),"01")

# 6. Reuse each pair once. The four changes on line 52 have the
# same units as the slope rather than the units of a marginal gap.
em <- read("em_slopes")
gain <- subset(em,group=="gain")
for (i in 1:3) {
  value <- gain[[c("control","mutant","change")[i]]]
  cell(strand,46+i,2,"EM slope",paste(number(value,2,FALSE),"pp/SD"),value,"02")
}
cell(strand,50,2,"EM attenuation",pct(gain$attenuation_pct,1),gain$attenuation_pct,"02")
pairs <- subset(read("em_pairs"),group=="gain")
for (name in c("M1","M2","F1","F2")) {
  value <- pairs$change[pairs$pair==name]
  compare(strand,52,name,number(-value,2,FALSE),value,"02","points per score SD")
}
value <- em$change[em$group=="stable"]
compare(strand,52,"stable",number(-value,2,FALSE),value,"02","points per score SD")
sides <- read("em_preferred")
for (field in c("high_change","low_change")) {
  value <- mean(sides[[field]])
  compare(strand,54,field,number(-value,2,FALSE),value,"03")
}
balance <- read("evoc_balance")
age <- subset(balance,rule=="each1" & contrast=="adult")
effects <- c(gain$change,age$total,age$m,age$h)
for (i in 1:4) cell(strand,65+i,2,"adult chemical component",number(effects[i]),effects[i],"02")
stopifnot(abs(age$untyped)<.01)
cell(strand,70,2,"untyped","<0.01 in magnitude",age$untyped,"02","inequality")
for (stage in c("P12","adult")) {
   v <- balance$total[balance$rule=="all1" & balance$contrast==stage]
   compare(strand,74,paste(stage,"common support"),number(v),v,"02")
}
stopifnot(balance$h[balance$rule=="each1" & balance$contrast=="normal"]>
          balance$m[balance$rule=="each1" & balance$contrast=="normal"],abs(age$m)>abs(age$h))
compare(strand,78,"mutant age change of M slope","barely grows",
     balance$m[balance$rule=="each1" & balance$contrast=="mut_age"],"02","small negative estimate")
for (i in 1:2) compare(strand,283,"two assay estimates",number(effects[i]),effects[i],"02")

# 7. Keep control, raw-U and the paired-strand subsample distinct.
local <- read("window_strands")
for (j in 1:2) {
  group <- order[j]
  summary <- normal[normal$arm==group,]
  observed <- local[local$arm==group & local$population=="calibrated",]
  stopifnot(mean(observed$T_d_slope)<0,mean(observed$EM_d_slope)<0)
  compare(strand,167,paste(group,"P12"),pct(summary$P12_control,0),summary$P12_control,"04","rounded")
  compare(strand,167,paste(group,"adult"),pct(summary$adult_control,0),summary$adult_control,"04","rounded")
  cell(strand,170+j,2,"adult control",paste0("~",pct(summary$adult_control,0)),summary$adult_control,"04")
  cell(strand,170+j,3,"adult mutant",paste0("~",pct(summary$adult_mutant,0)),summary$adult_mutant,"04")
  cell(strand,170+j,4,"two common-site slopes","Weaker",
       c(mean(observed$T_d_slope),mean(observed$EM_d_slope)),"04","paired-strand subset")
  v <- windows$adult[windows$population=="read_only" & windows$arm==group]
  compare(strand,174,paste("H2AK119ub match",group),number(v),v,"04")
}
atlas <- subset(read("atlas_orientations"),screen==11)
for (class in c("gain","loss")) {
  x <- atlas[atlas$group==class,]
  compare(strand,306,class,pct(x$favored_pct,0),c(x$high_only,x$discordant,x$favored_pct),"03")
}

# 8. The external cerebellar comparison contains no Bap1 deletion.
dnmt <- read("deletion_means")
for (class in c("gain","stable")) {
  value <- dnmt$difference[dnmt$group==class]
  compare(proposal,90,class,number(-value,2,FALSE),value,"14")
}
stopifnot(all(dnmt$difference<0))
compare(proposal,90,"both chromatin groups","Both classes",
       dnmt$difference[grepl("^gain_",dnmt$group)],"14","direction")
ring <- read("summit_contrasts")
compare(proposal,327,"P12 mutant minus control",number(ring$P12),ring$P12,"15")
compare(proposal,327,"adult mutant minus control",number(ring$adult),ring$adult,"15")
signals <- read("summit_chromatin")
a <- subset(signals,statistic=="enrich_gain" & assay %in% c("H3K4me3_late","ATAC_late"))
early <- subset(signals,assay=="H3K27me3_early")
stopifnot(all(a$lo>0),early$lo[early$statistic=="rate_gain"]>0,
     early$lo[early$statistic=="enrich_gain"]<0,early$hi[early$statistic=="enrich_gain"]>0)
compare(proposal,327,"focal H3K4me3 and accessibility","focal accessibility",a$difference,"15","direction")
compare(proposal,327,"P12 absolute and flank-relative","more regional than focal",early$difference,"15","intervals")
compare(proposal,329,"distinct Ac group","excess acquisition",normal$adult[normal$arm=="Ac"],"04","separate population")
k <- read("k36_interactions")
v <- setNames(k$interaction,k$analysis)
stopifnot(abs(v["change_fifths"])<abs(v["level_fifths"]),abs(v["CAC_changes"])<abs(v["CAC_thirds"]))
compare(proposal,342,"K36 level and change","nearly absent",v[c("level_fifths","change_fifths")],"16","effect size")
compare(proposal,342,"CAC unweighted and matched","substantially weakens",v[c("CAC_thirds","CAC_changes","CAC_extended")],
        "16","same response with changed weights")
report <- do.call(rbind,results)
print(table(report$source,report$kind))
write_precise(report,file.path(out,"97ex_claims.tsv"))
write_precise(data.frame(source=basename(paths),sha256=vapply(paths,file_sha,"",USE.NAMES=FALSE)),
           file.path(out,"97ex_sources.tsv"))
cat(nrow(report),"quantitative checks across the three notes\n")
