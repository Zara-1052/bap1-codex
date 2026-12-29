# verification/rna/check_selected_reports.R
# Which reported RNA and developmental H2AK119ub values can be read
# back from the translated outputs, including their denominators?
# Units   Gene, age interaction, equal-size fit or developmental interval.
# Inputs  Chapters 10, 11, 19 and 65y. No original result tables.
# Outputs verification/rna/reports/{expression,interactions,equal_size,
#         relative_rna,histone_counts,histone_family}.tsv and checks.tsv.
# From research/R in mariner_env run
# Rscript verification/rna/check_selected_reports.R

source("shared/precision.R")
source("verification/rna/check_table.R")
out <- "verification/rna/reports"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rna <- "10_rna/tables"
histone <- "65_histones/06_development/tables"
data.table::setDTthreads(1L)
checks <- list()

# 1. Follow the five genes across the adult workbook and the separate
# length-adjusted transcriptome fits. Absence in a worksheet does not
# mean that no transcripts were measured.
genes <- c("Tet1","Tet2","Tet3","Dnmt1","Dnmt3a")
lab <- read.delim("11_workbooks/tables/adult_genes.tsv")
adult <- read.delim(file.path(rna,"salmon_adult_adjusted_genes.tsv"))
early <- read.delim(file.path(rna,"salmon_p12_adjusted_genes.tsv"))
stopifnot(!any(lab$gene_symbol %in% c("Dnmt1","Dnmt3a","Dnmt3b")))
selected <- function(d,symbols,source) {
  z <- d[d$gene_symbol %in% symbols,]
  stopifnot(!anyDuplicated(z$gene_symbol),setequal(symbols,z$gene_symbol))
  data.frame(source,z[match(symbols,z$gene_symbol),
         c("gene_symbol","log2FoldChange","ci95_low_log2","ci95_high_log2","padj")])
}
workbook <- selected(lab,genes[1:3],"adult workbook")
late <- selected(adult,genes,"adult adjusted")
p12 <- selected(early,"Dnmt1","P12 adjusted")
expression <- rbind(workbook,late,p12)
print(expression)
write_precise(expression,file.path(out,"expression.tsv"))
checks[[1]] <- compare_sheet(round(workbook[c("log2FoldChange","padj")],3),
     data.frame(log2FoldChange=c(.146,.053,.005),padj=c(.150,.793,.986)),"adult Tet workbook")
checks[[2]] <- compare_sheet(round(late[c("log2FoldChange","ci95_low_log2","ci95_high_log2","padj")],3),
     data.frame(log2FoldChange=c(.129,.030,.001,.316,.153),ci95_low_log2=c(-.070,-.136,-.135,.150,-.019),
       ci95_high_log2=c(.327,.197,.137,.482,.325),padj=c(.609,.934,.998,.004,.378)),"adult adjusted")
checks[[3]] <- compare_sheet(data.frame(age=c("P12","adult"),effect=round(c(p12$log2FoldChange,late$log2FoldChange[4]),3),
    padj=round(c(p12$padj,late$padj[4]),4)),
    data.frame(age=c("P12","adult"),effect=c(.361,.316),padj=c(.0038,.0039)),"Dnmt1")

# 2. Restrict to the jointly tested interaction hits, retaining stable
# gene IDs. The interaction is adult minus early genotype log2 change.
joint <- function(label) {
  d <- read.delim(file.path(rna,paste0("salmon_joint_adjusted_",label,".tsv")))
  stopifnot(!anyDuplicated(d$gene_id))
  d
}
a <- joint("adult_genotype")
b <- joint("early_genotype")
test <- joint("genotype_age_interaction")
calls <- subset(test,!is.na(padj) & padj<.05)
hits <- calls[c("gene_id","gene_symbol","padj")]
hits$adult <- a$log2FoldChange[match(hits$gene_id,a$gene_id)]
hits$early <- b$log2FoldChange[match(hits$gene_id,b$gene_id)]
hits$interaction <- calls$log2FoldChange
hits$earlier_larger <- abs(hits$early)>abs(hits$adult)
hits$opposite <- hits$early*hits$adult<0
checks[[4]] <- compare_sheet(data.frame(gene_id=hits$gene_id,coefficient=hits$adult-hits$early),
     data.frame(gene_id=hits$gene_id,coefficient=hits$interaction),"interaction identity",key="gene_id",
     atol=1e-8,rtol=0,signed="coefficient")
checks[[5]] <- compare_sheet(data.frame(family=sum(!is.na(test$padj)),calls=nrow(hits),
     earlier_larger=sum(hits$earlier_larger),opposite=sum(hits$opposite)),
     data.frame(family=17692,calls=398,earlier_larger=119,opposite=212),"interaction counts")
write_precise(hits,file.path(out,"interactions.tsv"))

# 3. Compare the early five-pair fit with every adult subset of
# five. Distinguish filtering by estimated fold from a threshold test.
equal <- read.delim("10_rna/equal_samples/equal_n.tsv")
stopifnot(!anyDuplicated(equal[c("id","model","scope","criterion")]),all(equal$up+equal$down==equal$n))
one_threshold <- function(scope,criterion) {
  d <- equal[equal$scope==scope & equal$criterion==criterion & equal$model=="adjusted",]
  early <- d$n[d$id=="early"]
  late <- d[startsWith(d$id,"adult_"),]
  stopifnot(length(early)==1L,nrow(late)==21L,all(late$per_group==5L))
  data.frame(scope,criterion,early,minimum=min(late$n),maximum=max(late$n),higher=sum(late$n>early))
}
sizes <- rbind(one_threshold("standard","q_only"),one_threshold("standard","q_and_1.5_fold"),
               one_threshold("standard","test_1.5_fold"),one_threshold("common","q_only"))
checks[[6]] <- compare_sheet(sizes[c("early","minimum","maximum","higher")],
      data.frame(early=c(1099,567,79,766),minimum=c(884,565,104,751),maximum=c(1091,650,142,942),
                 higher=c(0,20,21,19)),"21 equal-sized adult fits per criterion")
write_precise(sizes,file.path(out,"equal_size.tsv"))

# 4. The report's external adjustment precedes the additional
# adjustment for RNA abundance. Keep both estimates visible.
r <- read.delim("19_long_genes/tables/relative_effects.tsv.gz")
slopes <- subset(r,kind=="main" & cut==10 & offset==.5 & target=="share" &
                 metric=="intron_minus_junction")
stopifnot(!anyDuplicated(slopes$control))
print(slopes[c("control","n","delta","lo","hi")])
checks[[7]] <- compare_sheet(round(slopes[match(c("none","external"),slopes$control),c("n","delta","lo","hi")],3),
     data.frame(n=c(1219,1218),delta=c(.057,.032),lo=c(.026,.019),hi=c(.088,.046)),"relative RNA")
write_precise(slopes,file.path(out,"relative_rna.tsv"))

# 5. The eligible adult family depends on the sum over twelve
# lab-reference columns before knowing their genotype. Recalculate
# BH in each of four method-by-region families. Join by site and region.
d <- read.delim(file.path(histone,"counts.tsv.gz"))
fit <- read.delim(file.path(histone,"tests.tsv.gz"))
pair <- read.delim(file.path(histone,"paired.tsv.gz"))
metadata <- read.delim(file.path(histone,"libraries.tsv"))
columns <- metadata$sample[metadata$reference=="lab"]
stopifnot(length(columns)==12L,!anyDuplicated(columns),!anyDuplicated(pair$dev_id))
d$enough <- rowSums(d[columns])>=24L
key <- c("dev_id","region")
stopifnot(!anyDuplicated(d[key]),!anyDuplicated(fit[c(key,"method")]))
both <- merge(fit,d[c(key,"group","state","enough")],by=key,all.x=TRUE)
stopifnot(nrow(both)==nrow(fit),nrow(fit)==2L*nrow(d),all(both$eligible==both$enough))
cells <- function(exposed,hit) c(hits=sum(exposed & hit),n=sum(exposed),other_hits=sum(!exposed & hit),other_n=sum(!exposed))
families <- list()
counts <- list()
for (name in c("full","summit")) for (method in c("none","TMM")) {
  x <- both[both$region==name & both$method==method & both$eligible,]
  q <- p.adjust(x$p,"BH")
  checks[[length(checks)+1L]] <- compare_sheet(data.frame(dev_id=x$dev_id,q=q),
       data.frame(dev_id=x$dev_id,q=x$q),paste(name,method,"BH"),key="dev_id",atol=1e-8,rtol=0)
  families[[paste(name,method)]] <- data.frame(region=name,method,n=nrow(x),significant=sum(q<.05),
           max_bh_error=max(abs(q-x$q)))
  if (method!="none") next
  k <- merge(x,pair,by=c("dev_id","group","state"),all.x=TRUE)
  stopifnot(nrow(k)==nrow(x),!anyNA(k$adult_any))
  down <- k$coefficient<0 & k$q<.05
  up <- k$coefficient>0 & k$q<.05
  dev <- k$group=="dn"
  counts[[paste(name,"loss")]] <- cells(dev,down)
  counts[[paste(name,"gain")]] <- cells(k$group=="up",up)
  if (name=="full") {
    m <- k$state=="me3_only"
    counts[["full loss me3 only"]] <- cells(dev[m],down[m])
    outside <- sum(dev & down & !k$adult_any)
    stopifnot(outside==2790L)
    cat(outside,"adult decreases among developmental losses with no adult peak\n")
  }
}
table <- as.data.frame(do.call(rbind,counts))
table$contrast <- rownames(table)
print(table)
checks[[length(checks)+1L]] <- compare_sheet(table,
   data.frame(contrast=c("full loss","full gain","full loss me3 only","summit loss","summit gain"),
     hits=c(4078,5102,2340,1057,2455),n=c(12963,12223,5759,12920,12212),
     other_hits=c(5559,7274,2559,2286,3648),other_n=c(27307,28047,5850,27283,27991)),
   "developmental calls",key="contrast")
write_precise(table,file.path(out,"histone_counts.tsv"))
write_precise(do.call(rbind,families),file.path(out,"histone_family.tsv"))
write_checks(do.call(rbind,checks),file.path(out,paste0("checks",Sys.getenv("CHECK_SUFFIX",""),".tsv")))
