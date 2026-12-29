# 29_specificity/section_29sp03_common_positions.R
# How can independent normal and adult laboratory assays be compared on the same positions?
# Unit    an H3K27me3 reference window, oriented gene segment or H2AK119ub summit, rounded to four 1 kb tiles
# Inputs  29sp01 locations, 29gt01 TRAP expression, 29j active gains, 03 annotations, 34 regional RNA and 29c04 masks
# Outputs 29_specificity/tables/ common_positions.tsv.gz, reference_classes.tsv and expressed_reference.tsv.gz
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp03_common_positions.R

library(data.table)
setDTthreads(1L)
source("29_specificity/reference_panels.R")
out <- specific_root
regions <- fread(file.path(out,"measurement_windows.tsv.gz"))
trap <- fread("29_gene_timing/tables/trap_scores.tsv.gz")
focus <- fread("29_joint/tables/joint_sites_all.tsv.gz")
genes <- fread("03_regions/tables/all_genes.tsv.gz")
masks <- readRDS("29_coding/tables/masks.rds")
files <- anchor_paths()
fields <- c("landmark","chrom","center","region","part")
expression <- c("P7_Math1","P7_Neurod1","P21_Neurod1")

# 29sp03.1  Restrict the transcribed controls using the earlier independent assay ----
# Require a high control workbook value and no other annotated
# gene in the extended span. Keep body segments two and nine.
# A reference gene must reach five TRAP counts per million in
# every developmental panel to qualify for the two active groups.
group <- gene_groups(regions[region=="gene"])
body <- regions[landmark %in% group$high_alone & part %in% c("body2","body9")]
m <- match(body$ensembl,trap$ensembl)
body[,(expression):=trap[m,expression,with=FALSE]]
body[,constitutive:=rowSums(.SD>=5,na.rm=TRUE)==length(expression),.SDcols=expression]
print(body[,.(genes=.N,expressed=sum(constitutive),missing_TRAP=sum(is.na(P21_Neurod1))),by=part])
extra <- c(fields,"constitutive","name","wb_ctrl","ensembl",expression)
write_precise(body[,..extra],file.path(out,"expressed_reference.tsv.gz"))

# 29sp03.2  Recount exclusions on rounded coordinates ----
# Coordinates within 500 bp of a grid edge move to that edge.
# At an exact halfway point use the higher edge. The 4,000 bp
# window loses the additional terminal base used in 29sp01.
focus[,c("region","part"):=list("ub","center")]
d <- rbind(regions[region=="reference",..fields],body[,..extra],focus[,..fields],fill=TRUE)
d[,midpoint:=((center+500L)%/%1000L)*1000L]
d[,c("start","end"):=list(midpoint-2000L,midpoint+2000L)]
d[,clean:=clear_of_masks(d,masks)]
d[,gene_free:=touching(d,genes)==0L]
ac <- lapply(files[c("normal_ac","epi_ac","epi_ac_mut")],read_intervals)
d[,acetylated:=Reduce("|",lapply(ac,function(y)touching(d,y)>0L))]
d <- regional_counts(d)
d[,overlaps_ub:=touching(d,d[region=="ub"])>0L]

# 29sp03.3  An expression-negative control must also avoid the tested summits ----
# Requiring no supporting RNA bins is distinct from finding no
# reads in the 4 kb interval. The later RNA recount tests the latter.
d[,quiet:=region=="reference" & clean & gene_free & !acetylated & !overlaps_ub & n_read_max==0L]
d[,active3prime:=region=="gene" & part=="body9" & constitutive & clean]
d[,active5prime:=region=="gene" & part=="body2" & constitutive & clean]
stopifnot(!anyDuplicated(d,by=c("landmark","part")),sum(d$active3prime)==sum(d$active5prime))
check <- d[,.(n=.N,clean=sum(clean),gene_free=sum(gene_free),without_ac=sum(!acetylated),
               no_reads=sum(n_read_max==0),quiet=sum(quiet),active3=sum(active3prime),active5=sum(active5prime)),by=region]
print(check)
print(d[quiet==TRUE,.(landmark,chrom,start,end,center,midpoint)][1:3])
write_precise(check,file.path(out,"reference_classes.tsv"))
write_precise(d,file.path(out,"common_positions.tsv.gz"))
cat("Saved",nrow(d),"rounded coordinates in",out,"\n")
