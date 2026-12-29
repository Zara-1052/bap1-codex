# From research/R run   Rscript verification/rna/check_16z.R
source("verification/rna/check_table.R")
out <- "16_external_rna/audit"
root <- "../reviews/opus_audit/astra_unreviewed"
study <- "../investigations/perturbation_rna/results/stages/TRAP_KD"
checks <- list()
for (name in c("perturbation_L1.tsv","perturbation_brd4_population.tsv")) {
  x <- read.delim(file.path(out,name))
  for (k in names(x)[vapply(x,is.double,logical(1))]) x[[k]] <- sprintf("%.4f",x[[k]])
  checks[[name]] <- compare_sheet(x,file.path(root,"results",name),name,key = "stage")
}
# The verifier printed the joint-table summary to three decimal places.
lines <- readLines(file.path(root,"verify/logs/v_small_checks.log"))
start <- grep("^ +baseline",lines)
reference <- read.table(text = lines[start+(0:8)],header = TRUE)
reference$statistic <- rownames(reference)
summary <- read.delim(file.path(out,"baseline_summary.tsv"))
for (k in setdiff(names(summary),"statistic")) summary[[k]] <- round(summary[[k]],3)
checks$summary <- compare_sheet(summary,reference,"baseline","statistic")
source_lines <- readLines(file.path(root,"logs/perturbation_brd4_population.log"))
source_lines <- grep("max |diff|",source_lines,value = TRUE,fixed = TRUE)
fields <- strsplit(source_lines," ")
comparison <- data.frame(stage = sapply(fields,"[",1L),max_abs = sapply(fields,"[",7L),n = sapply(fields,"[",9L))
checks$source <- compare_sheet(file.path(out,"bap1_source.tsv"),comparison,"bap1_source","stage")
# The five exploratory alternatives were printed without a saved table.
lines <- readLines(file.path(root,"logs/perturbation_variant.log"))
rows <- lines[grepl("np.float64",lines,fixed = TRUE)]
fields <- c("r_brd4","r_etv1","r_top")
r <- regmatches(rows,gregexpr("(?<=np.float64\\()[-0-9.]+",rows,perl = TRUE))
reported <- as.data.frame(do.call(rbind,lapply(r,as.numeric)))
names(reported) <- fields
versions <- read.delim(file.path(out,"adjustment_versions.tsv"))
checks$variants <- compare_sheet(round(versions[1:5,fields],4),reported,"variants")
# Compare the restored original design specifications with all three
# full-precision study correlations and the direct Brd4-minus-Etv1 difference.
old <- read.delim(file.path(study,"full_exon_partial_correlations.tsv"))
base <- subset(old,stage == "adult" & length_group == "all" & model == "normal_specificity")
get_r <- function(pair,field) base[[field]][base$pair == pair]
joint <- data.frame(model = "joint_deciles",n = unique(base$n),r_brd4 = get_r("etv1_minus_brd4","pearson_second"),
     r_etv1 = get_r("etv1_minus_brd4","pearson_first"),r_top = get_r("etv1_minus_top1_2b","pearson_second"),
     diff_brd4_etv1 = -get_r("etv1_minus_brd4","difference"))
pooled <- read.delim(file.path(study,"core_pooled_normal_correlations.tsv"))
pooled <- subset(pooled,stage == "adult" & population == "all")
results <- lapply(split(pooled,pooled$model),function(d) {
  r <- setNames(d$pearson,d$panel)
  data.frame(model = unique(d$model),n = unique(d$n),r_brd4 = r["brd4"],r_etv1 = r["etv1"],
             r_top = r["top1_2b"],diff_brd4_etv1 = -r["etv1_minus_brd4"],row.names = NULL)
})
restored <- rbind(joint,do.call(rbind,results))
checks$restored <- compare_sheet(versions[6:8,names(restored)],restored,"restored","model",atol = 1e-9,rtol = 1e-9)
# Reconstruct the two candidate sets independently from the archived inputs.
read_archived <- function(f) data.table::fread(file.path("../investigations/perturbation_rna/results",f),
    data.table = FALSE,nThread = 1,na.strings = c("","NA"))
all_three <- read_archived("stages/TRAP_KD/full_exon_joint_gene_effects.tsv.gz")
expected <- transform(all_three,loss = brd4 <= -.585,significant = brd4_q < .01 & brd4 < 0,down = q < .05 & bap1 < 0)
actual <- read.delim(file.path(out,"common_membership.tsv.gz"))
checks$common <- compare_sheet(actual,expected[names(actual)],"common",c("stage","gid"))
b <- read_archived("bap1_effects.tsv.gz")
external <- read_archived("public_de/brd4_effects.tsv.gz")
external$gid <- sub("\\.[0-9]+$","",external$gene_id)
b <- subset(b,stage %in% c("adult","p12") & chrom %in% paste0("chr",1:19) & biotype == "protein_coding" &
                 baseline >= 10 & !is.na(bap1) & !is.na(q))
both <- merge(b,external[external$control_CPM >= 1,c("gid","logFC","FDR")],by = "gid")
both <- transform(both,loss = logFC <= -.585,gain = logFC >= .585,significant = FDR < .01 & logFC < 0,
                  background = !(FDR < .01 & logFC != 0),down = q < .05 & bap1 < 0,
                  all_three = paste(stage,gid) %in% paste(all_three$stage,all_three$gid))
checks$brd4 <- compare_sheet(read.delim(file.path(out,"brd4_membership.tsv.gz")),both,"brd4",c("stage","gid"))
write_checks(do.call(rbind,checks),"verification/rna/16z.tsv")
