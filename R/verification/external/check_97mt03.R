# Rscript verification/external/check_97mt03.R
# Region summary agreement to 1e-10 covers the 13-significant-digit
# reference and centering against earlier cross-products. Exact sign
# decisions, donor counts, bin keys and displayed decimals.
source("verification/external/meeting_words.R")
support <- table97("region_support")
m <- table97("region_matrix")
omit <- table97("omitted")
tail <- table97("tail_signs")
top <- subset(tail,upper)
high <- table97("tail_bins")
ref <- function(name) read.delim(paste0("../reviews/synthesis_region_check/results/",name,".tsv"))
select_matrix <- function(x) subset(x,population=="all" & female_CG=="F" &
    predictor1=="emseq_CAC" & predictor2=="P13_change" & second_outcome=="share")
first <- select_matrix(ref("response_rank"))
detail <- select_matrix(ref("response_rank_chrom"))
stopifnot(nrow(first)==1L,nrow(omit)==nrow(detail),!anyDuplicated(omit$chrom))
detail <- detail[match(omit$chrom,detail$chrom),]
stopifnot(all(omit$omitted==detail$n_chrom),support$bins==first$bins)
terms <- c("r1_total","r1_second","r2_total","r2_second","det","genome_lo","genome_hi")
q <- subset(ref("quantile_means"),exposure=="emseq_CAC" & low_percent==99)
forms <- c("F_M","F_H","F_T","F_share")
differences <- c(unlist(m)-unname(unlist(first[terms])),
    setNames(omit$determinant-detail$other_chrom_det,omit$chrom),
    unlist(top[forms])-q$mean_y[match(forms,q$outcome)])
print(sort(abs(differences),decreasing=TRUE))
write_precise(data.frame(term=names(differences),delta=differences),
    "verification/external/97mt03_differences.tsv")
stopifnot(max(abs(differences))<1e-10)
joint <- subset(ref("signs"),second=="share" & signs=="T_up_second_down")
for (key in c("average","both")) {
    row <- joint[joint$scope==key,]
    field <- if(key=="average") "joint" else "two"
    stopifnot(identical(tail$n,c(row$rest_n,row$top_n)),
              identical(tail[[field]],c(row$rest_count,row$top_count)))
}
earlier <- read.delim("96_matched_centers/tables/top_CAC_percentile.tsv")
stopifnot(identical(high[c("chrom","start","end")],earlier[c("chrom","start","end")]),
    all(high$joint==(earlier$F_T>0 & earlier$F_share<0)))

a <- function(...) release(8,...)
b <- function(...) html(12,...)
c12 <- function(...) claim("cac",12,"line",...)
c14 <- function(...) claim("cac",14,"line",...)
rows <- rbind(
    a("Comparison","regions","85,645",support$bins),
    a("Comparison","width in kb","25",support$width_kb),
    a("Comparison","CAC versus total","0.392",m$CAC_total),
    a("Comparison","PC1 versus share","0.439",m$PC1_share),
    a("note 1","female batches","two batches",support$batches,2),
    a("note 1","pools per genotype and batch","one pool",support$female_pools/2/support$batches,1),
    a("note 2","pilot animals","four male",support$pilot_controls+support$pilot_mutants,4),
    a("note 3","CAC versus total",".392",m$CAC_total),
    a("note 3","PC1 versus share",".439",m$PC1_share),
    a("note 3","PC1 versus total",".037",m$PC1_total),
    a("note 3","CAC versus share",".009",m$CAC_share),
    a("note 4","determinant",".172",m$contrast),
    a("note 4","lower",".160",m$lower),a("note 4","upper",".184",m$upper),
    b("p 1","regions","85,645",support$bins),b("p 1","width in kb","25",support$width_kb),
    b("p 1","CAC versus total","0.392",m$CAC_total),b("p 1","CAC versus share","0.009",m$CAC_share),
    b("p 2","PC1 versus total","0.037",m$PC1_total),b("p 2","PC1 versus share","0.439",m$PC1_share),
    b("p 3","higher total and lower share","581",top$joint),
    b("p 3","highest percentile","857",top$n),
    c12("regions","85,645",support$bins),c12("width in kb","25",support$width_kb),
    c12("pilot mutants","two male mutants",support$pilot_mutants,2),
    c12("pilot controls","two male controls",support$pilot_controls,2),
    c12("female pools","four separate female",support$female_pools,4),
    c12("mice in pool","three mice",support$per_pool,3),
    c14("CAC versus total",".392",m$CAC_total),c14("CAC versus share",".009",m$CAC_share),
    c14("upper percentile","857",top$n),c14("mean 5mCG change","4.49",top$F_M),
    c14("5hmCG decline","falls 0.53",-top$F_H,.53,2),
    c14("mean total change","3.96",top$F_T),c14("PC1 versus share",".439",m$PC1_share))
save_claims(rows,"03")
