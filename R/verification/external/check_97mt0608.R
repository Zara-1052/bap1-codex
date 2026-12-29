# Rscript verification/external/check_97mt0608.R
# Exact counts, regions, call identities and printed decimals. Use the
# earlier tolerances for odds (1e-12), 10-digit chemical effects (1e-9),
# geometric expectations (1e-8 pair) and 11-digit fixed rates (1e-8 point).
suppressPackageStartupMessages(library(dplyr))
source("verification/external/meeting_words.R")
original <- function(name) read.delim(file.path("../reviews/final",name))
odds <- table97("peak_odds")
genes <- table97("gene_balance")
fixed <- table97("fixed_intervals")
placed <- table97("relocations")
summary <- table97("pool_calls")
edges <- table97("peak_edges")
altered <- table97("adult_changed_peaks")
spans <- table97("gene_spans")
eq <- table97("reciprocal")
peak <- original("coordinates/adult_peaks_enrichment.tsv") %>%
    filter(family=="updated",subset=="all",group=="K119ub_Up",mark %in% odds$mark)
peaks <- left_join(odds,peak,by=c("mark","n"),relationship="one-to-one")
stopifnot(nrow(peaks)==2L,with(peaks,all(up==agree,reference==ref_agree,reference_n==ref_n)))
chemical <- read.delim("../investigations/discordance/results/composition.tsv") %>%
    filter(unit=="genes",group=="long_clear",metric %in% names(genes))
stopifnot(nrow(chemical)==5L,all(chemical$n==genes$n))
d <- unlist(genes[chemical$metric])-chemical$mean
orientation <- left_join(placed,original("histone/pair_expectations.tsv"),
    by=c("study","geometry","query","target","n","hit_peaks","pairs"),
    suffix=c("",".old"),relationship="one-to-one")
stopifnot(nrow(orientation)==4L,all(orientation$archived_hits==orientation$archived_hits.old))
historical <- original("histone/enrichment.tsv") %>%
    filter(norm=="none",group=="dn",response=="dn",scope %in% c("all","me3_only"))
direct <- left_join(fixed,historical,by=c("region","scope","n","hit"="hits",
    "others"="ref_hits","other_n"="ref_n"),suffix=c("",".old"),relationship="one-to-one")
stopifnot(nrow(direct)==4L)
deltas <- data.frame(comparison=c("odds and endpoints","chemistry","pair expectations","fixed intervals"),
    maximum=c(with(peaks,max(abs(c(odds-OR,lower-lo,upper-hi)))),max(abs(d)),
    with(orientation,max(abs(c(prefix_expected-prefix_expected.old,legal_expected-legal_expected.old)))),
    with(direct,max(abs(c(pct-pct.old,other_pct-ref_pct,excess-diff_pp))))),
    tolerance=c(1e-12,1e-9,1e-8,1e-8))
print(deltas)
write_precise(deltas,"verification/external/97mt0608_differences.tsv")
stopifnot(all(deltas$maximum<=deltas$tolerance))

# Recover the three different P12 families by gene. An altered row
# should never be hidden by replacing it with another called gene.
members <- read.delim("97_meeting/tables/P12_decisions.tsv.gz")
models <- read.delim("../investigations/assay_model/results/P12_genes_exact_models.tsv.gz") %>%
    filter(mark=="mc",method=="edgeR")
j <- match(members$source_idx,models$source_idx)
stopifnot(length(j)==nrow(models),!anyNA(j),!anyDuplicated(j),
    all(members$called==(models$q[j]<.05)),all(members$loss==(models$q[j]<.05 & models$estimate[j]<0)))
old <- read.delim("../investigations/assay_model/results/P12_exact_tested.tsv") %>%
    filter(unit=="genes",mark=="mc",subset=="autosomes")
stopifnot(all(old$n==summary$genes),
    all(old$called[match(c("original","binomial","edgeR"),old$model)]==
        c(summary$released,summary$autosomal,summary$edgeR)),
    old$lower[old$model=="edgeR"]==summary$edgeR_loss,summary$drop>.75,summary$drop_from_release>.75)
for_plate <- original("coordinates/flow.tsv") %>% filter(stage=="P12",unit=="peaks") %>%
    group_by(category) %>% summarise(before=sum(original_covered),after=sum(new_covered),.groups="drop")
stopifnot(nrow(inner_join(edges,for_plate,by=c("Annotation"="category","before","after")))==nrow(edges))
old_changes <- original("coordinates/changed_calls.tsv") %>% filter(stage=="adult",unit=="peaks",
    Annotation=="K119ub_Up")
keys <- c("row_id","chrom","zero_based_start","exclusive_end","mark","original_call","call")
stopifnot(nrow(altered)==2,nrow(old_changes)==2,nrow(inner_join(altered,old_changes,by=keys))==2L,
    setequal(altered$mark,c("mc","modc")),all(altered$original_call==1),all(altered$call==0))
equiv <- original("coordinates/equivalence.tsv") %>% filter(version=="restored",margin==1)
stopifnot(eq$genes==equiv$n,eq$within==equiv$point_inside,eq$equivalent==equiv$equivalent)

# Match numbers to their own table cells. The prefix and legal
# expectations are means printed to the nearest pair.
t <- subset(odds,mark=="modc")
m <- subset(odds,mark=="mc")
a <- function(...) html(7,...)
b <- function(...) html(11,...)
d <- function(...) html(29,...)
e <- function(...) html(30,...)
f <- function(...) html(32,...)
g <- function(...) html(33,...)
up <- subset(placed,query=="Dev_up")
dn <- subset(placed,query=="Dev_dn")
whole <- subset(fixed,region=="full" & scope=="all")
sites <- read.delim("97_meeting/tables/developmental_sites.tsv.gz")
summit <- subset(sites,region=="summit")
donors <- read.delim("85_region_review/tables/donors.tsv")
stopifnot(all(fixed$excess[fixed$region=="summit" | fixed$scope=="me3_only"]<0))
rows <- bind_rows(
    a("td 2","total increases","5,466",t$up),a("td 2","adult gain peaks","16,471",t$n),
    a("td 3","reference increases","2,219",t$reference),a("td 3","reference peaks","19,085",t$reference_n),
    a("td 4","total odds ratio","3.78",t$odds),a("td 4","lower","3.38",t$lower),
    a("td 4","upper","4.22",t$upper),a("td 6","M increases","4,967",m$up),
    a("td 6","adult gain peaks","16,471",m$n),a("td 7","reference increases","2,243",m$reference),
    a("td 7","reference peaks","19,085",m$reference_n),a("td 8","M odds ratio","3.24",m$odds),
    a("td 8","lower","2.97",m$lower),a("td 8","upper","3.54",m$upper),
    a("p 1","q cutoff","0.05",t$alpha),a("p 1","M decreases","1,291",m$down),
    b("th 1","long genes","3,171",genes$n),b("td 2","composition","+1.21",genes$composition),
    b("td 4","amount","−0.05",genes$amount),b("td 6","M change","+1.16",genes$M),
    d("td 2","gain pairs","4,559",up$pairs),d("td 3","prefix mean","431",up$prefix_expected,decimals=-1L),
    d("td 4","legal mean","2,737",up$legal_expected,decimals=-1L),
    d("td 6","loss pairs","1,003",dn$pairs),d("td 7","prefix mean","118",dn$prefix_expected,decimals=-1L),
    d("td 8","legal mean","3,279",dn$legal_expected,decimals=-1L),
    e("p 2","developmental loss","31.5",whole$pct),e("p 2","other","20.4",whole$other_pct),
    e("p 3","summit width","401",unique(summit$tested_width)),
    f("p 1","autosomal binomial calls","4,974",summary$autosomal),f("p 1","tested","20,098",summary$genes),
    f("p 1","paired edgeR","1,178",summary$edgeR),f("p 2","paired declines","1,073",summary$edgeR_loss),
    f("p 3","P12 pools per genotype","four pools",summary$pools,4),
    g("td 2","summit width","401",unique(edges$width)),g("td 3","original","31,561",sum(edges$before)),
    g("td 3","restored","31,583",sum(edges$after)),g("td 6","affected gains","One gain",n_distinct(altered$row_id),1),
    g("td 9","autosomal coding spans","20,593",sum(spans$n)),
    g("p 1","adult pools","four",length(unique(donors$sample[donors$condition_donor=="ctrl"])),4),
    g("p 1","animals per pool","three-mouse",unique(as.integer(table(donors$sample))),3),
    g("p 1","reciprocal","5,559",eq$genes),g("p 1","one-point equivalence","179",eq$equivalent))
save_claims(rows,"0608")
