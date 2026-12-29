source("verification/chromatin/discussion/check_display.R")

root <- "../investigations/polycomb/results"
old <- function(name) fread(file.path(root,name),na.strings=c("NA",""))
x <- fresh("three_genes")
z <- old("residue_genes_initial_locations.tsv")
y <- z[,.(landmark,chrom,center,id10,gene,use_me1,held_me1,use_tri,held_tri,use_k,held_k,
      confirmed=confirmed=="higher",log2FoldChange=adult_genotype_change,padj=adult_genotype_q,
      down=adult_genotype_down,low=below,gain)]
fields <- setdiff(names(y),"padj")
# Marker and RNA contrasts allow the same 1e-9 absolute log2
# reduction error as 29re07. Check thresholds and every tiny q.
compare_tables("97c21_genes",x[,..fields],y[,..fields],c("landmark","id10"),
    c("use_me1","held_me1","use_tri","held_tri","use_k","held_k","log2FoldChange"),atol=1e-9,
    thresholds=list(use_me1=-.25,held_me1=-.25,use_tri=-.1,held_tri=-.1,use_k=.1,held_k=.1,log2FoldChange=0))
compare_tables("97c21_q",x[,.(id10,padj)],y[,.(id10,padj)],"id10","padj",rtol=1e-10,thresholds=list(padj=.05))
# The eight-digit 29r18 file passes through a pandas text reader
# before the location table is written. Preserve that operation in
# a separate verification step. Check both releases without relaxing
# equality, including the last decimal place of tiny probabilities.
fields <- c("landmark","level","endpoint_fdr","logFC","FDR")
raw <- read_source(file.path(root,"raw_adult_site_map30.tsv.gz"))
compare_printed("97c21_endpoints",x[,..fields],raw[landmark %in% x$landmark,..fields],"landmark","%.8g")
source("shared/formats.R")
pd <- reticulate::import("pandas",convert=FALSE)
transfer <- pd$read_csv("29_raw/tables/precision/raw_adult_site_map30.tsv.gz",
                     sep="\t",usecols=as.list(fields))
text <- reticulate::py_to_r(transfer$to_csv(sep="\t",index=FALSE,na_rep="NA"))
one <- as.data.table(read.delim(text=text,colClasses="character"))
two <- as.data.table(read.delim(file.path(root,"residue_genes_initial_locations.tsv"),
              colClasses="character",na.strings=c("","NA")))
compare_tables("97c21_serialized",one[landmark %in% x$landmark,..fields],two[,..fields],"landmark")
names10 <- read_source("../investigations/rna/tables/salmon_joint_adjusted_adult_genotype.tsv")
compare_tables("97c21_symbols",x[,.(id10,rna_symbol,baseMean)],
     names10[gene_id %in% x$id10,.(id10=gene_id,rna_symbol=gene_symbol,baseMean)],"id10","baseMean",rtol=1e-12)
print(x[gene!=rna_symbol,.(landmark,id10,gene,rna_symbol)])
codes <- old("residue_rotation_codes.tsv.gz")
compare_tables("97c21_codes",x[,.(id10,landmark,code)],codes[,.(id10,landmark,code=code_0)],c("id10","landmark"))
d <- fresh("three_donors")
pools <- fread("../investigations/cohorts/results/k36_to_pools.tsv",colClasses=list(character="dob"))
for (name in c("k36me2","k36me3")) {
   field <- if(name=="k36me2") "me2" else "me3"
   selected <- d[,.(tag,sex,condition,rep,dob,sample,batch,
      track=get(paste0("track_",field)),mismatch=get(paste0("mismatch_",field)))]
   compare_tables(paste0("97c21_",name),selected,pools[mark==name,names(selected),with=FALSE],"tag")
}
p <- "three_rates.tsv"
a <- fresh("three_rates")[confirmed==TRUE]
b <- fresh("three_rates")[confirmed==FALSE]
stopifnot(a$low_gain==a$gain,a$low==a$n,b$low_gain==z[confirmed!="higher",sum(below & gain)])
census <- fresh("three_selection")
f <- "three_selection.tsv"
g <- "three_donors.tsv"
rows <- list(
 claim("K109","eligible genes","760",nrow(x),-1,"three_genes.tsv","genes"),
 claim("K109","confirmed sites","44",a$n,-1,p,"genes"),
 claim("K113","confirmed lower RNA","35",a$down,-1,p,"genes"),
 claim("K113","confirmed genes","44",a$n,-1,p,"genes"),
 claim("K113","confirmed rate","79.5%",a$percent,1,p,"percent"),
 claim("K114","other lower RNA","213",b$down,-1,p,"genes"),
 claim("K114","other genes","716",b$n,-1,p,"genes"),
 claim("K114","other rate","29.7%",b$percent,1,p,"percent"),
 claim("K118","low mutant H3K27me3","44",a$low,-1,p,"sites"),
 claim("S16","eligible genes","760",census$eligible,-1,f,"genes"),
 claim("S16","confirmed RNA down","35",a$down,-1,p,"genes"),
 claim("S16","confirmed genes","44",a$n,-1,p,"genes"),
 claim("S16","remaining RNA down","213",b$down,-1,p,"genes"),
 claim("S16","remaining genes","716",b$n,-1,p,"genes"),
 claim("S16","RNA FDR threshold","0.05",census$fdr_below,-1,f,"FDR"),
 claim("S16n2","adult joint-model cutoff",".05",census$fdr_below,-1,f,"FDR"),
 claim("S16n3","confirmed raw rate","80%",a$percent,0,p,"percent"),
 claim("S16n3","other raw rate","30%",b$percent,0,p,"percent"),
 claim("S16n4","identified lower RNA","35",a$down,-1,p,"genes"),
 claim("S16n4","all lower RNA","248",sum(x$down),-1,"three_genes.tsv","genes"),
 claim("S16n4","low benchmark","44",a$low,-1,p,"sites"),
 claim("S16n4","low but increasing","21",a$low_gain,-1,p,"sites"),
 claim("S16n5","shared K36 donor tags","12",uniqueN(d$tag),-1,g,"mice",
       "Four evoC pools. Tag 3193 has a genotype filename conflict in H3K36me2."),
 claim("S16n5","evoC batch","batch 2",unique(d$batch),-1,g,"batch",target=2))
save_checks("97c21",do.call(rbind,rows))
