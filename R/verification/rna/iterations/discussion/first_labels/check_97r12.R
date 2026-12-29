# verification/rna/check_97r12.R
# Rscript verification/rna/check_97r12.R from research/R in mariner_env
# Test the recorded strings in both versions at their own printed precision.
# Data cells and note values below originate in the numbered sections.
source("shared/precision.R")
source("shared/geo_records.R")
input <- "97_rna_discussion/tables"
slides <- "../discussion/astra-lab-meeting/build"
publication <- file.path(slides,"release/inventory.json")
older <- "../discussion/BAP1-lab-meeting.html"
commentary <- "../discussion/cac.md"
original <- file.path(slides,"interpretation.mjs")
records <- jsonlite::read_json(publication,simplifyVector=FALSE)
web <- xml2::read_html(older,encoding="UTF-8",options=c("RECOVER","NONET"))
js <- readLines(original,encoding="UTF-8")
cac <- readLines(commentary,encoding="UTF-8")
actual <- list()
proof <- "verification/rna"
read <- function(name,...) read.delim(file.path(input,paste0(name,".tsv")),check.names=FALSE,...)
text <- function(name) read(paste0("meeting_",name),colClasses="character")
notes <- read("meeting_notes")
n <- function(quantity) {
  i <- which(notes$quantity==quantity)
  stopifnot(length(i)==1L)
  notes$value[i]
}
label <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
cardinal <- function(x) c("one","two","three","four","five","six","seven","eight")[x]
html <- function(id,selector) {
  xml2::xml_text(xml2::xml_find_all(web,paste0("//section[@id='s",id,"']//",selector)))
}
# Require each observed string on the same slide, or the corresponding
# CAC discussion line. Verify that the release content is also in the
# named source block, so a different slide cannot satisfy the comparison.
locate <- function(version,id,field,wording,pattern,item,disposition="matched",replacement=pattern) {
  stopifnot(length(wording)==1L,length(pattern)==1L,nzchar(pattern))
  if (!grepl(pattern,wording,fixed=TRUE)) stop(version," ",id," ",field," missing ",pattern,"\n",wording)
  where <- NA_integer_
  if (version=="release") {
    rows <- switch(as.character(id),"15"=4:11,"17"=18:23,"18"=24:31,"19"=32:39,"30"=125:130)
    matched <- rows[grepl(pattern,js[rows],fixed=TRUE)]
    if (!length(matched)) stop("Missing source content in ",id," ",pattern)
    where <- matched[1]
  }
  if (version=="CAC note") where <- as.integer(field)
  actual[[length(actual)+1L]] <<- data.frame(version,slide=id,field,item,source_line=where,
                          located=pattern,regenerated=replacement,disposition)
}
current <- function(id,field,pattern,item) {
  x <- records[[id]]
  content <- if (startsWith(field,"n")) x$n[[as.integer(sub("n","",field))]] else x[[field]]
  locate("release",id,field,content,pattern,item)
}
early <- function(id,pattern,item) {
  content <- paste(html(id,"main"),collapse=" ")
  locate("HTML",id,"main",content,pattern,item)
}
entry <- function(id,i,j,value,label) {
  field <- paste0("row",i," column",j)
  stored <- records[[id]]$data[[i+1L]][[j]]
  stopifnot(identical(value,stored))
  locate("release",id,field,stored,value,label)
}
old_entry <- function(id,i,j,value,label) {
  x <- html(id,paste0("table/tr[",i+1L,"]/td[",j,"]"))
  stopifnot(identical(value,x))
  locate("HTML",id,paste0("row",i," column",j),x,value,label)
}

# 1. The same adult contrast occurs in a six-row and a three-row table.
long <- text("long")
for (i in seq_len(nrow(long))) for (j in 1:3) entry(15,i,j,long[[j]][i],long$readout[i])
current(15,"sub",sprintf("%d Brd4-sensitive genes minus those in %d Etv1-sensitive genes",
                         n("Brd4"),n("Etv1")),"exclusive panels")
current(15,"n2","≥100 kb","length rule")
current(15,"n2",paste("Balance",n("features"),"reference features"),"balanced variables")
current(15,"n2",sprintf("%.1f and %.1f",n("Brd4_effective"),n("Etv1_effective")),"effective sizes")
current(15,"n4",sprintf("%d RNA animals, %d H3K27ac libraries, %d ubiquitin libraries and %d DNA pools",
                          n("RNA"),n("H3K27ac"),n("H2AK119ub"),n("DNA")),"samples per genotype")
current(15,"n5","different RNA compartments","distinct source assays")
early(21,sprintf("%d versus %d matched long genes",n("Brd4"),n("Etv1")),"exclusive panels")
magnitude <- sub(" .*","",long$difference)
old_entry(21,1,2,paste(magnitude[3],"and",long$difference[2]),"nuclear RNA and H3K27ac")
old_entry(21,2,2,long$difference[1],"H2AK119ub")
old_entry(21,3,2,paste(magnitude[4],"and",long$difference[5]),"5mCG and 5hmCG")
early(21,"ribosome-associated and nuclear RNA","distinct source assays")
support <- read("signature_models")
matched <- subset(support,stage=="adult" & matching=="plus_normal_specificity")
stopifnot(matched$ci_low[matched$panel=="brd4"]>0,matched$ci_low[matched$panel=="etv1"]<0,
          matched$ci_high[matched$panel=="etv1"]>0)
early(21,"Normal maturation and granule representation","state adjustment changes the support")

# 2. Retain the distinct eligibility conditions for prevalence and
# cross-chromosome prediction. Correct only the width-qualified note.
windows <- read("meeting_cac")
gain <- subset(windows,subset=="noncre" & group=="up")
loss <- subset(windows,subset=="noncre" & group=="down")
below <- subset(windows,subset=="noncre" & group=="invariant")
empty <- subset(windows,subset=="noCG" & group=="up")
fixed_gain <- subset(windows,subset=="exact401" & group=="up")
fixed_loss <- subset(windows,subset=="exact401" & group=="down")
ratio <- function(x,field="n_increase") paste(label(x[[field]]),"of",label(x$n_with_sites))
current(17,"lead",ratio(gain),"gain")
current(17,"body",gain$increase_percent,"gain percent")
current(17,"body",ratio(loss,"n_decrease"),"loss")
current(17,"end",sprintf("from %.3f to %.3f",n("before_R2"),n("after_R2")),"two pooled held-out R2")
current(17,"n2","DiffBind FDR .05","selection by GST")
current(17,"n3",ratio(empty),"zero reference CpGs")
current(17,"n4",paste(label(n("prediction_windows")),"eligible windows"),"model support")
stopifnot(n("R2_ratio")>1,n("R2_ratio")<2)
early(23,ratio(gain),"gain")
early(23,ratio(loss,"n_decrease"),"loss")
early(23,ratio(empty),"zero reference CpGs")
early(23,paste0(label(below$n_with_sites)," below-cutoff windows, ",label(below$n_increase)),"measured below cutoff")
locate("CAC note",17,"22",cac[22],"401 bp windows","width definition",
       "corrected: full count uses all widths","tested GST intervals")
for (side in c("gain","loss")) {
  a <- if (side=="gain") gain else loss
  b <- if (side=="gain") fixed_gain else fixed_loss
  field <- if (side=="gain") "n_increase" else "n_decrease"
  locate("CAC note",17,"22",cac[22],ratio(a,field),side,
         "sensitivity: only exact 401 bp",ratio(b,field))
}
locate("CAC note",17,"22",cac[22],ratio(empty),"zero reference CpGs")
locate("CAC note",17,"24",cac[24],sprintf("about %.0f%%",n("neighbor_percent")),"CAC to CTC ratio change")

# 3. Intervals use the historical high-precision conditional roots for
# the two earlier populations, a chromosome omission interval for local.
gst <- text("gst")
for (i in 1:3) {
  entry(18,i,2,gst$gain[i],gst$gene_definition[i])
  entry(18,i,3,gst$other[i],gst$gene_definition[i])
  entry(18,i,4,paste0(gst$odds[i],"  (",gst$lower[i],"–",gst$upper[i],")"),gst$gene_definition[i])
  old_entry(31,i,2,gsub(" ","",gst$gain[i]),gst$gene_definition[i])
  old_entry(31,i,3,gsub(" ","",gst$other[i]),gst$gene_definition[i])
  old_entry(31,i,4,paste0(gst$odds[i]," [",gst$lower[i],", ",gst$upper[i],"]"),gst$gene_definition[i])
}
current(18,"n2","sign and FDR could come from different peaks","four reclassified peaks")
current(18,"n3",paste(label(n("measured_symbols")),"unique jointly measured symbols"),"nearest eligibility")
current(18,"n3",paste("falls to",gst$odds[2]),"nearest odds")
current(18,"n4",paste(cardinal(n("pools")),"pools, sex and batch"),"local DNA model")
current(18,"n5","last omits chromosomes","local interval")
early(31,paste("Retire",gst$odds[1]),"historical estimate")
local <- read("gst_local_magnitudes")
stopifnot(local$pool_lo[local$mark=="mc"]>0,local$pool_lo[local$mark=="hmc"]<0,
          local$pool_hi[local$mark=="hmc"]>0)
early(31,"larger 5mCG gain","local continuous measurements")

# 4. Every numerical Tet field is gene-level. Compare the written slide
# unit separately and preserve the original title in the check record.
tet <- text("tet")
locate("release",19,"table header",records[[19]]$data[[1]][[1]],"Transcript","analysis unit",
       "clarified: one gene per row",names(tet)[1])
for (i in 1:3) {
  for (j in 1:5) entry(19,i,j,tet[[j]][i],tet$Gene[i])
  for (j in 1:3) old_entry(34,i,j,tet[[j]][i],tet$Gene[i])
  old_entry(34,i,4,paste0(tet$refit[i]," [",sub(" to ",", ",tet$interval[i]),"]"),tet$Gene[i])
}
current(19,"take",paste(cardinal(n("per_group")),"adult animals per genotype"),"group size")
current(19,"n3",paste("same",n("adult_samples"),"libraries"),"sample count")
current(19,"n3","BH q < .05","original full family")
current(19,"n4",sprintf("P%d–P%d",n("youngest"),n("oldest")),"age range")
early(34,paste("same",n("adult_samples"),"adult libraries"),"group total")
early(34,paste(label(n("positive_H")),"of",label(n("complete_labels"))),"apparent complete losses")
dnmt <- subset(read("tet_refits"),gene_symbol=="Dnmt1" & route=="retained")
stopifnot(nrow(dnmt)==2L,all(dnmt$lfc>0 & dnmt$q<.05))
early(34,"Dnmt1 RNA rises at both ages","two adjusted estimates")

# 5. Distinguish testing the fold cutoff from filtering an estimate.
rna <- read("meeting_rna")
only <- subset(rna,scope=="standard" & criterion=="q_only")
point <- subset(rna,scope=="standard" & criterion=="q_and_1.5_fold")
fixed <- subset(rna,scope=="common" & criterion=="q_and_1.5_fold")
current(30,"sub",paste(cardinal(n("young_per_group")),"animals per genotype and",
                         n("adult_subsets"),"overlapping adult subsets"),"five of seven")
current(30,"take",sprintf("%d early genes and a median %d adult",point$early,point$median),"point threshold")
current(30,"take",sprintf("%s genes, the counts are %d and %d",label(n("n_common")),
                         fixed$early,fixed$median),"common family")
current(30,"n1",paste("full adult",cardinal(n("adult_per_group")),"per genotype"),"full cohort")
current(30,"n2",paste(label(only$early),"early versus",label(only$adult),"adult"),"unrestricted calls")
current(30,"n2",paste("adult median of",only$median),"same size")
current(30,"n2","1.5-fold estimate","point threshold")
current(30,"n3",sprintf("%d of %d subsets, with %d–%d adult calls",point$higher,n("adult_subsets"),
                         point$minimum,point$maximum),"both filters together")
current(30,"n3","formally tests the fold threshold","different null")
early(35,sprintf("%d five-of-seven adult subsets",n("adult_subsets")),"equal-size subsets")
early(35,sprintf("%s calls versus %s–%s adult",label(only$early),label(only$minimum),label(only$maximum)),
      "q only")
early(35,sprintf("%d versus median %d",point$early,point$median),"point threshold")
early(35,sprintf("%s jointly eligible genes, %d versus %d",label(n("n_common")),fixed$early,fixed$median),
      "common family")
recurring <- read("rna_recurring")
stopifnot(all(recurring$genome_lo[recurring$metric=="diff"]>0))
early(35,"Recurring effects also grow","age products")
current(30,"n4","larger recurring effects","age products")
report <- do.call(rbind,actual)
print(table(report$version,report$slide))
print(report[report$disposition!="matched",])
write_precise(report,file.path(proof,"97r12.tsv"))
files <- c(original,publication,older,commentary)
write_precise(data.frame(file=files,sha256=vapply(files,file_sha,"",USE.NAMES=FALSE)),
              file.path(proof,"97r12_sources.tsv"))
