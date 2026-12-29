# verification/rna/check_69gd17.R
# Rscript verification/rna/check_69gd17.R from research/R in mariner_env
# The old audit file prints eleven significant digits, covering signed
# values up to 15 points. Allow 1e-9 for that format, 1e-10 for the
# 12-digit shared coefficients. Every key, label and count must agree.
source("shared/precision.R")
out <- "69_granule_dna/figures"
archive <- "../investigations/granule_dna/results"
actual <- read.delim(file.path(out,"figure_checks.tsv"))
ref <- read.delim(file.path(archive,"figure_checks.tsv"))
fields <- c("value","lo","hi")
stopifnot(nrow(actual)==495L,identical(names(actual),names(ref)),
          identical(actual[setdiff(names(actual),fields)],ref[setdiff(names(actual),fields)]))
delta <- abs(as.matrix(actual[fields])-as.matrix(ref[fields]))
stopifnot(max(delta)<=1e-9)
a <- read.delim(file.path(out,"development_a.tsv"),colClasses=c(assay="character",label="character"))
b <- read.delim(file.path(out,"development_b.tsv"),colClasses=c(assay="character",label="character"))
c <- read.delim(file.path(out,"development_c.tsv"),colClasses=c(label="character"))
first <- subset(ref,mode=="main" & method=="aligned" & group!="gain_minus_loss" & stage!="change")
second <- subset(ref,method=="aligned" & group=="gain_minus_loss" & stage=="change")
stopifnot(nrow(a)==4L,nrow(b)==11L,nrow(c)==6L,identical(a$group,first$group),
          identical(a$stage,first$stage),identical(b$mode,second$mode),
          all(a$x==(first$stage=="P21")-.035*ifelse(first$group=="gain",1,-1)),
          all(b$position==11:1),all(b$is_primary==(second$mode=="main")),
          all(a$label==sub("-","−",sprintf("%+.2f",first$value),fixed=TRUE)),
          all(a$lo>= -5.4 & a$hi<=10.4),all(b$lo>=6.8 & b$hi<=14.7))
error_a <- max(abs(as.matrix(a[fields])-as.matrix(first[fields])))
error_b <- max(abs(as.matrix(b[fields])-as.matrix(second[fields])))
stopifnot(error_a<=1e-9,error_b<=1e-9)
third <- subset(read.delim(file.path(archive,"shared_ages.tsv")),
                group=="gain" & minimum==1L & rule=="slope" & effect %in% c("Laas_age","evoC_age") &
                  field %in% c("T","M","H"))
stopifnot(all(c$effect==third$effect),all(c$field==third$field),all(c$label==sprintf("%.2f",third$estimate)),
          all(c$n_min==45258 & c$n_max==47642),all(c$lo>=0 & c$hi<=7.55),
          all(c$x==(third$effect=="evoC_age")+.21*(match(third$field,c("T","M","H"))-2)))
columns <- c("estimate","lo","hi")
error_c <- max(abs(as.matrix(c[columns])-as.matrix(third[columns])))
stopifnot(error_c<=1e-10)
labels <- xml2::xml_text(xml2::xml_find_all(xml2::read_xml(file.path(out,"development.svg")),
                                           "//*[local-name()='text']"))
required <- c(a$label,b$label,c$label,"Total","5mCG","5hmCG","Normal gain","Normal loss")
stopifnot(all(required %in% labels),all(file.size(file.path(out,paste0("development.",c("pdf","png","svg"))))>10000))
checks <- data.frame(part=c("all","A","B","C"),n=c(nrow(actual),nrow(a),nrow(b),nrow(c)),
                     max_difference=c(max(delta),error_a,error_b,error_c),
                     tolerance=c(1e-9,1e-9,1e-9,1e-10))
print(checks)
write_precise(checks,"verification/rna/69gd17.tsv")
