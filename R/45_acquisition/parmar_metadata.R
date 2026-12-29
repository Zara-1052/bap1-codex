# 45_acquisition/parmar_metadata.R
# Return verified paired cerebellar libraries for one Parmar histone mark.
# Roster identity is from BioSample and the original run files. Some SRA
# experiment titles contain spreadsheet references instead of sample names.
parmar_panel <- function(mark,folder=file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),
                                               "retained/polycomb/parmar")) {
  ena <- data.table::fread(file.path(folder,"ena.tsv"),integer64="double",data.table=FALSE)
  bio <- xml2::xml_find_all(xml2::read_xml(file.path(folder,"biosample.xml")),"//BioSample")
  packages <- xml2::xml_find_all(xml2::read_xml(file.path(folder,"sra.xml")),"//EXPERIMENT_PACKAGE")
  runs <- xml2::xml_find_first(packages,"./RUN_SET/RUN")
  samples <- xml2::xml_find_first(packages,"./SAMPLE")
  accession <- xml2::xml_attr(runs,"accession")
  biosample <- xml2::xml_attr(bio,"accession")
  aliases <- xml2::xml_attr(samples,"alias")
  stopifnot(nrow(ena)==62,!anyDuplicated(ena$run_accession),!anyDuplicated(ena$sample_accession),
            !anyDuplicated(accession),!anyDuplicated(biosample),
            setequal(ena$run_accession,accession),setequal(ena$sample_accession,biosample))
  attribute <- xml2::xml_attr
  text <- function(node,path) xml2::xml_text(xml2::xml_find_first(node,path))
  selected <- which(startsWith(aliases,paste0(mark,"Cerebellum")))
  records <- list()
  for (i in selected) {
    run <- runs[[i]]
    s <- samples[[i]]
    pkg <- packages[[i]]
    label <- aliases[i]
    parts <- regmatches(label,regexec(paste0("^",mark,"Cerebellum(Early|Late)([12])$"),label))[[1]]
    stopifnot(length(parts)==3L)
    early <- parts[2]=="Early"
    age <- if (early) "P12" else "P94"
    code <- text(s,"./IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']")
    b <- bio[[match(code,biosample)]]
    a <- xml2::xml_find_all(b,".//Attribute")
    fields <- setNames(xml2::xml_text(a),attribute(a,"attribute_name"))
    source <- xml2::xml_find_all(s,".//SAMPLE_ATTRIBUTE")
    verify <- setNames(text(source,"./VALUE"),text(source,"./TAG"))
    check <- ena[match(accession[i],ena$run_accession), ]
    stopifnot(all(fields==verify[names(fields)]),check$sample_accession==code,
        text(b,".//Id[@db_label='Sample name']")==label,attribute(b,"access")=="public",
        fields["age"]==paste0(sub("P","",age),"d"),fields["sex"]=="male",
        fields["strain"]=="C57BL/6J",fields["tissue"]=="cerebellum",
        fields["modification"]==paste0(label,".bw"),text(s,"./SAMPLE_NAME/TAXON_ID")=="10090",
        text(pkg,".//LIBRARY_SOURCE")=="GENOMIC",length(xml2::xml_find_all(pkg,".//LIBRARY_LAYOUT/PAIRED"))==1L)
    run_label <- attribute(run,"alias")
    suffix <- if (mark %in% c("H3K4me3","H3K4me1") && early) ".bed" else ".bw"
    stopifnot(run_label==paste0(label,suffix))
    raw <- xml2::xml_find_all(run,".//SRAFile[@supertype='Original']")
    raw <- raw[order(attribute(raw,"filename"))]
    archive <- xml2::xml_find_all(run,".//SRAFile[@semantic_name='SRA Normalized']")
    n <- as.numeric(attribute(run,"total_spots"))
    bases <- as.numeric(attribute(run,"total_bases"))
    stopifnot(identical(attribute(raw,"filename"),paste0(label,"R",1:2,".fastq.gz")),
        length(archive)==1L,attribute(archive,"filename")==accession[i],attribute(archive,"cluster")=="public",
        attribute(archive,"url")==paste0("https://sra-pub-run-odp.s3.amazonaws.com/sra/",accession[i],"/",accession[i]),
        n==check$read_count,bases==check$base_count,bases==202*n)
    records[[label]] <- data.frame(run_accession=accession[i],public_name=label,sample=code,
       label=fields["modification"],stage=age,rep=as.integer(parts[3]),tissue=fields["tissue"],
       sex=fields["sex"],strain=fields["strain"],collection=fields["collection_date"],run_label,
       title=text(pkg,"./EXPERIMENT/TITLE"),url1=NA_character_,url2=NA_character_,spots=n,bases,
       original1=attribute(raw,"md5")[1],original2=attribute(raw,"md5")[2],
       archive=attribute(archive,"url"),md5=attribute(archive,"md5"),bytes=as.numeric(attribute(archive,"size")),
       row.names=NULL)
  }
  out <- dplyr::bind_rows(records)
  stopifnot(nrow(out)==4L,all(table(out$stage,out$rep)==1L),!anyDuplicated(out$md5))
  out[order(out$rep,out$stage), ]
}
