// 67_snp_blocks/bam_records.cpp
// htslib streaming decoder. One batch retains the order in the file.
// The R caller chooses records for base and CIGAR decoding. This code
// does not select an assay, site, quality threshold or fragment policy.
#include <Rcpp.h>
#include <htslib/sam.h>
#include <vector>
#include <cstring>

class BamReader {
public:
    samFile *file;
    sam_hdr_t *header;
    std::vector<bam1_t*> reads;
    int size;
    explicit BamReader(const std::string& path) : file(nullptr), header(nullptr), size(0) {
        file = sam_open(path.c_str(), "rb");
        if (!file) Rcpp::stop("Cannot open %s", path);
        header = sam_hdr_read(file);
        if (!header) {
            sam_close(file);
            Rcpp::stop("Cannot read header %s", path);
        }
    }
    ~BamReader() {
        for (auto b : reads) bam_destroy1(b);
        sam_hdr_destroy(header);
        sam_close(file);
    }
};

// [[Rcpp::export]]
SEXP open_alignment(std::string path) {
    Rcpp::XPtr<BamReader> ptr(new BamReader(path), true);
    Rcpp::CharacterVector names(ptr->header->n_targets);
    for (int i = 0; i < ptr->header->n_targets; ++i) names[i] = ptr->header->target_name[i];
    ptr.attr("reference") = names;
    return ptr;
}

// [[Rcpp::export]]
Rcpp::List next_records(SEXP pointer, int requested) {
    Rcpp::XPtr<BamReader> source(pointer);
    if (requested <= 0) Rcpp::stop("Positive batch size required");
    int i = 0;
    while (i < requested) {
        if (i == (int)source->reads.size()) source->reads.push_back(bam_init1());
        int rc = sam_read1(source->file, source->header, source->reads[i]);
        if (rc < -1) Rcpp::stop("BAM decoding error at batch position %d", i+1);
        if (rc == -1) break;
        ++i;
    }
    source->size = i;
    Rcpp::IntegerVector tid(i), start(i), end(i), mtid(i), mate(i), flag(i), mapq(i), width(i);
    for (int j = 0; j < i; ++j) {
        auto read = source->reads[j];
        auto& record = read->core;
        tid[j] = record.tid;
        start[j] = record.pos;
        end[j] = bam_endpos(read);
        mtid[j] = record.mtid;
        mate[j] = record.mpos;
        flag[j] = record.flag;
        mapq[j] = record.qual;
        width[j] = record.l_qseq;
    }
    return Rcpp::List::create(Rcpp::_["tid"] = tid, Rcpp::_["start"] = start,
        Rcpp::_["end"] = end, Rcpp::_["mate_tid"] = mtid, Rcpp::_["mate"] = mate,
        Rcpp::_["flag"] = flag, Rcpp::_["mapq"] = mapq, Rcpp::_["width"] = width);
}

// [[Rcpp::export]]
Rcpp::List record_bases(SEXP pointer, Rcpp::IntegerVector rows) {
    Rcpp::XPtr<BamReader> source(pointer);
    size_t n_ops = 0;
    size_t n_bases = 0;
    for (int row : rows) {
        if (row < 1 || row > source->size) Rcpp::stop("BAM row outside the current batch");
        auto b = source->reads[row - 1];
        n_ops += b->core.n_cigar;
        n_bases += b->core.l_qseq;
    }
    Rcpp::IntegerVector lengths(n_ops), op(n_ops), per_read(rows.size());
    Rcpp::RawVector sequence(n_bases), qualities(n_bases);
    size_t p = 0, q = 0;
    for (R_xlen_t i = 0; i < rows.size(); ++i) {
        auto b = source->reads[rows[i] - 1];
        const auto cigar = bam_get_cigar(b);
        per_read[i] = b->core.n_cigar;
        for (unsigned j = 0; j < b->core.n_cigar; ++j) {
            lengths[p] = bam_cigar_oplen(cigar[j]);
            op[p++] = bam_cigar_op(cigar[j]);
        }
        const auto s = bam_get_seq(b);
        const int n = b->core.l_qseq;
        std::memcpy(qualities.begin() + q, bam_get_qual(b), n);
        for (int j = 0; j < n; ++j) sequence[q++] = seq_nt16_str[bam_seqi(s,j)];
    }
    return Rcpp::List::create(Rcpp::_["per_read"] = per_read, Rcpp::_["op"] = op,
        Rcpp::_["length"] = lengths, Rcpp::_["sequence"] = sequence,
        Rcpp::_["quality"] = qualities);
}

// Original MD tags are preserved as literal strings. Read-offset,
// mismatch and base-quality decisions belong to the R analysis.
// [[Rcpp::export]]
Rcpp::CharacterVector mismatch_tags(SEXP pointer, Rcpp::IntegerVector rows) {
    Rcpp::XPtr<BamReader> source(pointer);
    Rcpp::CharacterVector values(rows.size());
    for (R_xlen_t i = 0; i < rows.size(); ++i) {
        if (rows[i] < 1 || rows[i] > source->size) Rcpp::stop("Row outside alignment batch");
        auto b = source->reads[rows[i] - 1];
        uint8_t *md = bam_aux_get(b, "MD");
        if (md && bam_aux2Z(md)) values[i] = bam_aux2Z(md);
        else values[i] = NA_STRING;
    }
    return values;
}
