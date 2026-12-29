// Generic exact word lookup in a FASTA or matched pair records.
// Compile from section_66p1_word_scan.R. The query file contains one
// word per row, in the order set in R. This decoder emits every matching
// offset and the lengths of stretches containing only unambiguous bases.
// Coordinates, target orientation, support rules and counts are in R.
#include <htslib/sam.h>
#include <zlib.h>
#include <array>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <cstdint>
#include <utility>
#include <cstring>
using namespace std;

struct Lookup {
    size_t width = 0;
    uint64_t mask = 0, rolling = 0, continuous = 0;
    array<unsigned,256> code;
    unordered_map<uint64_t, vector<int>> query;
    vector<bool> present;
    static constexpr unsigned filter = (1u << 20) - 1;
    unordered_map<uint64_t,uint64_t> whole_lengths, stream_lengths;
    ofstream hits, reads;
    explicit Lookup(const string& queries, const string& prefix) :
          present(filter + 1, false), hits(prefix + ".hits"), reads(prefix + ".reads") {
        code.fill(4);
        for (int i=0; i<4; i++) {
            code[(unsigned char)"ACGT"[i]]=i;
            code[(unsigned char)"acgt"[i]]=i;
        }
        ifstream in(queries);
        int row = 0;
        string word;
        while (in >> word) {
            if (width == 0) width = word.size();
            if (word.size() != width || width > 31) throw runtime_error("Invalid dictionary widths");
            uint64_t key = 0;
            for (unsigned char ch : word) {
                if (code[ch] > 3) throw runtime_error("Invalid query base");
                key = 4*key + code[ch];
            }
            query[key].push_back(++row);
            present[key & filter]=true;
        }
        if (!in.eof() || !row || !hits || !reads) throw runtime_error("Cannot prepare query files");
        mask = (uint64_t(1) << (2*width)) - 1;
        hits << "record\tmate\toffset\tquery\n";
        reads << "record\tread1\tread2\tR1_chr\tR1_start\tR1_mapq\tR2_chr\tR2_start\tR2_mapq\n";
    }
    void reset_stream() {
        if (continuous) stream_lengths[continuous]++;
        continuous = rolling = 0;
    }
    // With retain=true, negative offsets identify windows that started
    // in a preceding record. R can then test either boundary convention.
    bool scan(const string& seq, uint64_t record, int mate, bool retain) {
        if (!retain) reset_stream();
        uint64_t run = 0;
        bool matched = false;
        for (size_t i = 0; i < seq.size(); i++) {
            unsigned base = code[(unsigned char)seq[i]];
            if (base > 3) {
                if (run) whole_lengths[run]++;
                run = 0;
                reset_stream();
                continue;
            }
            rolling = (4*rolling + base) & mask;
            run++;
            continuous++;
            if (continuous < width || !present[rolling & filter]) continue;
            auto it = query.find(rolling);
            if (it == query.end()) continue;
            matched = true;
            for (int id : it->second)
                hits << record << '\t' << mate << '\t' << int64_t(i+1)-int64_t(width) << '\t' << id << '\n';
        }
        if (run) whole_lengths[run]++;
        return matched;
    }
    void finish(const string& prefix, uint64_t n) {
        reset_stream();
        ofstream runs(prefix + ".runs");
        runs << "layout\tlength\tfrequency\n";
        for (auto& x:whole_lengths) runs << "record\t" << x.first << '\t' << x.second << '\n';
        for (auto& x:stream_lengths) runs << "stream\t" << x.first << '\t' << x.second << '\n';
        reads.close(); hits.close(); runs.close();
        if (!reads || !hits || !runs) throw runtime_error("Could not save lookup records");
        ofstream count(prefix + ".count");
        count << n << '\n';
        count.close();
        if (!count) throw runtime_error("Could not save record count");
    }
};

string decode(bam1_t* r) {
    string sequence(r->core.l_qseq, 'N');
    const uint8_t* data=bam_get_seq(r);
    for (int i=0; i<r->core.l_qseq; i++) sequence[i]=seq_nt16_str[bam_seqi(data,i)];
    return sequence;
}

uint64_t read_bam(Lookup& index, const char* file) {
    samFile* in = sam_open(file, "r");
    if (!in) throw runtime_error("BAM unavailable");
    sam_hdr_t* header = sam_hdr_read(in);
    if (!header) throw runtime_error("Missing BAM header");
    bam1_t *a=bam_init1(), *b=bam_init1();
    uint64_t pair = 0;
    int status;
    while ((status = sam_read1(in, header, a)) >= 0) {
        if (sam_read1(in, header, b)<0 || strcmp(bam_get_qname(a),bam_get_qname(b)))
            throw runtime_error("Expected adjacent mates at pair " + to_string(pair+1));
        if (a->core.flag & BAM_FREAD2) swap(a,b);
        if (!(a->core.flag & BAM_FREAD1) || !(b->core.flag & BAM_FREAD2))
            throw runtime_error("Invalid read flags at pair " + to_string(pair+1));
        pair++;
        string first = decode(a), second = decode(b);
        bool h1=index.scan(first,pair,1,true);
        bool h2=index.scan(second,pair,2,true);
        if (h1 || h2) {
            index.reads << pair << '\t' << first << '\t' << second;
            for (auto* mate : {a,b}) {
                if (mate->core.flag & BAM_FUNMAP) index.reads << "\t*\t-1\t0";
                else index.reads << '\t' << sam_hdr_tid2name(header,mate->core.tid) << '\t' <<
                    mate->core.pos << '\t' << unsigned(mate->core.qual);
            }
            index.reads << '\n';
        }
    }
    bam_destroy1(a); bam_destroy1(b); sam_hdr_destroy(header);
    if (status != -1 || sam_close(in) != 0) throw runtime_error("Incomplete BAM");
    return pair;
}

bool next_fastq(gzFile in, string& name, string& sequence) {
    char line[8192];
    if (!gzgets(in,line,sizeof line)) return false;
    if (line[0]!='@') throw runtime_error("Bad FASTQ header");
    name.assign(line, strcspn(line, " \t/\r\n"));
    if (!gzgets(in,line,sizeof line)) throw runtime_error("Missing FASTQ bases");
    sequence.assign(line, strcspn(line,"\r\n"));
    if (!gzgets(in,line,sizeof line) || line[0]!='+' || !gzgets(in,line,sizeof line) ||
            strcspn(line,"\r\n") != sequence.size()) throw runtime_error("Bad FASTQ quality");
    return true;
}

uint64_t read_fastq(Lookup& index, const char* path1, const char* path2) {
    gzFile a=gzopen(path1,"rb"), b=gzopen(path2,"rb");
    if (!a || !b) throw runtime_error("FASTQ unavailable");
    string n1,n2,s1,s2;
    uint64_t pair=0;
    while (next_fastq(a,n1,s1)) {
        if (!next_fastq(b,n2,s2) || n1!=n2) throw runtime_error("FASTQ names disagree");
        pair++;
        bool h1 = index.scan(s1,pair,1,false);
        bool h2 = index.scan(s2,pair,2,false);
        if (h1 || h2) index.reads << pair << '\t' << s1 << '\t' << s2 << "\t*\t-1\t0\t*\t-1\t0\n";
    }
    if (next_fastq(b,n2,s2) || !gzeof(a) || !gzeof(b) || gzclose(a)!=Z_OK || gzclose(b)!=Z_OK)
        throw runtime_error("Incomplete FASTQ");
    return pair;
}

int main(int argc, char** argv) {
    try {
        if (argc<5) throw runtime_error("Usage: dictionary prefix format input [mate]");
        string prefix=argv[2], mode=argv[3];
        Lookup index(argv[1],prefix);
        uint64_t n=0;
        if (mode=="bam") n=read_bam(index,argv[4]);
        else if (mode=="fastq" && argc==6) n=read_fastq(index,argv[4],argv[5]);
        else if (mode=="fasta") {
            ifstream in(argv[4]);
            string line, sequence;
            while (getline(in,line)) {
                if (line.size() && line[0]=='>') {
                    if (!sequence.empty()) index.scan(sequence,++n,0,false);
                    sequence.clear();
                } else sequence+=line;
            }
            if (!in.eof()) throw runtime_error("Truncated FASTA");
            if (!sequence.empty()) index.scan(sequence,++n,0,false);
        } else throw runtime_error("Unknown data format");
        index.finish(prefix,n);
        return 0;
    } catch (const exception& e) {
        cerr << e.what() << endl;
        return 1;
    }
}
