# Native six-library normalization and equal-weight biological-replicate means.
# Genomic counting is performed by SAMtools/BEDtools before this adapter.
function fail(message) { print "ERROR: " message > "/dev/stderr"; exit 1 }
function head(file, text) { print text > file; close(file) }
BEGIN {
    FS=OFS="\t";CONVFMT=OFMT="%.17g"
    head(out "/libraries.tsv","sample_id\tretained_alignment_count")
    head(out "/coverage.tsv","peak_id\tchrom\tstart0\tend0\tsample_id\talignment_count")
    head(out "/sample_scores.tsv","sample_id\tcell_type\treplicate_id\tpeak_id\tchrom\tstart0\tend0\talignment_count\tretained_alignment_count\trpkm")
    head(out "/group_scores.tsv","cell_type\tpeak_id\tchrom\tstart0\tend0\treplicate_count\ttotal_count\tmean_rpkm\tmin_rpkm\tmax_rpkm\tsupported_replicates")
    head(out "/replicate_support.tsv","peak_id\ttarget_supported_replicates\tcomparator_supported_replicates")
    score_header="peak_id\tchrom\tstart0\tend0\ttarget_count\tcomparator_count\ttarget_rpkm\tcomparator_rpkm\tratio"
    head(out "/scores.tsv",score_header);head(out "/selected.tsv",score_header)
    file=prepared "/samples.tsv";if ((getline line < file)!=1) fail("Missing sample metadata")
    while ((status=(getline line < file))>0) {
        if (split(line,f,FS)!=4) fail("Malformed sample metadata")
        sid=f[1];group=f[2];rep=f[3]
        if (sid in seen_samples || (group!=target_sample && group!=comparator_sample)) fail("Invalid sample group")
        seen_samples[sid]=1;groups[group]=1
        libfile=out "/" sid ".count.txt"
        if ((getline lib < libfile)!=1 || lib !~ /^[0-9]+$/ || lib+0<=0) fail("Zero or invalid library size: " sid)
        close(libfile);print sid,lib >> (out "/libraries.tsv")
        covfile=out "/" sid ".coverage.bed";sample_peaks=0
        while ((covstatus=(getline line2 < covfile))>0) {
            if (split(line2,v,FS)!=5 || v[5] !~ /^[0-9]+$/) fail("Malformed coverage")
            id=v[4];key=id SUBSEP group
            if ((id SUBSEP sid) in seen_counts) fail("Duplicate coverage row")
            seen_counts[id,sid]=1;sample_peaks++
            if (id in chrom && (chrom[id]!=v[1] || start[id]!=v[2] || end[id]!=v[3])) fail("Peak-coordinate mismatch")
            chrom[id]=v[1];start[id]=v[2];end[id]=v[3]
            count=v[5]+0;rpkm=1e9*count/((lib+0)*(v[3]-v[2]))
            print id,v[1],v[2],v[3],sid,sprintf("%.0f",count) >> (out "/coverage.tsv")
            print sid,group,rep,id,v[1],v[2],v[3],sprintf("%.0f",count),lib,sprintf("%.17g",rpkm) >> (out "/sample_scores.tsv")
            n[key]++;tot[key]+=count;sum_density[key]+=rpkm
            if (n[key]==1 || rpkm<low[key]) low[key]=rpkm
            if (n[key]==1 || rpkm>high[key]) high[key]=rpkm
            if (count>=minimum_count && rpkm>=minimum_rpkm) support[key]++
        }
        close(covfile);if (covstatus<0) fail("Missing coverage for " sid)
        if (num_samples>0 && sample_peaks!=expected_peaks) fail("Missing sample/peak count")
        expected_peaks=sample_peaks;num_samples++
    }
    close(file);if (status<0 || num_samples!=6) fail("Expected six biological libraries")
    for (id in chrom) {
        for (group in groups) {
            key=id SUBSEP group
            if (n[key]!=3) fail("Expected three separate biological replicates per peak/group")
            print group,id,chrom[id],start[id],end[id],n[key],sprintf("%.0f",tot[key]),sprintf("%.17g",sum_density[key]/n[key]),sprintf("%.17g",low[key]),sprintf("%.17g",high[key]),support[key]+0 >> (out "/group_scores.tsv")
        }
        tk=id SUBSEP target_sample;hk=id SUBSEP comparator_sample
        tr=sum_density[tk]/n[tk];hr=sum_density[hk]/n[hk];ratio=(tr+pseudocount)/(hr+pseudocount)
        print id,support[tk]+0,support[hk]+0 >> (out "/replicate_support.tsv")
        row=sprintf("%s\t%s\t%s\t%s\t%.0f\t%.0f\t%.17g\t%.17g\t%.17g",id,chrom[id],start[id],end[id],tot[tk],tot[hk],tr,hr,ratio)
        print row >> (out "/scores.tsv")
        if (tot[tk]>=minimum_count && tr>=minimum_rpkm && ratio>minimum_ratio && support[tk]>=minimum_support) {
            print row >> (out "/selected.tsv");print chrom[id],start[id],end[id],id
        }
    }
    exit
}
