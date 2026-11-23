# Derived from scripts/cli_support.awk; scope extension streams variant metadata.
# POSIX awk adapters for the native SAMtools/BEDtools shell workflow.
# Genomic filtering, merging, coverage, intersect and closest remain native commands.
# No Python interpreter or database is used by this program.

function die(message) {
    failed = 1
    print "ERROR: " message > "/dev/stderr"
    exit 1
}

function header(filename, text) {
    print text > filename
    close(filename)
}

function read_library(sample, filename, line, status) {
    filename = out "/" sample ".count.txt"
    status = (getline line < filename)
    close(filename)
    if (status != 1 || line !~ /^[0-9]+$/ || line + 0 <= 0)
        die("Zero or invalid retained library size for " sample)
    return line + 0
}

function load_coverage(filename, role, line, fields, n, id, status) {
    while ((status = (getline line < filename)) > 0) {
        n = split(line, fields, FS)
        if (n != 5 || fields[5] !~ /^[0-9]+$/)
            die("Malformed coverage output: " filename)
        id = fields[4]
        if (role == "target") {
            if (id in peak_chrom) die("Duplicate peak in coverage")
            peak_chrom[id] = fields[1]
            peak_start[id] = fields[2]
            peak_end[id] = fields[3]
            target_counts[id] = fields[5] + 0
        } else {
            if (!(id in peak_chrom) || id in comparator_counts ||
                peak_chrom[id] != fields[1] || peak_start[id] != fields[2] || peak_end[id] != fields[3])
                die("Coverage sample/peak mismatch")
            comparator_counts[id] = fields[5] + 0
        }
    }
    close(filename)
    if (status < 0) die("Cannot read " filename)
}

function scores(id, length_bp, t, h, tr, hr, ratio, line) {
    target_library = read_library(target_sample)
    comparator_library = read_library(comparator_sample)
    load_coverage(out "/" target_sample ".coverage.bed", "target")
    load_coverage(out "/" comparator_sample ".coverage.bed", "comparator")
    score_header = "peak_id\tchrom\tstart0\tend0\ttarget_count\tcomparator_count\ttarget_rpkm\tcomparator_rpkm\tratio"
    header(out "/scores.tsv", score_header)
    header(out "/selected.tsv", score_header)
    header(out "/libraries.tsv", "sample_id\tretained_alignment_count")
    header(out "/coverage.tsv", "peak_id\tchrom\tstart0\tend0\tsample_id\talignment_count")
    printf "%s\t%.0f\n", target_sample, target_library >> (out "/libraries.tsv")
    printf "%s\t%.0f\n", comparator_sample, comparator_library >> (out "/libraries.tsv")
    for (id in peak_chrom) {
        if (!(id in comparator_counts)) die("Missing comparator peak: " id)
        length_bp = peak_end[id] - peak_start[id]
        if (length_bp <= 0) die("Invalid peak length")
        t = target_counts[id]
        h = comparator_counts[id]
        tr = 1e9 * t / (target_library * length_bp)
        hr = 1e9 * h / (comparator_library * length_bp)
        ratio = (tr + pseudocount) / (hr + pseudocount)
        line = sprintf("%s\t%s\t%s\t%s\t%.0f\t%.0f\t%.17g\t%.17g\t%.17g", id, peak_chrom[id], peak_start[id], peak_end[id], t, h, tr, hr, ratio)
        print line >> (out "/scores.tsv")
        print id, peak_chrom[id], peak_start[id], peak_end[id], target_sample, sprintf("%.0f", t) >> (out "/coverage.tsv")
        print id, peak_chrom[id], peak_start[id], peak_end[id], comparator_sample, sprintf("%.0f", h) >> (out "/coverage.tsv")
        if (t >= minimum_count && tr >= minimum_rpkm && ratio > minimum_ratio) {
            print line >> (out "/selected.tsv")
            print peak_chrom[id], peak_start[id], peak_end[id], id
        }
    }
}

function load_metadata(filename, role, line, f, status, id, n) {
    status = (getline line < filename)
    if (status < 1) die("Missing metadata header: " filename)
    while ((status = (getline line < filename)) > 0) {
        n = split(line, f, FS)
        id = f[1]
        if (role == "variant") {
            if (n != 9) die("Malformed typed variant row")
            v_chrom[id] = f[2]; v_start[id] = f[3]
            v_ref[id] = f[5]; v_alt[id] = f[6]; v_af[id] = f[7]
        } else if (role == "peak") {
            if (n != 9) die("Malformed peak score row")
            p_start[id] = f[3]; p_end[id] = f[4]
            p_target[id] = f[5]; p_comparator[id] = f[6]
            p_tr[id] = f[7]; p_hr[id] = f[8]; p_ratio[id] = f[9]
        } else if (role == "gene") {
            if (n != 7) die("Malformed gene TSS row")
            g_name[id] = f[2]; g_type[id] = f[3]
            g_start[id] = f[5]; g_end[id] = f[6]; g_strand[id] = f[7]
        }
    }
    close(filename)
    if (status < 0) die("Cannot read " filename)
}

function reference_span(cigar, rest, token, number, code, span) {
    rest = cigar
    span = 0
    while (length(rest) > 0) {
        if (match(rest, /^[1-9][0-9]*[MIDNSHP=X]/) != 1)
            die("Malformed mapped CIGAR: " cigar)
        token = substr(rest, 1, RLENGTH)
        number = substr(token, 1, length(token)-1) + 0
        code = substr(token, length(token), 1)
        if (code ~ /^[MDN=X]$/) span += number
        rest = substr(rest, RLENGTH+1)
    }
    if (span <= 0) die("Mapped alignment has no positive reference span")
    return span
}

BEGIN {
    FS = OFS = "\t"
    CONVFMT = OFMT = "%.17g"
    if (operation == "score") {
        scores()
        exit
    } else if (operation == "rare") {
        if (trace) header(out "/rare.tsv", "variant_id\tchrom\tstart0\tend0\tref\talt\taf\tfilter_status\taf_valid")
        header(out "/variant_rejections.tsv", "reason\tcount")
    } else if (operation == "candidates" && trace) {
        header(out "/pairs.tsv", "variant_id\tpeak_id")
    } else if (operation == "annotate") {
        load_metadata(out "/selected.tsv", "peak")
        load_metadata(prepared "/gene_tss.tsv", "gene")
        genome = prepared "/genome.tsv"
        while ((genome_status = (getline genome_line < genome)) > 0) {
            split(genome_line, genome_fields, FS)
            chrom_order[genome_fields[1]] = chromosome_index++
        }
        close(genome)
        if (genome_status < 0) die("Cannot read configured genome order")
        # Create an empty data file even when there are no qualifying annotations.
        printf "%s", "" > (out "/genes.data.tsv")
        close(out "/genes.data.tsv")
        if (trace) {
            header(out "/nearest.tsv", "variant_id\tpeak_id\tgene_id\tdistance")
            header(out "/unmatched.tsv", "reason\tcount")
        }
    } else if (operation == "retained") {
        print "alignment_id\tsample_id\tchrom\tstart0\tend0\tflag\tmapq"
    }
}

operation == "peaks" {
    if (NF != 3) die("Malformed merged BED3 interval")
    print $1, $2, $3, $1 ":" $2 ":" $3
    next
}

operation == "rare" {
    if (FNR == 1) next
    if (NF != 9) die("Malformed typed VCF record")
    reason = ""
    if ($8 != "PASS") reason = "not_exact_PASS"
    else if ($5 !~ /^[ACGT]$/ || $6 !~ /^[ACGT]$/ || $5 == $6) reason = "not_biallelic_ACGT_SNP"
    else if (tolower($9) != "true" && $9 != "1") reason = "missing_or_invalid_AF"
    else if ($7 + 0 > af_max) reason = "AF_above_cutoff"
    if (reason != "") rejection[reason]++
    else {
        if (trace) print $0 >> (out "/rare.tsv")
        print $2, $3, $4, $1 "~" $7
    }
    next
}

operation == "genes" {
    if (FNR == 1) next
    if (NF != 7) die("Malformed gene TSS table")
    if (!coding_before_nearest || $3 == "protein_coding") print $4, $5, $6, $1, 0, $7
    next
}

operation == "candidates" {
    if (NF != 8) die("Malformed native intersect -wa -wb output")
    if (split($4, allele, /[~]/)!=2) die("Missing streamed allele frequency")
    if (trace) print allele[1], $8 >> (out "/pairs.tsv")
    print $1, $2, $3, allele[1] "|" $8 "|" allele[2]
    next
}

operation == "empty-genes" {
    print $0, "none", -1, -1, -1, -1, -1, -1
    next
}

operation == "retained" {
    if (NF < 11) die("Malformed retained SAM record")
    identifier = ""
    for (i = 12; i <= NF; i++) if (substr($i, 1, 5) == "ZW:Z:") identifier = substr($i, 6)
    if (identifier == "") die("Missing source record tag ZW")
    split(identifier, identifier_parts, ":")
    start = $4 - 1
    if (start < 0) die("Invalid retained SAM POS")
    print identifier, identifier_parts[1], $3, sprintf("%.0f", start), sprintf("%.0f", start + reference_span($6)), $2, $5
    next
}

operation == "annotate" {
    if (NF != 11 || split($4, pair, /[|]/) != 3) die("Malformed native closest -d output")
    vid = pair[1]; pid = pair[2]
    if (split(vid, allele, /:/)!=4) die("Malformed canonical variant ID")
    v_chrom[vid]=allele[1];v_start[vid]=allele[2]-1;v_ref[vid]=allele[3];v_alt[vid]=allele[4];v_af[vid]=pair[3]
    distance = $11 + 0
    if ($5 == "none" || distance < 0) { no_genes++; next }
    gid = $8
    if (!(vid in v_chrom) || !(pid in p_start) || !(gid in g_name)) die("Missing annotation metadata")
    if (trace) print vid, pid, gid, sprintf("%.0f", distance) >> (out "/nearest.tsv")
    if (distance > maximum_distance) { beyond_limit++; next }
    # Seven sort keys followed by the canonical 21-column detailed row.
    printf "%d\t%s\t%s\t%s\t%s\t%.0f\t%s\t", chrom_order[v_chrom[vid]], v_start[vid], vid, p_start[pid], pid, distance, gid
    printf "%s\t%s\t%s\t%s\t%s\t%.17g\t%s\t%s\t%s\t%s\t%s\t%.17g\t%.17g\t%.17g\t%s\t%s\t%s\t%s\t%s\t%s\t%.0f\n", \
        vid, v_chrom[vid], v_start[vid], v_ref[vid], v_alt[vid], v_af[vid]+0, pid, p_start[pid], p_end[pid], p_target[pid], p_comparator[pid], p_tr[pid]+0, p_hr[pid]+0, p_ratio[pid]+0, gid, g_name[gid], g_type[gid], g_strand[gid], g_start[gid], g_end[gid], distance
    if (!((gid SUBSEP vid) in distinct_gene_variant)) {
        distinct_gene_variant[gid SUBSEP vid] = 1
        gene_variants[gid]++
    }
    gene_pairs[gid]++
    delete v_chrom[vid];delete v_start[vid];delete v_ref[vid];delete v_alt[vid];delete v_af[vid]
    next
}

END {
    if (failed) exit 1
    if (operation == "rare") {
        # Explicit order keeps the rejection table deterministic.
        nreasons = split("AF_above_cutoff missing_or_invalid_AF not_biallelic_ACGT_SNP not_exact_PASS", reason_order, " ")
        for (j = 1; j <= nreasons; j++) {
            key = reason_order[j]
            if (rejection[key]) print key, sprintf("%.0f", rejection[key]) >> (out "/variant_rejections.tsv")
        }
    } else if (operation == "annotate") {
        for (gid in gene_pairs)
            print gid, g_name[gid], g_type[gid], sprintf("%.0f", gene_variants[gid]), sprintf("%.0f", gene_pairs[gid]) >> (out "/genes.data.tsv")
        if (trace) {
            print "candidates_without_genes", sprintf("%.0f", no_genes+0) >> (out "/unmatched.tsv")
            print "nearest_beyond_limit", sprintf("%.0f", beyond_limit+0) >> (out "/unmatched.tsv")
        }
    }
}
