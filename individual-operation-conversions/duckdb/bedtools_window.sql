-- Keep small estimated intermediates eligible for two-predicate IE_JOIN.
SET merge_join_threshold=0;
SET nested_loop_join_threshold=0;
SET VARIABLE _cpu_packed=(SELECT count(*)=0 FROM (SELECT _row_id FROM bed1 UNION ALL SELECT _row_id FROM bed2) ids WHERE _row_id IS NULL OR _row_id<0 OR _row_id>=16777216);
SET VARIABLE _cpu_query=CASE WHEN getvariable('_cpu_packed') THEN '-- bedtools window -w 1000
WITH a_coords AS NOT MATERIALIZED (
    SELECT a.*,a.chromStart + c.base AS _start,a.chromEnd + c.base AS _end
    FROM bed1 a JOIN genome_offsets c USING (chrom)
),
b_coords AS NOT MATERIALIZED (
    SELECT b.*,b.chromStart + c.base AS _start,b.chromEnd + c.base AS _end
    FROM bed2 b JOIN genome_offsets c USING (chrom)
)
SELECT a.chrom, a.chromStart, a.chromEnd, a.name, a.score, a.strand,
       b.chrom AS b_chrom, b.chromStart AS b_start, b.chromEnd AS b_end,
       b.name AS b_name, b.score AS b_score, b.strand AS b_strand
FROM a_coords a JOIN b_coords b
    ON a._start - 1000 < b._end AND b._start < a._end + 1000
ORDER BY a._row_id*16777216+b._row_id' ELSE '-- bedtools window -w 1000
WITH a_coords AS NOT MATERIALIZED (
    SELECT a.*,a.chromStart + c.base AS _start,a.chromEnd + c.base AS _end
    FROM bed1 a JOIN genome_offsets c USING (chrom)
),
b_coords AS NOT MATERIALIZED (
    SELECT b.*,b.chromStart + c.base AS _start,b.chromEnd + c.base AS _end
    FROM bed2 b JOIN genome_offsets c USING (chrom)
)
SELECT a.chrom, a.chromStart, a.chromEnd, a.name, a.score, a.strand,
       b.chrom AS b_chrom, b.chromStart AS b_start, b.chromEnd AS b_end,
       b.name AS b_name, b.score AS b_score, b.strand AS b_strand
FROM a_coords a JOIN b_coords b
    ON a._start - 1000 < b._end AND b._start < a._end + 1000
ORDER BY a._row_id, b._row_id' END;
SELECT * FROM query(getvariable('_cpu_query'));
