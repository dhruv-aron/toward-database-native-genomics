-- Keep small estimated intermediates eligible for two-predicate IE_JOIN.
SET merge_join_threshold=0;
SET nested_loop_join_threshold=0;

-- Default intersect reports clipped A records for every overlapping B record.
WITH a_coords AS NOT MATERIALIZED (
    SELECT a.*,a.chromStart + c.base AS _start,a.chromEnd + c.base AS _end
    FROM bed1 a JOIN genome_offsets c USING (chrom)
),
b_coords AS NOT MATERIALIZED (
    SELECT b.*,b.chromStart + c.base AS _start,b.chromEnd + c.base AS _end
    FROM bed2 b JOIN genome_offsets c USING (chrom)
)
SELECT a.chrom, greatest(a.chromStart,b.chromStart) AS chromStart,
       least(a.chromEnd,b.chromEnd) AS chromEnd, a.name, a.score, a.strand
FROM a_coords a JOIN b_coords b ON a._start < b._end AND b._start < a._end
ORDER BY a._row_id, b._row_id;
