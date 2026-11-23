-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH events AS (
    SELECT b.chrom, b.chromStart AS pos, 1 AS delta FROM bed b
    UNION ALL SELECT chrom, chromEnd, -1 FROM bed
    UNION ALL SELECT chrom, 0, 0 FROM genome
    UNION ALL SELECT chrom, size, 0 FROM genome
),
points AS (SELECT chrom,pos,sum(delta) AS delta FROM events GROUP BY chrom,pos),
segments AS (
    SELECT chrom,pos,lead(pos) OVER w AS next_pos, sum(delta) OVER w AS depth
    FROM points WINDOW w AS (PARTITION BY chrom ORDER BY pos ROWS UNBOUNDED PRECEDING)
),
input_chrom_order AS (SELECT chrom,min(_row_id) AS ord FROM bed GROUP BY chrom),
histogram AS (
    SELECT g.chrom, s.depth, sum(s.next_pos - s.pos) AS bases, g.size,
           COALESCE(c.ord,(SELECT COALESCE(max(_row_id),0) FROM bed)+g._row_id) AS chrom_order
    FROM genome g JOIN segments s USING (chrom) LEFT JOIN input_chrom_order c USING (chrom)
    WHERE s.next_pos > s.pos GROUP BY g.chrom,s.depth,g.size,c.ord,g._row_id
),
combined AS (
    SELECT * FROM histogram
    UNION ALL SELECT 'genome',depth,sum(bases),(SELECT sum(size) FROM genome),
                     (SELECT max(chrom_order) + 1 FROM histogram)
    FROM histogram GROUP BY depth
)
SELECT chrom,depth,bases,size,gs_printf('%.6g',gs_f32_div(bases,size)) AS fraction
FROM combined ORDER BY chrom_order,depth;
